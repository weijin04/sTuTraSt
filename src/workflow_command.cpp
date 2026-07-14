#include "workflow_command.h"

#include "cli.h"
#include "runtime_provenance.h"
#include "sha256.h"
#include "workflow_cache.h"

#include <algorithm>
#include <filesystem>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <future>
#include <iomanip>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef TUTRAST_GIT_COMMIT
#define TUTRAST_GIT_COMMIT "unknown"
#endif

namespace {

struct Options {
    std::string manifest_file;
    std::string cache_directory;
    std::string output_prefix = "workflow";
    bool fail_fast = false;
    std::size_t jobs = 1;
};

struct WorkflowTask {
    std::string task_id;
    std::vector<std::string> parent_task_ids;
    std::string command;
    std::string arguments_file;
    std::string result_file;
    std::string structure_id;
    std::string gas_or_mixture;
    std::string temperature_K;
    std::string pressure_Pa;
    std::string composition;
    std::string framework_model;
    std::string flexibility_level;
    int restart_count = 0;
};

struct WorkflowTaskResult {
    WorkflowTask task;
    std::string status = "failed";
    int exit_code = 2;
    std::string cache_key;
    bool cache_hit = false;
    std::size_t artifact_count = 0;
    std::string message;
    ComputationProvenance provenance;
    std::map<std::string, std::string> summary;
};

std::vector<std::string> split(const std::string& text, char delimiter) {
    std::vector<std::string> result;
    std::stringstream stream(text);
    std::string field;
    while (std::getline(stream, field, delimiter)) result.push_back(field);
    if (!text.empty() && text.back() == delimiter) result.emplace_back();
    return result;
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int index = 2; index < argc; ++index) {
        const std::string option = argv[index];
        if (option == "--fail-fast") {
            options.fail_fast = true;
            continue;
        }
        if (++index >= argc) throw std::invalid_argument(option + " requires a value");
        const std::string value = argv[index];
        if (option == "--manifest") options.manifest_file = value;
        else if (option == "--cache-dir") options.cache_directory = value;
        else if (option == "--output-prefix") options.output_prefix = value;
        else if (option == "--jobs") {
            std::size_t consumed = 0;
            const unsigned long long jobs = std::stoull(value, &consumed);
            if (consumed != value.size() || jobs == 0 || jobs > 256) {
                throw std::invalid_argument("--jobs must be an integer from 1 to 256");
            }
            options.jobs = static_cast<std::size_t>(jobs);
        }
        else throw std::invalid_argument("unknown workflow option: " + option);
    }
    if (options.manifest_file.empty() || options.cache_directory.empty()
        || options.output_prefix.empty()) {
        throw std::invalid_argument(
            "workflow requires --manifest, --cache-dir, and --output-prefix");
    }
    return options;
}

std::filesystem::path resolve_path(const std::filesystem::path& base,
                                   const std::string& path) {
    const std::filesystem::path value(path);
    return value.is_absolute() ? value : (base / value).lexically_normal();
}

std::vector<WorkflowTask> read_manifest(const Options& options) {
    std::ifstream input(options.manifest_file);
    if (!input) throw std::runtime_error("cannot open workflow manifest");
    std::string line;
    if (!std::getline(input, line)) throw std::runtime_error("empty workflow manifest");
    const std::vector<std::string> header = split(line, ',');
    std::map<std::string, std::size_t> columns;
    for (std::size_t index = 0; index < header.size(); ++index) columns[header[index]] = index;
    const std::vector<std::string> required = {
        "schema_version", "task_id", "parent_task_ids", "command", "arguments_file", "result_file",
        "structure_id", "gas_or_mixture", "temperature_K", "pressure_Pa",
        "composition", "framework_model", "flexibility_level", "restart_count"};
    for (const std::string& name : required) {
        if (columns.count(name) == 0) throw std::runtime_error("missing workflow column: " + name);
    }
    const std::filesystem::path base
        = std::filesystem::absolute(options.manifest_file).parent_path();
    std::vector<WorkflowTask> tasks;
    std::set<std::string> task_ids;
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        const std::vector<std::string> fields = split(line, ',');
        if (fields.size() != header.size()) {
            throw std::runtime_error("workflow manifest row width mismatch");
        }
        auto value = [&](const std::string& name) -> const std::string& {
            return fields[columns.at(name)];
        };
        WorkflowTask task;
        if (value("schema_version") != "1") {
            throw std::invalid_argument("workflow schema_version must be 1");
        }
        task.task_id = value("task_id");
        if (!value("parent_task_ids").empty()) {
            task.parent_task_ids = split(value("parent_task_ids"), ';');
        }
        task.command = value("command");
        task.arguments_file = resolve_path(base, value("arguments_file")).string();
        task.result_file = resolve_path(base, value("result_file")).string();
        task.structure_id = value("structure_id");
        task.gas_or_mixture = value("gas_or_mixture");
        task.temperature_K = value("temperature_K");
        task.pressure_Pa = value("pressure_Pa");
        task.composition = value("composition");
        task.framework_model = value("framework_model");
        task.flexibility_level = value("flexibility_level");
        std::size_t consumed = 0;
        task.restart_count = std::stoi(value("restart_count"), &consumed);
        if (consumed != value("restart_count").size() || task.restart_count < 0) {
            throw std::invalid_argument("restart_count must be a nonnegative integer");
        }
        if (task.task_id.empty() || task.command.empty() || task.command == "workflow"
            || task.structure_id.empty() || task.gas_or_mixture.empty()
            || task.framework_model.empty() || task.flexibility_level.empty()
            || !task_ids.insert(task.task_id).second) {
            throw std::invalid_argument("invalid or duplicate workflow task");
        }
        tasks.push_back(task);
    }
    if (tasks.empty()) throw std::invalid_argument("workflow manifest has no tasks");
    return tasks;
}

std::vector<std::string> read_arguments(const WorkflowTask& task) {
    std::ifstream input(task.arguments_file);
    if (!input) throw std::runtime_error("cannot open arguments file: " + task.arguments_file);
    const std::filesystem::path base
        = std::filesystem::path(task.arguments_file).parent_path();
    std::vector<std::string> arguments;
    std::string line;
    std::string previous;
    std::size_t token_index = 0;
    while (std::getline(input, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::string value = line;
        if (task.command == "pes-grid" && token_index < 2
            && !std::filesystem::path(value).is_absolute()) {
            value = (base / value).lexically_normal().string();
        } else if (!value.empty() && value[0] != '-' && !previous.empty()) {
            const std::filesystem::path relative = base / value;
            if (previous == "--output-prefix") value = relative.lexically_normal().string();
            else if (std::filesystem::exists(relative)) value = relative.lexically_normal().string();
        }
        arguments.push_back(value);
        previous = value;
        ++token_index;
    }
    return arguments;
}

CacheKeyInput make_cache_input(
    const WorkflowTask& task,
    const std::vector<std::string>& arguments,
    const std::vector<std::string>& parent_keys) {
    CacheKeyInput input;
    input.stage = task.command;
    input.parent_cache_keys = parent_keys;
    input.normalized_options["git_commit"] = TUTRAST_GIT_COMMIT;
    for (std::size_t index = 0; index < arguments.size(); ++index) {
        const std::string name = "argument_" + std::to_string(index);
        if ((index > 0 && arguments[index - 1] == "--output-prefix")
            || (task.command == "pes-grid" && index == 1)) {
            input.normalized_options[name] = "<output-prefix>";
        } else if (std::filesystem::is_regular_file(arguments[index])) {
            input.input_sha256[name] = sha256_file(arguments[index]);
        } else {
            input.normalized_options[name] = arguments[index];
        }
    }
    if (task.command == "pes-grid" && !arguments.empty()) {
        const std::filesystem::path cif(arguments.front());
        const std::filesystem::path base = cif.parent_path().empty()
            ? std::filesystem::path{"."} : cif.parent_path();
        for (const std::string& filename : {
                 std::string{"pseudo_atoms.def"},
                 std::string{"force_field_mixing_rules.def"}}) {
            std::filesystem::path path = base / filename;
            if (!std::filesystem::is_regular_file(path)) path = filename;
            if (std::filesystem::is_regular_file(path)) {
                input.input_sha256["implicit_" + filename] = sha256_file(path.string());
            }
        }
    }
    return input;
}

std::string read_all(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot read workflow result: " + path);
    return std::string(std::istreambuf_iterator<char>(input),
                       std::istreambuf_iterator<char>());
}

void write_all(const std::string& path, const std::string& value);

std::string task_output_root(const WorkflowTask& task,
                             const std::vector<std::string>& arguments) {
    if (task.command == "pes-grid") {
        return arguments.size() >= 2 ? arguments[1] : std::string{};
    }
    for (std::size_t index = 0; index + 1 < arguments.size(); ++index) {
        if (arguments[index] == "--output-prefix") return arguments[index + 1];
    }
    return {};
}

std::vector<CachedArtifact> collect_task_artifacts(
    const WorkflowTask& task,
    const std::vector<std::string>& arguments) {
    const std::string root = task_output_root(task, arguments);
    if (root.empty()) return {};
    std::vector<CachedArtifact> artifacts;
    if (task.command == "pes-grid") {
        for (const std::string& suffix : {std::string{}, std::string{".json"}}) {
            const std::filesystem::path path = root + suffix;
            if (std::filesystem::is_regular_file(path)) {
                artifacts.push_back({suffix, read_all(path.string())});
            }
        }
        return artifacts;
    }
    const std::filesystem::path root_path(root);
    const std::filesystem::path directory = root_path.parent_path().empty()
        ? std::filesystem::path{"."} : root_path.parent_path();
    const std::string basename = root_path.filename().string();
    if (!std::filesystem::is_directory(directory)) return {};
    for (const auto& entry : std::filesystem::directory_iterator(directory)) {
        if (!entry.is_regular_file()) continue;
        const std::string filename = entry.path().filename().string();
        if (filename.size() <= basename.size()
            || filename.compare(0, basename.size(), basename) != 0
            || filename[basename.size()] != '_') continue;
        artifacts.push_back({filename.substr(basename.size()), read_all(entry.path().string())});
    }
    std::sort(artifacts.begin(), artifacts.end(),
              [](const CachedArtifact& left, const CachedArtifact& right) {
                  return left.suffix < right.suffix;
              });
    return artifacts;
}

void restore_task_artifacts(
    const WorkflowTask& task,
    const std::vector<std::string>& arguments,
    const std::vector<CachedArtifact>& artifacts) {
    const std::string root = task_output_root(task, arguments);
    if (root.empty() && !artifacts.empty()) {
        throw std::runtime_error("cached artifact bundle has no task output root");
    }
    for (const auto& artifact : artifacts) write_all(root + artifact.suffix, artifact.payload);
}

std::string number_after(const std::string& json, const std::string& marker) {
    const std::size_t position = json.find(marker);
    if (position == std::string::npos) return "not_computed";
    const char* begin = json.c_str() + position + marker.size();
    char* end = nullptr;
    (void)std::strtod(begin, &end);
    if (end == begin) return "not_computed";
    return std::string(begin, static_cast<std::size_t>(end - begin));
}

void populate_physical_summary(WorkflowTaskResult& record,
                               const std::string& payload) {
    if (record.task.command == "path") {
        record.summary["barrier"] = number_after(payload, "\"maximum_energy_kjmol\":");
    } else if (record.task.command == "diffusion") {
        record.summary["D_self_infinite"] = "computed_in_result_file";
        record.summary["uncertainty"] = "computed_in_companion_file";
    } else if (record.task.command == "ensemble") {
        record.summary["D_self_infinite"] = "computed_ensemble_in_result_file";
        record.summary["uncertainty"] = "computed_in_result_file";
    } else if (record.task.command == "adsorption"
               || record.task.command == "adsorption-batch") {
        if (payload.find("\"D_self_loading\":{\"status\":\"computed\"")
            != std::string::npos) {
            record.summary["D_self_loading"] = "computed_series_in_result_file";
        }
        if (payload.find("\"D_transport\":{\"status\":\"computed\"")
            != std::string::npos) {
            record.summary["D_transport"] = "computed_series_in_result_file";
        }
        record.summary["uncertainty"] = "computed_in_result_file";
    } else if (record.task.command == "mixture") {
        record.summary["D_MS"] = "computed_matrix_in_result_file";
        record.summary["flux"] = "approximate_model_flux_in_result_file";
        record.summary["alpha_adsorption"] = number_after(
            payload, "\"alpha_adsorption\":{\"status\":\"computed\",\"value\":");
        record.summary["alpha_diffusion"] = number_after(
            payload, "\"alpha_diffusion_framework\":{\"status\":\"computed\",\"value\":");
        record.summary["alpha_flux"] = "not_applicable_model_flux_only";
        record.summary["uncertainty"] = "computed_in_result_file";
        record.summary["upgrade_required"]
            = payload.find("\"upgrade_required\":true") != std::string::npos
            ? "true" : "false";
    } else if (record.task.command == "direct-transport") {
        if (payload.find("\"D_transport\":{\"status\":\"computed\"")
            != std::string::npos) {
            record.summary["D_transport"] = "computed_matrix_in_result_file";
        }
        record.summary["flux"] = "computed_vector_in_result_file";
        record.summary["alpha_flux"] = number_after(
            payload, "\"alpha_flux\":{\"status\":\"computed\",\"value\":");
        record.summary["uncertainty"] = "computed_in_result_file";
    }
}

std::string summary_value(const WorkflowTaskResult& result,
                          const std::string& name) {
    const auto found = result.summary.find(name);
    return found == result.summary.end() ? "not_computed" : found->second;
}

void write_all(const std::string& path, const std::string& value) {
    const std::filesystem::path parent = std::filesystem::path(path).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    if (!output) throw std::runtime_error("cannot restore workflow result: " + path);
    output.write(value.data(), static_cast<std::streamsize>(value.size()));
    if (!output) throw std::runtime_error("cannot restore workflow result: " + path);
}

void json_string(std::ostream& output, const std::string& value) {
    output << '"';
    for (char character : value) {
        if (character == '"' || character == '\\') output << '\\';
        if (character == '\n') output << "\\n";
        else output << character;
    }
    output << '"';
}

std::string html_escape(const std::string& value) {
    std::string result;
    for (char character : value) {
        if (character == '&') result += "&amp;";
        else if (character == '<') result += "&lt;";
        else if (character == '>') result += "&gt;";
        else if (character == '"') result += "&quot;";
        else result.push_back(character);
    }
    return result;
}

void write_summary(const Options& options,
                   const std::vector<WorkflowTaskResult>& results) {
    const std::filesystem::path parent
        = std::filesystem::path(options.output_prefix).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    std::ofstream json(options.output_prefix + "_workflow.json");
    std::ofstream csv(options.output_prefix + "_screening.csv");
    std::ofstream html(options.output_prefix + "_report.html");
    if (!json || !csv || !html) throw std::runtime_error("cannot write workflow summary");
    json << std::setprecision(17);
    csv << std::setprecision(17);
    json << "{\n  \"schema_version\":1,\n  \"jobs\":" << options.jobs
         << ",\n  \"tasks\":[";
    csv << "task_id,structure_id,gas_or_mixture,temperature_K,pressure_Pa,composition,"
           "framework_model,flexibility_level,status,result_file,cache_key,cache_hit,"
           "artifact_count,runtime_seconds,peak_rss_kib,barrier,D_self_infinite,D_self_loading,D_MS,"
           "D_transport,flux,alpha_adsorption,alpha_diffusion,alpha_flux,uncertainty,"
           "confidence_level,upgrade_required,upgrade_reason\n";
    html << "<!doctype html><html><head><meta charset=\"utf-8\"><title>sTuTraSt workflow</title>"
            "<style>body{font-family:sans-serif}table{border-collapse:collapse}"
            "th,td{border:1px solid #ccc;padding:.35rem}</style></head><body>"
            "<h1>sTuTraSt workflow report</h1><p>Maximum concurrent tasks: "
         << options.jobs
         << "</p><table><tr><th>Task</th><th>Stage</th>"
            "<th>Structure</th><th>Gas/mixture</th><th>Status</th><th>Cache</th>"
            "<th>Artifacts</th><th>Wall s</th><th>Message</th></tr>";
    for (std::size_t index = 0; index < results.size(); ++index) {
        if (index != 0) json << ',';
        const auto& result = results[index];
        json << "{\"task_id\":"; json_string(json, result.task.task_id);
        json << ",\"command\":"; json_string(json, result.task.command);
        json << ",\"status\":"; json_string(json, result.status);
        json << ",\"exit_code\":" << result.exit_code
             << ",\"result_file\":"; json_string(json, result.task.result_file);
        json << ",\"cache_key\":"; json_string(json, result.cache_key);
        json << ",\"cache_hit\":" << (result.cache_hit ? "true" : "false")
             << ",\"artifact_count\":" << result.artifact_count
             << ",\"wall_seconds\":" << result.provenance.wall_seconds
             << ",\"cpu_seconds\":" << result.provenance.cpu_seconds
             << ",\"peak_rss_kib\":" << result.provenance.peak_rss_kib
             << ",\"restart_count\":" << result.task.restart_count
             << ",\"message\":"; json_string(json, result.message);
        json << '}';
        csv << result.task.task_id << ',' << result.task.structure_id << ','
            << result.task.gas_or_mixture << ',' << result.task.temperature_K << ','
            << result.task.pressure_Pa << ',' << result.task.composition << ','
            << result.task.framework_model << ',' << result.task.flexibility_level << ','
            << result.status << ',' << result.task.result_file << ',' << result.cache_key << ','
            << (result.cache_hit ? "true" : "false") << ','
            << result.artifact_count << ',' << result.provenance.wall_seconds << ','
            << result.provenance.peak_rss_kib;
        for (const char* field : {
                 "barrier", "D_self_infinite", "D_self_loading", "D_MS",
                 "D_transport", "flux", "alpha_adsorption", "alpha_diffusion",
                 "alpha_flux", "uncertainty", "confidence_level",
                 "upgrade_required", "upgrade_reason"}) {
            csv << ',' << summary_value(result, field);
        }
        csv << '\n';
        html << "<tr><td>" << html_escape(result.task.task_id) << "</td><td>"
             << html_escape(result.task.command) << "</td><td>"
             << html_escape(result.task.structure_id) << "</td><td>"
             << html_escape(result.task.gas_or_mixture) << "</td><td>"
             << html_escape(result.status) << "</td><td>"
             << (result.cache_hit ? "hit" : "miss") << "</td><td>"
             << result.artifact_count << "</td><td>"
             << result.provenance.wall_seconds << "</td><td>"
             << html_escape(result.message) << "</td></tr>";
    }
    json << "]\n}\n";
    html << "</table><p>Physical values remain in each typed result file; unavailable "
            "summary fields use not_computed, never zero.</p></body></html>\n";
}

WorkflowTaskResult execute_task(
    const Options& options,
    const WorkflowTask& task,
    const std::vector<std::string>& parent_keys,
    bool dependency_failed) {
    RuntimeProvenanceTracker tracker;
    WorkflowTaskResult record;
    record.task = task;
    if (dependency_failed) {
        record.status = "dependency_failed";
        record.exit_code = 4;
        record.message = "one or more parent tasks failed";
        record.provenance = tracker.finish({}, false, task.restart_count);
        return record;
    }
    try {
        const std::vector<std::string> arguments = read_arguments(task);
        const CacheKeyInput cache_input = make_cache_input(
            task, arguments, parent_keys);
        record.cache_key = content_addressed_cache_key(cache_input);
        const std::string cached_path = cache_record_path(
            options.cache_directory, record.cache_key);
        if (std::filesystem::exists(cached_path)) {
            const std::string payload = load_cache_record(
                options.cache_directory, record.cache_key);
            write_all(task.result_file, payload);
            const std::vector<CachedArtifact> artifacts = load_cache_artifacts(
                options.cache_directory, record.cache_key);
            restore_task_artifacts(task, arguments, artifacts);
            record.artifact_count = artifacts.size();
            populate_physical_summary(record, payload);
            record.cache_hit = true;
            record.status = "computed";
            record.exit_code = 0;
            record.message = "restored immutable cached result and artifact bundle";
        } else {
            std::vector<std::string> words = {"tutrast", task.command};
            words.insert(words.end(), arguments.begin(), arguments.end());
            std::vector<char*> pointers;
            for (std::string& word : words) pointers.push_back(word.data());
            std::ostringstream task_out;
            std::ostringstream task_err;
            record.exit_code = dispatch_command_line(
                static_cast<int>(pointers.size()), pointers.data(),
                task_out, task_err);
            record.message = task_err.str().empty()
                ? task_out.str() : task_err.str();
            if (record.exit_code != 0
                || !std::filesystem::is_regular_file(task.result_file)) {
                record.status = "failed";
            } else {
                const std::string payload = read_all(task.result_file);
                (void)store_immutable_cache_record(
                    options.cache_directory, cache_input, payload);
                const std::vector<CachedArtifact> artifacts
                    = collect_task_artifacts(task, arguments);
                store_immutable_cache_artifacts(
                    options.cache_directory, record.cache_key, artifacts);
                record.artifact_count = artifacts.size();
                populate_physical_summary(record, payload);
                record.status = "computed";
            }
        }
    } catch (const std::exception& error) {
        record.status = "failed";
        record.exit_code = 2;
        record.message = error.what();
    }
    record.provenance = tracker.finish(
        record.cache_key, record.cache_hit, task.restart_count);
    return record;
}

}  // namespace

int run_workflow_command(int argc, char** argv,
                         std::ostream& out, std::ostream& err) {
    try {
        const Options options = parse_options(argc, argv);
        const std::vector<WorkflowTask> tasks = read_manifest(options);
        std::map<std::string, std::size_t> task_indices;
        for (std::size_t index = 0; index < tasks.size(); ++index) {
            for (const std::string& parent : tasks[index].parent_task_ids) {
                if (task_indices.count(parent) == 0) {
                    throw std::invalid_argument(
                        "workflow parent must precede child: " + parent);
                }
            }
            task_indices.emplace(tasks[index].task_id, index);
        }
        std::map<std::string, WorkflowTaskResult> completed;
        std::vector<std::optional<WorkflowTaskResult>> records(tasks.size());
        std::vector<bool> scheduled(tasks.size(), false);
        bool any_failed = false;
        std::size_t finished = 0;
        while (finished < tasks.size()) {
            std::vector<std::size_t> ready;
            for (std::size_t index = 0; index < tasks.size(); ++index) {
                if (scheduled[index]) continue;
                const bool parents_complete = std::all_of(
                    tasks[index].parent_task_ids.begin(),
                    tasks[index].parent_task_ids.end(),
                    [&](const std::string& parent) {
                        return completed.count(parent) != 0;
                    });
                if (!parents_complete) continue;
                ready.push_back(index);
                if (ready.size() == options.jobs) break;
            }
            if (ready.empty()) {
                throw std::runtime_error("workflow dependency scheduling stalled");
            }
            std::vector<std::pair<std::size_t, std::future<WorkflowTaskResult>>> futures;
            for (const std::size_t index : ready) {
                std::vector<std::string> parent_keys;
                bool dependency_failed = false;
                for (const std::string& parent : tasks[index].parent_task_ids) {
                    const WorkflowTaskResult& parent_result = completed.at(parent);
                    dependency_failed = dependency_failed
                        || parent_result.status == "failed"
                        || parent_result.status == "dependency_failed";
                    parent_keys.push_back(parent_result.cache_key);
                }
                scheduled[index] = true;
                futures.emplace_back(index, std::async(
                    std::launch::async, execute_task,
                    std::cref(options), std::cref(tasks[index]),
                    std::move(parent_keys), dependency_failed));
            }
            for (auto& [index, future] : futures) {
                WorkflowTaskResult record = future.get();
                any_failed = any_failed
                    || record.status == "failed"
                    || record.status == "dependency_failed";
                completed.emplace(record.task.task_id, record);
                records[index] = std::move(record);
                ++finished;
            }
            if (options.fail_fast && any_failed) break;
        }
        std::vector<WorkflowTaskResult> results;
        for (auto& record : records) {
            if (record.has_value()) results.push_back(std::move(*record));
        }
        write_summary(options, results);
        out << "Workflow tasks=" << results.size()
            << ", failed=" << (any_failed ? "true" : "false") << '\n';
        return any_failed ? 3 : 0;
    } catch (const std::exception& error) {
        err << "Error: " << error.what() << '\n';
        return 2;
    }
}
