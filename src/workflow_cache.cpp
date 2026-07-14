#include "workflow_cache.h"

#include "sha256.h"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace {

void append_field(std::ostringstream& output,
                  const std::string& name,
                  const std::string& value) {
    output << name.size() << ':' << name << '=' << value.size() << ':' << value << '\n';
}

std::string read_all(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot read cache record: " + path.string());
    return std::string(std::istreambuf_iterator<char>(input),
                       std::istreambuf_iterator<char>());
}

void validate_key(const std::string& cache_key) {
    if (cache_key.size() != 64
        || cache_key.find_first_not_of("0123456789abcdef") != std::string::npos) {
        throw std::invalid_argument("cache key must be lowercase SHA-256");
    }
}

void validate_suffix(const std::string& suffix) {
    if (suffix.find_first_of("/\\\t\r\n") != std::string::npos
        || suffix.find("..") != std::string::npos) {
        throw std::invalid_argument("cache artifact suffix must be a safe filename suffix");
    }
}

void write_immutable(const std::filesystem::path& path,
                     const std::string& payload) {
    std::filesystem::create_directories(path.parent_path());
    if (std::filesystem::exists(path)) {
        if (read_all(path) != payload) {
            throw std::runtime_error("immutable cache artifact collision: " + path.string());
        }
        return;
    }
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
    const std::filesystem::path temporary = path.parent_path() /
        (path.filename().string() + ".tmp." + std::to_string(nonce) + "."
         + std::to_string(std::hash<std::thread::id>{}(std::this_thread::get_id())));
    {
        std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
        if (!output) throw std::runtime_error("cannot create cache temporary artifact");
        output.write(payload.data(), static_cast<std::streamsize>(payload.size()));
        output.flush();
        if (!output) throw std::runtime_error("cannot write cache temporary artifact");
    }
    std::error_code error;
    std::filesystem::rename(temporary, path, error);
    if (error) {
        std::filesystem::remove(temporary);
        if (std::filesystem::exists(path) && read_all(path) == payload) return;
        throw std::runtime_error("cannot atomically publish cache artifact: " + error.message());
    }
}

}  // namespace

std::string canonical_cache_identity(const CacheKeyInput& input) {
    if (input.schema_version <= 0 || input.stage.empty()) {
        throw std::invalid_argument("cache schema version and stage are required");
    }
    std::ostringstream output;
    append_field(output, "schema_version", std::to_string(input.schema_version));
    append_field(output, "stage", input.stage);
    for (const auto& [name, hash] : input.input_sha256) {
        if (name.empty() || hash.size() != 64
            || hash.find_first_not_of("0123456789abcdef") != std::string::npos) {
            throw std::invalid_argument("cache input hashes must be named lowercase SHA-256");
        }
        append_field(output, "input." + name, hash);
    }
    for (const auto& [name, value] : input.normalized_options) {
        if (name.empty()) throw std::invalid_argument("cache option name cannot be empty");
        append_field(output, "option." + name, value);
    }
    std::vector<std::string> parents = input.parent_cache_keys;
    std::sort(parents.begin(), parents.end());
    if (std::adjacent_find(parents.begin(), parents.end()) != parents.end()) {
        throw std::invalid_argument("duplicate parent cache key");
    }
    for (const std::string& parent : parents) {
        if (parent.size() != 64
            || parent.find_first_not_of("0123456789abcdef") != std::string::npos) {
            throw std::invalid_argument("parent cache keys must be lowercase SHA-256");
        }
        append_field(output, "parent", parent);
    }
    return output.str();
}

std::string content_addressed_cache_key(const CacheKeyInput& input) {
    return sha256_text(canonical_cache_identity(input));
}

std::string cache_record_path(
    const std::string& cache_directory,
    const std::string& cache_key) {
    if (cache_directory.empty()) {
        throw std::invalid_argument("valid cache directory and key are required");
    }
    validate_key(cache_key);
    return (std::filesystem::path(cache_directory) / cache_key.substr(0, 2)
            / cache_key / "result.json").string();
}

std::string load_cache_record(
    const std::string& cache_directory,
    const std::string& cache_key) {
    return read_all(cache_record_path(cache_directory, cache_key));
}

CacheStoreResult store_immutable_cache_record(
    const std::string& cache_directory,
    const CacheKeyInput& input,
    const std::string& payload) {
    if (cache_directory.empty() || payload.empty()) {
        throw std::invalid_argument("cache directory and payload are required");
    }
    CacheStoreResult result;
    result.cache_key = content_addressed_cache_key(input);
    const std::filesystem::path record
        = cache_record_path(cache_directory, result.cache_key);
    const std::filesystem::path directory = record.parent_path();
    result.record_path = record.string();
    std::filesystem::create_directories(directory);
    if (std::filesystem::exists(record)) {
        if (read_all(record) != payload) {
            throw std::runtime_error(
                "immutable cache key collision or changed result payload: "
                + result.cache_key);
        }
        result.cache_hit = true;
        return result;
    }
    write_immutable(record, payload);
    return result;
}

void store_immutable_cache_artifacts(
    const std::string& cache_directory,
    const std::string& cache_key,
    const std::vector<CachedArtifact>& artifacts) {
    if (cache_directory.empty()) throw std::invalid_argument("cache directory is required");
    validate_key(cache_key);
    std::map<std::string, std::string> by_suffix;
    for (const auto& artifact : artifacts) {
        validate_suffix(artifact.suffix);
        if (artifact.payload.empty()) {
            throw std::invalid_argument("empty cache artifacts are not supported");
        }
        if (!by_suffix.emplace(artifact.suffix, artifact.payload).second) {
            throw std::invalid_argument("duplicate cache artifact suffix");
        }
    }
    const std::filesystem::path directory
        = std::filesystem::path(cache_record_path(cache_directory, cache_key)).parent_path();
    std::string manifest;
    for (const auto& [suffix, payload] : by_suffix) {
        const std::string hash = sha256_text(payload);
        manifest += suffix + '\t' + hash + '\n';
        write_immutable(directory / "artifacts" / (hash + ".bin"), payload);
    }
    write_immutable(directory / "artifacts.tsv", manifest);
}

std::vector<CachedArtifact> load_cache_artifacts(
    const std::string& cache_directory,
    const std::string& cache_key) {
    if (cache_directory.empty()) throw std::invalid_argument("cache directory is required");
    validate_key(cache_key);
    const std::filesystem::path directory
        = std::filesystem::path(cache_record_path(cache_directory, cache_key)).parent_path();
    const std::filesystem::path manifest_path = directory / "artifacts.tsv";
    if (!std::filesystem::exists(manifest_path)) return {};
    std::istringstream manifest(read_all(manifest_path));
    std::vector<CachedArtifact> result;
    std::string line;
    std::string previous_suffix;
    while (std::getline(manifest, line)) {
        const std::size_t separator = line.find('\t');
        if (separator == std::string::npos || line.find('\t', separator + 1) != std::string::npos) {
            throw std::runtime_error("invalid cache artifact manifest");
        }
        CachedArtifact artifact;
        artifact.suffix = line.substr(0, separator);
        const std::string hash = line.substr(separator + 1);
        validate_suffix(artifact.suffix);
        validate_key(hash);
        if (!result.empty() && artifact.suffix <= previous_suffix) {
            throw std::runtime_error("cache artifact manifest is not uniquely sorted");
        }
        artifact.payload = read_all(directory / "artifacts" / (hash + ".bin"));
        if (sha256_text(artifact.payload) != hash) {
            throw std::runtime_error("cache artifact hash mismatch");
        }
        previous_suffix = artifact.suffix;
        result.push_back(std::move(artifact));
    }
    return result;
}
