#include "workflow_cache.h"

#include "sha256.h"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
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
    if (cache_directory.empty() || cache_key.size() != 64
        || cache_key.find_first_not_of("0123456789abcdef") != std::string::npos) {
        throw std::invalid_argument("valid cache directory and key are required");
    }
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
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
    const std::filesystem::path temporary = directory /
        ("result.tmp." + std::to_string(nonce) + "."
         + std::to_string(std::hash<std::thread::id>{}(std::this_thread::get_id())));
    {
        std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
        if (!output) throw std::runtime_error("cannot create cache temporary record");
        output.write(payload.data(), static_cast<std::streamsize>(payload.size()));
        output.flush();
        if (!output) throw std::runtime_error("cannot write cache temporary record");
    }
    std::error_code error;
    std::filesystem::rename(temporary, record, error);
    if (error) {
        std::filesystem::remove(temporary);
        if (std::filesystem::exists(record) && read_all(record) == payload) {
            result.cache_hit = true;
            return result;
        }
        throw std::runtime_error("cannot atomically publish cache record: " + error.message());
    }
    return result;
}
