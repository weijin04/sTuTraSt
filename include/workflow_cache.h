#ifndef TUTRAST_WORKFLOW_CACHE_H
#define TUTRAST_WORKFLOW_CACHE_H

#include <map>
#include <string>
#include <vector>

struct CacheKeyInput {
    int schema_version = 1;
    std::string stage;
    std::map<std::string, std::string> input_sha256;
    std::map<std::string, std::string> normalized_options;
    std::vector<std::string> parent_cache_keys;
};

struct CacheStoreResult {
    std::string cache_key;
    std::string record_path;
    bool cache_hit = false;
};

struct CachedArtifact {
    std::string suffix;
    std::string payload;
};

std::string canonical_cache_identity(const CacheKeyInput& input);
std::string content_addressed_cache_key(const CacheKeyInput& input);
std::string cache_record_path(
    const std::string& cache_directory,
    const std::string& cache_key);
std::string load_cache_record(
    const std::string& cache_directory,
    const std::string& cache_key);
CacheStoreResult store_immutable_cache_record(
    const std::string& cache_directory,
    const CacheKeyInput& input,
    const std::string& payload);

void store_immutable_cache_artifacts(
    const std::string& cache_directory,
    const std::string& cache_key,
    const std::vector<CachedArtifact>& artifacts);

std::vector<CachedArtifact> load_cache_artifacts(
    const std::string& cache_directory,
    const std::string& cache_key);

#endif
