#include "workflow_cache.h"

#include "sha256.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition) {
    if (!condition) {
        std::cerr << "workflow cache test failed\n";
        std::exit(1);
    }
}

}  // namespace

int main() {
    CacheKeyInput left;
    left.stage = "path";
    left.input_sha256 = {{"grid", sha256_text("grid")},
                         {"processes", sha256_text("processes")}};
    left.normalized_options = {{"neighbors", "26"}, {"metric", "minimax"}};
    left.parent_cache_keys = {sha256_text("basins"), sha256_text("grid-parent")};
    CacheKeyInput right = left;
    right.parent_cache_keys = {sha256_text("grid-parent"), sha256_text("basins")};
    require(canonical_cache_identity(left) == canonical_cache_identity(right));
    require(content_addressed_cache_key(left) == content_addressed_cache_key(right));
    right.normalized_options["neighbors"] = "18";
    require(content_addressed_cache_key(left) != content_addressed_cache_key(right));

    const std::filesystem::path root
        = std::filesystem::temp_directory_path() / "tutrast-workflow-cache-test";
    std::filesystem::remove_all(root);
    const CacheStoreResult first = store_immutable_cache_record(
        root.string(), left, "{\"value\":1}\n");
    require(!first.cache_hit);
    require(std::filesystem::exists(first.record_path));
    require(cache_record_path(root.string(), first.cache_key) == first.record_path);
    require(load_cache_record(root.string(), first.cache_key) == "{\"value\":1}\n");
    const CacheStoreResult second = store_immutable_cache_record(
        root.string(), left, "{\"value\":1}\n");
    require(second.cache_hit);
    require(second.cache_key == first.cache_key);
    bool collision_rejected = false;
    try {
        (void)store_immutable_cache_record(
            root.string(), left, "{\"value\":2}\n");
    } catch (const std::runtime_error&) {
        collision_rejected = true;
    }
    require(collision_rejected);
    store_immutable_cache_artifacts(root.string(), first.cache_key, {
        {"_path.csv", "frame,data\n0,1\n"},
        {"_path.svg", "<svg/>\n"}});
    const std::vector<CachedArtifact> artifacts
        = load_cache_artifacts(root.string(), first.cache_key);
    require(artifacts.size() == 2);
    require(artifacts[0].suffix == "_path.csv");
    require(artifacts[0].payload == "frame,data\n0,1\n");
    require(artifacts[1].suffix == "_path.svg");
    bool artifact_mutation_rejected = false;
    try {
        store_immutable_cache_artifacts(root.string(), first.cache_key, {
            {"_path.csv", "changed\n"}, {"_path.svg", "<svg/>\n"}});
    } catch (const std::runtime_error&) {
        artifact_mutation_rejected = true;
    }
    require(artifact_mutation_rejected);
    bool unsafe_suffix_rejected = false;
    try {
        store_immutable_cache_artifacts(root.string(), first.cache_key, {
            {"../escape", "payload"}});
    } catch (const std::invalid_argument&) {
        unsafe_suffix_rejected = true;
    }
    require(unsafe_suffix_rejected);
    std::filesystem::remove_all(root);
    return 0;
}
