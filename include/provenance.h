#ifndef TUTRAST_PROVENANCE_H
#define TUTRAST_PROVENANCE_H

#include <map>
#include <cstdint>
#include <string>
#include <vector>

struct InputArtifactProvenance {
    std::string role;
    std::string path;
    std::string sha256;
};

struct ComputationProvenance {
    std::string code_version;
    std::string git_commit;
    std::string compiler;
    std::string build_type;
    std::string command_line;
    std::vector<InputArtifactProvenance> inputs;
    std::map<std::string, std::string> units;
    std::map<std::string, std::string> external_program_versions;
    std::vector<std::string> warnings;
    std::string generated_at_utc;
    std::string cpu_model;
    std::string gpu_info;
    int thread_count = 1;
    double wall_seconds = 0.0;
    double cpu_seconds = 0.0;
    long peak_rss_kib = -1;
    std::vector<std::uint64_t> random_seeds;
    std::vector<std::string> intermediate_files;
    std::vector<std::string> parent_result_ids;
    std::string cache_key;
    bool cache_hit = false;
    int restart_count = 0;
};

#endif
