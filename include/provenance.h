#ifndef TUTRAST_PROVENANCE_H
#define TUTRAST_PROVENANCE_H

#include <map>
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
};

#endif
