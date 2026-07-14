#ifndef TUTRAST_ENSEMBLE_MANIFEST_H
#define TUTRAST_ENSEMBLE_MANIFEST_H

#include <map>
#include <string>
#include <vector>

struct ConformerManifestRow {
    std::string conformer_id;
    std::string structure_file;
    std::string grid_file;
    double original_weight = 0.0;
    double effective_weight = 0.0;
    double temperature_K = 0.0;
    std::map<std::string, std::string> optional_files;
};

struct EnsembleManifest {
    std::string source_path;
    std::vector<ConformerManifestRow> rows;
    std::vector<std::string> zero_weight_conformer_ids;
    std::vector<std::string> warnings;
    bool weights_normalized = false;
};

EnsembleManifest read_ensemble_manifest(const std::string& path,
                                        bool normalize_weights);

#endif
