#ifndef TUTRAST_ADSORPTION_COMMAND_H
#define TUTRAST_ADSORPTION_COMMAND_H

#include "adsorption_analysis.h"

#include <iosfwd>
#include <string>

struct AdsorptionJobOptions {
    std::string isotherm;
    std::string structure_id;
    std::string gas;
    std::string source_program;
    std::string source_version;
    std::string source_kind;
    std::string charge_version;
    std::string electrostatics_method;
    AdsorptionLoadingBasis loading_basis = AdsorptionLoadingBasis::Unknown;
    std::string output_prefix = "adsorption";
    double temperature_K = 0.0;
    LoadingCorrectionOptions correction;
};

AdsorptionAnalysisResult execute_adsorption_job(const AdsorptionJobOptions& options);

int run_adsorption_command(int argc, char** argv,
                           std::ostream& out, std::ostream& err);

#endif
