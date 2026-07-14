#ifndef TUTRAST_ADSORPTION_BATCH_COMMAND_H
#define TUTRAST_ADSORPTION_BATCH_COMMAND_H

#include <iosfwd>

int run_adsorption_batch_command(int argc, char** argv,
                                 std::ostream& out, std::ostream& err);

#endif
