#ifndef TUTRAST_CONVERGENCE_COMMAND_H
#define TUTRAST_CONVERGENCE_COMMAND_H

#include <iosfwd>

int run_convergence_command(int argc, char** argv,
                            std::ostream& out, std::ostream& err);

#endif
