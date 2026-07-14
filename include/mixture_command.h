#ifndef TUTRAST_MIXTURE_COMMAND_H
#define TUTRAST_MIXTURE_COMMAND_H

#include <iosfwd>

int run_mixture_command(int argc, char** argv,
                        std::ostream& out, std::ostream& err);

#endif
