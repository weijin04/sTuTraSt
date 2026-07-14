#ifndef TUTRAST_PES_GRID_COMMAND_H
#define TUTRAST_PES_GRID_COMMAND_H

#include <iosfwd>

int run_pes_grid_command(int argc, char** argv,
                         std::ostream& out, std::ostream& err);

#endif
