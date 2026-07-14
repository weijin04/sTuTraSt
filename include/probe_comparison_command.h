#ifndef TUTRAST_PROBE_COMPARISON_COMMAND_H
#define TUTRAST_PROBE_COMPARISON_COMMAND_H

#include <iosfwd>

int run_probe_comparison_command(int argc, char** argv,
                                 std::ostream& out, std::ostream& err);

#endif
