#ifndef TUTRAST_DIRECT_TRANSPORT_COMMAND_H
#define TUTRAST_DIRECT_TRANSPORT_COMMAND_H

#include <iosfwd>

int run_direct_transport_command(int argc, char** argv,
                                 std::ostream& out, std::ostream& err);

#endif
