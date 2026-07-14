#ifndef TUTRAST_CLI_H
#define TUTRAST_CLI_H

#include <iosfwd>

int dispatch_command_line(int argc, char** argv, std::ostream& out, std::ostream& err);

#endif
