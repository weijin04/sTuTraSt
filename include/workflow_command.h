#ifndef TUTRAST_WORKFLOW_COMMAND_H
#define TUTRAST_WORKFLOW_COMMAND_H

#include <iosfwd>

int run_workflow_command(int argc, char** argv,
                         std::ostream& out, std::ostream& err);

#endif
