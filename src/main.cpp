#include "cli.h"

#include <iostream>

int main(int argc, char** argv) {
    return dispatch_command_line(argc, argv, std::cout, std::cerr);
}
