#ifndef CUBE_PARSER_H
#define CUBE_PARSER_H

#include "types.h"
#include "grid_geometry.h"
#include "potential_grid.h"
#include <optional>
#include <string>
#include <vector>
#include <array>

class CubeParser {
public:
    // Parse cube file and return grid dimensions, grid size, and potential data
    static bool parse(const std::string& filename, int energy_unit,
                     std::array<int, 3>& ngrid,
                     std::array<double, 3>& grid_size,
                     std::vector<std::vector<double>>& pot_data,
                     GridGeometry* geometry = nullptr);

    // Streams values directly into final x-fastest storage, avoiding the
    // legacy raw/transposed/row copies used by compatibility analysis.
    static std::optional<PotentialGrid> parse_streaming_grid(
        const std::string& filename, int energy_unit);
    
private:
    // Convert energy units
    static double convert_energy(double energy, int from_unit);
};

#endif // CUBE_PARSER_H
