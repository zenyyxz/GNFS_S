#ifndef LANCZOS_H
#define LANCZOS_H

#include <vector>
#include <cstdint>

namespace gnfs {

class BlockLanczos {
public:
    // Solve Mx = 0 over GF(2)
    // M is given as a list of rows, each row is a list of column indices
    static std::vector<std::vector<uint8_t>> solve(const std::vector<std::vector<size_t>>& matrix, size_t num_cols);
};

} // namespace gnfs

#endif // LANCZOS_H
