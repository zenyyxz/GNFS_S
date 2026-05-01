#include "lanczos.h"
#include <iostream>
#include <algorithm>

namespace gnfs {

typedef uint64_t block_t; // 64 bits block for Block Lanczos

// Simplified Block Lanczos solver for GF(2)
// For now, let's implement a basic Gaussian Elimination to verify the pipeline,
// then optimize to Block Lanczos if needed for larger matrices.
// "No libraries" means we have to be careful with memory and complexity.

std::vector<std::vector<uint8_t>> BlockLanczos::solve(const std::vector<std::vector<size_t>>& matrix, size_t num_cols) {
    size_t num_rows = matrix.size();
    
    // bit_matrix[i] contains the row-vector representation of relation i.
    // augmented[i] tracks the linear combination of original relations.
    std::vector<std::vector<uint64_t>> bit_matrix(num_rows, std::vector<uint64_t>((num_cols + 63) / 64, 0));
    std::vector<std::vector<uint64_t>> augmented(num_rows, std::vector<uint64_t>((num_rows + 63) / 64, 0));

    for (size_t i = 0; i < num_rows; ++i) {
        for (size_t col : matrix[i]) {
            bit_matrix[i][col / 64] |= (1ULL << (col % 64));
        }
        augmented[i][i / 64] |= (1ULL << (i % 64));
    }

    size_t pivot_row = 0;
    for (size_t col = 0; col < num_cols && pivot_row < num_rows; ++col) {
        size_t sel = pivot_row;
        while (sel < num_rows && !(bit_matrix[sel][col / 64] & (1ULL << (col % 64)))) {
            sel++;
        }
        if (sel == num_rows) continue;

        std::swap(bit_matrix[sel], bit_matrix[pivot_row]);
        std::swap(augmented[sel], augmented[pivot_row]);

        for (size_t i = 0; i < num_rows; ++i) {
            if (i != pivot_row && (bit_matrix[i][col / 64] & (1ULL << (col % 64)))) {
                for (size_t j = 0; j < bit_matrix[i].size(); ++j) {
                    bit_matrix[i][j] ^= bit_matrix[pivot_row][j];
                }
                for (size_t j = 0; j < augmented[i].size(); ++j) {
                    augmented[i][j] ^= augmented[pivot_row][j];
                }
            }
        }
        pivot_row++;
    }

    std::vector<std::vector<uint8_t>> nullspace;
    for (size_t i = pivot_row; i < num_rows; ++i) {
        // Check if bit_matrix[i] is all zeros
        bool all_zero = true;
        for (uint64_t val : bit_matrix[i]) {
            if (val != 0) { all_zero = false; break; }
        }
        if (all_zero) {
            std::vector<uint8_t> dependency;
            for (size_t j = 0; j < num_rows; ++j) {
                if (augmented[i][j / 64] & (1ULL << (j % 64))) {
                    dependency.push_back(1);
                } else {
                    dependency.push_back(0);
                }
            }
            nullspace.push_back(dependency);
        }
    }

    std::cout << "Found " << nullspace.size() << " nullspace vectors." << std::endl;
    return nullspace;
}

} // namespace gnfs
