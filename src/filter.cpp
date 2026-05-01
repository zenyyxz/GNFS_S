#include "filter.h"
#include <set>

namespace gnfs {

std::vector<std::vector<size_t>> Filter::build_matrix(const std::vector<Relation>& relations, size_t num_rational_fb, size_t num_algebraic_fb) {
    std::vector<std::vector<size_t>> matrix;
    
    for (const auto& rel : relations) {
        std::map<size_t, int> counts;
        
        for (int p_idx : rel.rational_primes) {
            counts[p_idx]++;
        }
        
        for (int p_idx : rel.algebraic_primes) {
            counts[num_rational_fb + p_idx]++;
        }
        
        // Rows of the matrix in GF(2)
        std::vector<size_t> row;
        for (auto const& [idx, count] : counts) {
            if (count % 2 != 0) {
                row.push_back(idx);
            }
        }
        matrix.push_back(row);
    }
    
    return matrix;
}

} // namespace gnfs
