#include "square_root.h"
#include "math_utils.h"
#include <map>

namespace gnfs {

BigInt SquareRoot::solve(const std::vector<Relation>& relations, const std::vector<uint8_t>& dependency, const GNFS_Polynomials& polys, const BigInt& n) {
    // Square root of Product (a - mb) in Z.
    // We calculate this modulo N by summing prime exponents/2.
    
    std::map<int, int> rational_counts;
    for (size_t i = 0; i < dependency.size(); ++i) {
        if (dependency[i]) {
            for (int p_idx : relations[i].rational_primes) {
                rational_counts[p_idx]++;
            }
        }
    }

    auto primes = MathUtils::generatePrimes(1000); 
    
    BigInt x(1);
    for (auto const& [p_idx, count] : rational_counts) {
        // Exponent must be even for a perfect square.
        x = (x * MathUtils::modPow(primes[p_idx], BigInt(count / 2), n)) % n;
    }

    // TODO: Montgomery Square Root for the algebraic side.
    
    return x; 
}

} // namespace gnfs
