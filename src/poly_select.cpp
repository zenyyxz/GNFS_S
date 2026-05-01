#include "poly_select.h"
#include "math_utils.h"
#include <cmath>

namespace gnfs {

GNFS_Polynomials PolySelect::select(const BigInt& n, int degree) {
    GNFS_Polynomials polys;
    
    // Binary search for m such that m^degree <= n. 
    // This provides the base for the base-m expansion.
    BigInt low = 1, high = n;
    BigInt m;
    while (low <= high) {
        BigInt mid = low + (high - low) / 2;
        BigInt p = 1;
        bool overflow = false;
        for (int i = 0; i < degree; ++i) {
            p *= mid;
            if (p > n) { overflow = true; break; }
        }
        if (overflow) {
            high = mid - 1;
        } else {
            m = mid;
            low = mid + 1;
        }
    }

    polys.m = m;
    
    // Rational: g(x) = x - m
    polys.g.push_back(-m);
    polys.g.push_back(BigInt(1));

    // Algebraic: f(x) = base-m expansion of n
    BigInt temp_n = n;
    while (temp_n > 0) {
        polys.f.push_back(temp_n % m);
        temp_n /= m;
    }
    
    while (polys.f.size() <= (size_t)degree) {
        polys.f.push_back(0);
    }

    return polys;
}

} // namespace gnfs
