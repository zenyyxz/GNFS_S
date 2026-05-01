#ifndef POLY_SELECT_H
#define POLY_SELECT_H

#include "bigint.h"
#include <vector>

namespace gnfs {

struct GNFS_Polynomials {
    std::vector<BigInt> f; // Algebraic
    std::vector<BigInt> g; // Rational
    BigInt m;              // Root mod N
};

class PolySelect {
public:
    static GNFS_Polynomials select(const BigInt& n, int degree);
};

} // namespace gnfs

#endif // POLY_SELECT_H
