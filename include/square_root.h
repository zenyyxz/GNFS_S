#ifndef SQUARE_ROOT_H
#define SQUARE_ROOT_H

#include "bigint.h"
#include "siever.h"
#include "poly_select.h"

namespace gnfs {

class SquareRoot {
public:
    static BigInt solve(const std::vector<Relation>& relations, const std::vector<uint8_t>& dependency, const GNFS_Polynomials& polys, const BigInt& n);
};

} // namespace gnfs

#endif // SQUARE_ROOT_H
