#ifndef SIEVER_H
#define SIEVER_H

#include "bigint.h"
#include "poly_select.h"
#include <vector>

namespace gnfs {

struct Relation {
    int64_t a;
    uint64_t b;
    std::vector<int> rational_primes;
    std::vector<int> algebraic_primes;
    std::vector<uint8_t> quad_chars;
};

class Siever {
public:
    Siever(const GNFS_Polynomials& polys, const BigInt& n, uint64_t B1, uint64_t B2);
    
    void sieve(int64_t a_min, int64_t a_max, uint64_t b_min, uint64_t b_max);
    const std::vector<Relation>& get_relations() const { return relations; }
    const std::vector<BigInt>& get_rational_fb() const { return rational_fb; }
    size_t get_rational_fb_size() const { return rational_fb.size(); }
    size_t get_algebraic_fb_size() const { return algebraic_fb.size(); }
    size_t get_quad_fb_size() const { return quad_fb.size(); }

private:
    GNFS_Polynomials polys;
    BigInt n;
    uint64_t B1, B2;
    std::vector<Relation> relations;
    
    std::vector<BigInt> rational_fb;
    std::vector<std::pair<BigInt, BigInt>> algebraic_fb; // (p, r) where f(r) = 0 mod p
    std::vector<std::pair<BigInt, BigInt>> quad_fb;      // Large (q, r) for quadratic characters

    void generate_factor_bases();
};

} // namespace gnfs

#endif // SIEVER_H
