#include "siever.h"
#include "math_utils.h"
#include <cmath>
#include <iostream>

namespace gnfs {

Siever::Siever(const GNFS_Polynomials& polys, const BigInt& n, uint64_t B1, uint64_t B2)
    : polys(polys), n(n), B1(B1), B2(B2) {
    generate_factor_bases();
}

void Siever::generate_factor_bases() {
    auto primes = MathUtils::generatePrimes(std::max(B1, B2));
    for (const auto& p : primes) {
        if (p <= B1) rational_fb.push_back(p);
        if (p <= B2) {
            auto roots = MathUtils::polyRootsModP(polys.f, p);
            for (const auto& r : roots) {
                algebraic_fb.push_back({p, r});
            }
        }
    }
}

void Siever::sieve(int64_t a_min, int64_t a_max, uint64_t b_min, uint64_t b_max) {
    size_t a_width = a_max - a_min + 1;
    std::vector<uint8_t> sieve_array(a_width);

    for (uint64_t b = b_min; b <= b_max; ++b) {
        if (b == 0) continue;
        
        std::fill(sieve_array.begin(), sieve_array.end(), 0);

        // Rational side: a - mb = 0 mod p
        for (size_t i = 0; i < rational_fb.size(); ++i) {
            uint64_t p = rational_fb[i].toUint64();
            uint8_t log_p = (uint8_t)(std::log2((float)p) * 16);

            BigInt m_b = (polys.m * BigInt(b)) % BigInt(p);
            int64_t first_a = (int64_t)m_b.toUint64();
            
            while (first_a < a_min) first_a += p;
            while (first_a - (int64_t)p >= a_min) first_a -= p;

            for (int64_t a = first_a; a <= a_max; a += p) {
                sieve_array[a - a_min] += log_p;
            }
        }

        // Algebraic side: a - br = 0 mod p
        for (size_t i = 0; i < algebraic_fb.size(); ++i) {
            uint64_t p = algebraic_fb[i].first.toUint64();
            uint64_t r = algebraic_fb[i].second.toUint64();
            uint8_t log_p = (uint8_t)(std::log2((float)p) * 16);

            int64_t first_a = (int64_t)((b * r) % p);

            while (first_a < a_min) first_a += p;
            while (first_a - (int64_t)p >= a_min) first_a -= p;

            for (int64_t a = first_a; a <= a_max; a += p) {
                sieve_array[a - a_min] += log_p;
            }
        }

        // Candidate harvesting. 
        // Threshold check followed by trial division.
        for (int64_t a = a_min; a <= a_max; ++a) {
            if (sieve_array[a - a_min] > 100) { 
                if (MathUtils::gcd(std::abs(a), b) != 1) continue;

                BigInt g_val = BigInt(a) - polys.m * BigInt(b);
                g_val.set_negative(false);

                Relation rel;
                rel.a = a;
                rel.b = b;
                
                BigInt temp_g = g_val;
                for (size_t i = 0; i < rational_fb.size(); ++i) {
                    uint64_t p = rational_fb[i].toUint64();
                    while (temp_g > 0 && temp_g % BigInt(p) == 0) {
                        rel.rational_primes.push_back(i);
                        temp_g /= BigInt(p);
                    }
                }

                if (temp_g == 1) {
                    // TODO: Full algebraic side smoothness check
                    relations.push_back(rel);
                }
            }
        }
    }
}

} // namespace gnfs
