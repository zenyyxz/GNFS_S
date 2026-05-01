#include "siever.h"
#include "math_utils.h"
#include <cmath>
#include <iostream>

#include <thread>
#include <mutex>

namespace gnfs {

Siever::Siever(const GNFS_Polynomials& polys, const BigInt& n, uint64_t B1, uint64_t B2)
    : polys(polys), n(n), B1(B1), B2(B2) {
    generate_factor_bases();
}

void Siever::generate_factor_bases() {
    rational_fb.push_back(BigInt(-1)); // Index 0 is the sign
    auto primes = MathUtils::generatePrimes(std::max(B1, B2) + 2000); 
    for (const auto& p : primes) {
        if (p <= B1) rational_fb.push_back(p);
        if (p <= B2) {
            auto roots = MathUtils::polyRootsModP(polys.f, p);
            for (const auto& r : roots) {
                algebraic_fb.push_back({p, r});
            }
        }

        if (p > B2 && quad_fb.size() < 30) {
            auto roots = MathUtils::polyRootsModP(polys.f, p);
            if (!roots.empty()) {
                quad_fb.push_back({p, roots[0]});
            }
        }
    }
}

void Siever::sieve(int64_t a_min, int64_t a_max, uint64_t b_min, uint64_t b_max) {
    size_t num_threads = std::thread::hardware_concurrency();
    if (num_threads == 0) num_threads = 1;
    
    std::vector<std::thread> threads;
    std::mutex rel_mutex;
    
    uint64_t b_total = b_max - b_min + 1;
    uint64_t b_per_thread = b_total / num_threads;

    for (size_t t = 0; t < num_threads; ++t) {
        uint64_t start_b = b_min + t * b_per_thread;
        uint64_t end_b = (t == num_threads - 1) ? b_max : start_b + b_per_thread - 1;

        threads.emplace_back([this, a_min, a_max, start_b, end_b, &rel_mutex]() {
            size_t a_width = a_max - a_min + 1;
            std::vector<uint8_t> sieve_array(a_width);

            for (uint64_t b = start_b; b <= end_b; ++b) {
                if (b == 0) continue;
                
                std::fill(sieve_array.begin(), sieve_array.end(), 0);

                // Rational side
                for (size_t i = 0; i < rational_fb.size(); ++i) {
                    uint64_t p = rational_fb[i].toUint64();
                    uint8_t log_p = (uint8_t)(std::log2((float)p) * 16);

                    BigInt m_b_bi = (polys.m * BigInt(b)) % BigInt(p);
                    int64_t first_a = (int64_t)m_b_bi.toUint64();
                    
                    while (first_a < a_min) first_a += p;
                    while (first_a - (int64_t)p >= a_min) first_a -= p;

                    for (int64_t a = first_a; a <= a_max; a += p) {
                        sieve_array[a - a_min] += log_p;
                    }
                }

                // Algebraic side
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

                for (int64_t a = a_min; a <= a_max; ++a) {
                    if (sieve_array[a - a_min] > 60) {
                        if (MathUtils::gcd(std::abs(a), b) != 1) continue;

                        BigInt g_val = BigInt(a) - polys.m * BigInt(b);
                        Relation rel;
                        rel.a = a;
                        rel.b = b;

                        if (g_val.is_negative()) {
                            rel.rational_primes.push_back(0); // Sign bit
                            g_val.set_negative(false);
                        }
                        
                        BigInt temp_g = g_val;
                        for (size_t i = 1; i < rational_fb.size(); ++i) {
                            uint64_t p = rational_fb[i].toUint64();
                            while (temp_g > 0 && (temp_g % p == 0)) {
                                rel.rational_primes.push_back(i);
                                temp_g /= BigInt(p);
                            }
                        }

                        if (temp_g == 1) {
                            // Efficient Norm N(a, b) = sum f_i a^i b^(d-i) using Horner-like O(d)
                            size_t d = polys.f.size() - 1;
                            BigInt norm_val = polys.f[d];
                            BigInt pow_b(1);
                            for (int i = (int)d - 1; i >= 0; --i) {
                                norm_val *= BigInt(a);
                                pow_b *= BigInt(b);
                                norm_val += polys.f[i] * pow_b;
                            }
                            norm_val.set_negative(false);

                            BigInt temp_norm = norm_val;
                            for (size_t i = 0; i < algebraic_fb.size(); ++i) {
                                uint64_t p = algebraic_fb[i].first.toUint64();
                                uint64_t r = algebraic_fb[i].second.toUint64();
                                
                                if (b % p != 0) {
                                    if ((BigInt(a) - BigInt(b) * BigInt(r)) % p == 0) {
                                        while (temp_norm > 0 && (temp_norm % p == 0)) {
                                            rel.algebraic_primes.push_back(i);
                                            temp_norm /= BigInt(p);
                                        }
                                    }
                                } else {
                                    if (temp_norm % p == 0) {
                                        while (temp_norm > 0 && (temp_norm % p == 0)) {
                                            rel.algebraic_primes.push_back(i);
                                            temp_norm /= BigInt(p);
                                        }
                                    }
                                }
                            }

                            if (temp_norm == 1) {
                                // Compute quadratic characters
                                for (const auto& qp : quad_fb) {
                                    BigInt q = qp.first;
                                    BigInt r = qp.second;
                                    BigInt val = (BigInt(a) - BigInt(b) * r) % q;
                                    if (val.is_negative()) val += q;
                                    
                                    if (val == 0) {
                                        rel.quad_chars.push_back(0); // Exceptional case
                                    } else {
                                        int j = MathUtils::jacobi(val, q);
                                        rel.quad_chars.push_back(j == 1 ? 0 : 1);
                                    }
                                }

                                std::lock_guard<std::mutex> lock(rel_mutex);
                                relations.push_back(rel);
                            }
                        }
                    }
                }
            }
        });
    }

    for (auto& th : threads) th.join();
}

} // namespace gnfs
