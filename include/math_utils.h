#ifndef MATH_UTILS_H
#define MATH_UTILS_H

#include "bigint.h"
#include <vector>

namespace gnfs {

class MathUtils {
public:
    static BigInt gcd(BigInt a, BigInt b);
    static BigInt modInverse(const BigInt& a, const BigInt& n);
    static BigInt modPow(BigInt base, BigInt exp, const BigInt& mod);
    
    // Returns 1, -1, or 0
    static int jacobi(BigInt a, BigInt n);
    
    // Tonelli-Shanks for square root modulo p
    static BigInt modSqrt(const BigInt& a, const BigInt& p);

    static bool isPrime(const BigInt& n, int k = 40); // Miller-Rabin
    static std::vector<BigInt> generatePrimes(uint64_t limit);
    
    // Polynomial roots modulo p
    static std::vector<BigInt> polyRootsModP(const std::vector<BigInt>& poly, const BigInt& p);
};

} // namespace gnfs

#endif // MATH_UTILS_H
