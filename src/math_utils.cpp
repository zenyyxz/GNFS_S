#include "math_utils.h"
#include <random>

namespace gnfs {

BigInt MathUtils::gcd(BigInt a, BigInt b) {
    a.set_negative(false);
    b.set_negative(false);
    while (b != 0) {
        a %= b;
        std::swap(a, b);
    }
    return a;
}

BigInt MathUtils::modInverse(const BigInt& a, const BigInt& n) {
    BigInt t = 0, newt = 1;
    BigInt r = n, newr = a % n;
    while (newr != 0) {
        BigInt quotient = r / newr;
        t -= quotient * newt; std::swap(t, newt);
        r -= quotient * newr; std::swap(r, newr);
    }
    if (r > 1) throw std::runtime_error("a is not invertible modulo n");
    if (t < 0) t += n;
    return t;
}

int MathUtils::jacobi(BigInt a, BigInt n) {
    if (n <= 0 || n % BigInt(2) == 0) return 0;
    a %= n;
    int result = 1;
    while (a != 0) {
        while (a % BigInt(2) == 0) {
            a >>= 1;
            BigInt n8 = n % BigInt(8);
            if (n8 == 3 || n8 == 5) result = -result;
        }
        std::swap(a, n);
        if (a % BigInt(4) == 3 && n % BigInt(4) == 3) result = -result;
        a %= n;
    }
    if (n == 1) return result;
    return 0;
}

BigInt MathUtils::modPow(BigInt base, BigInt exp, const BigInt& mod) {
    BigInt res(1);
    base %= mod;
    while (exp > 0) {
        if (exp.get_bit(0)) res = (res * base) % mod;
        base = (base * base) % mod;
        exp >>= 1;
    }
    return res;
}

BigInt MathUtils::modSqrt(const BigInt& a, const BigInt& p) {
    if (a % p == 0) return 0;
    
    // If p is not prime, Tonelli-Shanks is not directly applicable.
    // However, in our GNFS context, we can try it anyway or use it as a 
    // trigger to find the factors.
    if (jacobi(a, p) != 1) {
        throw std::runtime_error("Square root does not exist or p is composite");
    }
    
    // Fast path for p = 3 mod 4
    if (p % BigInt(4) == 3) return modPow(a, (p + 1) / 4, p);
    
    BigInt s = 0, d = p - 1;
    while (d % BigInt(2) == 0) {
        d >>= 1;
        s += 1;
    }
    
    BigInt z = 2;
    while (jacobi(z, p) != -1) z += 1;
    
    BigInt c = modPow(z, d, p);
    BigInt r = modPow(a, (d + 1) / 2, p);
    BigInt t = modPow(a, d, p);
    BigInt m = s;
    
    while (t != 1) {
        BigInt i = 1, temp = (t * t) % p;
        while (temp != 1 && i < m) {
            temp = (temp * temp) % p;
            i += 1;
        }
        BigInt b = modPow(c, BigInt(1) << (m - i - 1).toUint64(), p);
        m = i;
        c = (b * b) % p;
        t = (t * c) % p;
        r = (r * b) % p;
    }
    return r;
}

bool MathUtils::isPrime(const BigInt& n, int k) {
    if (n <= 1) return false;
    if (n <= 3) return true;
    if (n % BigInt(2) == 0) return false;

    // n-1 = 2^r * d
    BigInt d = n - 1;
    size_t r = 0;
    while (d % BigInt(2) == 0) {
        d >>= 1;
        r++;
    }

    // Miller-Rabin with fixed bases for deterministic testing up to large bounds.
    for (int i = 0; i < k; ++i) {
        static const uint64_t bases[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
        BigInt a;
        if (i < 12) {
            a = BigInt(bases[i]);
        } else {
            // Pseudorandom shift for higher k
            a = BigInt(bases[i % 12] + i); 
        }
        
        a %= (n - 3);
        a += 2;

        BigInt x = modPow(a, d, n);
        if (x == 1 || x == n - 1) continue;

        bool composite = true;
        for (size_t j = 0; j < r - 1; ++j) {
            x = (x * x) % n;
            if (x == n - 1) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    return true;
}

std::vector<BigInt> MathUtils::generatePrimes(uint64_t limit) {
    std::vector<bool> is_p(limit + 1, true);
    is_p[0] = is_p[1] = false;
    for (uint64_t p = 2; p * p <= limit; p++) {
        if (is_p[p]) {
            for (uint64_t i = p * p; i <= limit; i += p)
                is_p[i] = false;
        }
    }
    std::vector<BigInt> primes;
    for (uint64_t p = 2; p <= limit; p++) {
        if (is_p[p]) primes.push_back(BigInt(p));
    }
    return primes;
}

std::vector<BigInt> MathUtils::polyRootsModP(const std::vector<BigInt>& poly, const BigInt& p) {
    std::vector<BigInt> roots;
    if (p < 1000) { // Brute force for very small p
        for (BigInt x = 0; x < p; x += 1) {
            BigInt res = 0;
            BigInt x_pow = 1;
            for (const auto& coeff : poly) {
                res = (res + coeff * x_pow) % p;
                x_pow = (x_pow * x) % p;
            }
            if (res == 0) roots.push_back(x);
        }
        return roots;
    }

    if (poly.size() == 2) { // ax + b = 0 => x = -b/a
        BigInt a = poly[1] % p;
        BigInt b = poly[0] % p;
        if (a == 0) return roots;
        BigInt inv_a = modInverse(a, p);
        BigInt root = (p - (b % p)) % p;
        root = (root * inv_a) % p;
        roots.push_back(root);
    } else if (poly.size() == 3) { // ax^2 + bx + c = 0
        BigInt a = poly[2] % p;
        BigInt b = poly[1] % p;
        BigInt c = poly[0] % p;
        if (a == 0) return polyRootsModP({poly[0], poly[1]}, p);
        
        BigInt disc = (b * b) % p;
        BigInt four_ac = (BigInt(4) * a * c) % p;
        disc = (disc + p - four_ac) % p;
        
        if (jacobi(disc, p) == 1) {
            BigInt r = modSqrt(disc, p);
            BigInt inv_2a = modInverse((a * 2) % p, p);
            roots.push_back((p - (b % p) + r) * inv_2a % p);
            roots.push_back((p - (b % p) + p - r) * inv_2a % p);
        } else if (disc == 0) {
            BigInt inv_2a = modInverse((a * 2) % p, p);
            roots.push_back((p - (b % p)) * inv_2a % p);
        }
    }
    return roots;
}

} // namespace gnfs
