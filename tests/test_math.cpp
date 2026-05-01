#include "math_utils.h"
#include <iostream>
#include <cassert>

using namespace gnfs;

void test_math() {
    // GCD
    assert(MathUtils::gcd(12, 18) == 6);
    assert(MathUtils::gcd(101, 103) == 1);

    // modPow
    assert(MathUtils::modPow(2, 10, 1000) == 24);
    assert(MathUtils::modPow(3, 4, 10) == 1);

    // isPrime
    assert(MathUtils::isPrime(17));
    assert(MathUtils::isPrime(101));
    assert(!MathUtils::isPrime(100));
    assert(!MathUtils::isPrime(9));

    // modInverse
    assert(MathUtils::modInverse(3, 11) == 4);
    assert(MathUtils::modInverse(7, 26) == 15);

    // jacobi
    assert(MathUtils::jacobi(2, 7) == 1);
    assert(MathUtils::jacobi(2, 3) == -1);

    // modSqrt
    assert(MathUtils::modSqrt(2, 7) == 3 || MathUtils::modSqrt(2, 7) == 4);
    
    // polyRootsModP
    // x^2 - 5x + 6 = 0 (mod 7) => (x-2)(x-3) = 0 => x=2, 3
    std::vector<BigInt> poly = {6, -5, 1};
    auto roots = MathUtils::polyRootsModP(poly, 7);
    assert(roots.size() == 2);
    assert((roots[0] == 2 && roots[1] == 3) || (roots[0] == 3 && roots[1] == 2));
}

int main() {
    try {
        test_math();
        std::cout << "All MathUtils tests passed!" << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}
