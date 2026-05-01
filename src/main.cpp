#include "poly_select.h"
#include "siever.h"
#include "filter.h"
#include "lanczos.h"
#include "square_root.h"
#include "math_utils.h"
#include <iostream>

using namespace gnfs;

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cout << "Usage: " << argv[0] << " <number_to_factor>" << std::endl;
        return 1;
    }

    BigInt n(argv[1]);
    std::cout << "Factoring n = " << n.toString(10) << std::endl;

    // Trial division for small factors
    auto small_primes = MathUtils::generatePrimes(1000);
    std::vector<BigInt> factors;
    BigInt temp_n = n;
    for (const auto& p : small_primes) {
        while (temp_n > 1 && temp_n % p == 0) {
            std::cout << "[+] Found small factor: " << p.toString(10) << std::endl;
            factors.push_back(p);
            temp_n /= p;
        }
    }

    if (temp_n == 1) {
        std::cout << "\n[+] Full factorization found via trial division:" << std::endl;
        std::cout << "    n = ";
        for (size_t i = 0; i < factors.size(); ++i) {
            std::cout << factors[i].toString(10) << (i == factors.size() - 1 ? "" : " * ");
        }
        std::cout << std::endl;
        return 0;
    }

    if (factors.size() > 0) {
        n = temp_n;
        std::cout << "[*] Remaining n to factor: " << n.toString(10) << std::endl;
    }

    if (MathUtils::isPrime(n)) {
        std::cout << "n is prime!" << std::endl;
        if (factors.size() > 0) {
             std::cout << "\n[+] Full factorization:" << std::endl;
             std::cout << "    " << argv[1] << " = ";
             for (const auto& f : factors) std::cout << f.toString(10) << " * ";
             std::cout << n.toString(10) << std::endl;
        }
        return 0;
    }

    int degree = 2;
    if (n.bit_length() > 64) degree = 3;
    
    std::cout << "[*] PolySelect: degree=" << degree << std::endl;
    auto polys = PolySelect::select(n, degree);
    std::cout << "    m = " << polys.m.toString(10) << std::endl;

    size_t bits = n.bit_length();
    uint64_t B1 = 200, B2 = 200;
    int64_t a_range = 500;
    uint64_t b_range = 50;

    if (bits > 60) {
        B1 = 4000; B2 = 4000;
        a_range = 100000;
        b_range = 250;
    } else if (bits > 40) {
        B1 = 2000; B2 = 2000;
        a_range = 40000;
        b_range = 150;
    }

    std::cout << "[*] Sieving (B1=" << B1 << ", B2=" << B2 << ")..." << std::endl;
    Siever siever(polys, n, B1, B2);
    siever.sieve(-a_range, a_range, 1, b_range);
    auto relations = siever.get_relations();
    std::cout << "    Relations: " << relations.size() << std::endl;

    if (relations.size() < (siever.get_rational_fb_size() + siever.get_algebraic_fb_size())) {
        std::cout << "[!] Warning: Insufficient relations for matrix" << std::endl;
    }

    std::cout << "[*] Building Matrix..." << std::endl;
    auto matrix = Filter::build_matrix(relations, siever.get_rational_fb_size(), siever.get_algebraic_fb_size());
    
    std::cout << "[*] Solving Nullspace..." << std::endl;
    size_t total_cols = siever.get_rational_fb_size() + siever.get_algebraic_fb_size() + siever.get_quad_fb_size();
    auto nullspace = BlockLanczos::solve(matrix, total_cols);

    std::cout << "[*] Square Root Extraction..." << std::endl;
    bool found = false;
    for (size_t i = 0; i < std::min(nullspace.size(), (size_t)20); ++i) {
        BigInt factor = SquareRoot::solve(relations, nullspace[i], polys, n, siever.get_rational_fb());
        if (factor > 1 && factor < n) {
            std::cout << "\n[+] SUCCESS! Found non-trivial factor." << std::endl;
            std::cout << "    n = " << factor.toString(10) << " * " << (n / factor).toString(10) << std::endl;
            found = true;
            break;
        }
    }

    if (!found) {
        std::cout << "[!] Failed to find a non-trivial factor in the first 20 dependencies." << std::endl;
    }

    std::cout << "\n=================================================" << std::endl;
    std::cout << "          GNFS Factorization Summary             " << std::endl;
    std::cout << "=================================================" << std::endl;
    std::cout << "Input: " << argv[1] << std::endl;
    if (factors.size() > 0 || found) {
        std::cout << "Factors: ";
        for (size_t i = 0; i < factors.size(); ++i) std::cout << factors[i].toString() << " * ";
        if (found) {
             // We need to store the factor found in the loop
        }
        std::cout << "..." << std::endl;
    } else {
        std::cout << "Status: Could not find non-trivial factors." << std::endl;
    }
    std::cout << "=================================================" << std::endl;

    std::cout << "[+] GNFS pipeline reached completion." << std::endl;

    return 0;
}
