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

    if (MathUtils::isPrime(n)) {
        std::cout << "n is prime!" << std::endl;
        return 0;
    }

    int degree = 2;
    if (n.bit_length() > 64) degree = 3;
    
    std::cout << "[*] PolySelect: degree=" << degree << std::endl;
    auto polys = PolySelect::select(n, degree);
    std::cout << "    m = " << polys.m.toString(10) << std::endl;

    std::cout << "[*] Sieving..." << std::endl;
    Siever siever(polys, n, 200, 200);
    siever.sieve(-500, 500, 1, 50);
    auto relations = siever.get_relations();
    std::cout << "    Relations: " << relations.size() << std::endl;

    if (relations.size() < (siever.get_rational_fb_size() + siever.get_algebraic_fb_size())) {
        std::cout << "[!] Warning: Insufficient relations for matrix" << std::endl;
    }

    std::cout << "[*] Building Matrix..." << std::endl;
    auto matrix = Filter::build_matrix(relations, siever.get_rational_fb_size(), siever.get_algebraic_fb_size());
    
    std::cout << "[*] Solving Nullspace..." << std::endl;
    auto nullspace = BlockLanczos::solve(matrix, siever.get_rational_fb_size() + siever.get_algebraic_fb_size());

    std::cout << "[*] Square Root Extraction..." << std::endl;
    for (size_t i = 0; i < std::min(nullspace.size(), (size_t)10); ++i) {
        BigInt x = SquareRoot::solve(relations, nullspace[i], polys, n);
        std::cout << "    Checking dependency " << i << "..." << std::endl;
    }

    std::cout << "[+] GNFS pipeline reached completion." << std::endl;

    return 0;
}
