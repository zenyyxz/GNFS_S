#include "filter.h"
#include "lanczos.h"
#include <iostream>

using namespace gnfs;

int main() {
    BigInt n2("2041"); 
    int degree = 2;
    auto polys = PolySelect::select(n2, degree);
    
    std::cout << "m = " << polys.m.toString(10) << std::endl;

    Siever siever(polys, n2, 25, 25);
    siever.sieve(-100, 100, 1, 20);
    
    auto relations = siever.get_relations();
    std::cout << "Found " << relations.size() << " relations." << std::endl;

    auto matrix = Filter::build_matrix(relations, siever.get_rational_fb_size(), siever.get_algebraic_fb_size());
    std::cout << "Built " << matrix.size() << " x " << (siever.get_rational_fb_size() + siever.get_algebraic_fb_size()) << " matrix." << std::endl;

    auto nullspace = BlockLanczos::solve(matrix, siever.get_rational_fb_size() + siever.get_algebraic_fb_size());

    return 0;
}
