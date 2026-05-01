#include "bigint.h"
#include <iostream>
#include <cassert>

using namespace gnfs;

void test_basic() {
    BigInt a(100);
    BigInt b(200);
    BigInt c = a + b;
    std::cout << "100 + 200 = " << c.toString(16) << " (hex)" << std::endl;
    if (!(c == BigInt(300))) {
        std::cout << "Failed: expected 12c, got " << c.toString(16) << std::endl;
    }
    assert(c == BigInt(300));

    BigInt d = a * b;
    std::cout << "100 * 200 = " << d.toString(16) << " (hex)" << std::endl;
    assert(d == BigInt(20000));

    BigInt e("ffffffffffffffff", 16);
    BigInt f(1);
    BigInt g = e + f;
    std::cout << "0xfff...f + 1 = " << g.toString(16) << " (hex)" << std::endl;
    assert(g.toString(16) == "10000000000000000");

    BigInt h("12345678901234567890");
    std::cout << "h = " << h.toString(10) << " (dec)" << std::endl;
    assert(h.toString(10) == "12345678901234567890");

    BigInt i = h / BigInt(12345);
    std::cout << "h / 12345 = " << i.toString(10) << std::endl;
}

int main() {
    try {
        test_basic();
        std::cout << "All basic tests passed!" << std::endl;
    } catch (const std::exception& e) {
        std::cerr << "Test failed: " << e.what() << std::endl;
        return 1;
    }
    return 0;
}
