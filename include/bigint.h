/*
 * BigInt.h - Custom Arbitrary Precision Integer Library
 * Part of the 'Mad Scientist' GNFS Project
 * 
 * This class handles the heavy lifting of large integer arithmetic required for 
 * the Number Field Sieve. Core performance-critical loops are offloaded to 
 * hand-written NASM assembly.
 */

#ifndef BIGINT_H
#define BIGINT_H

#include <vector>
#include <string>
#include <cstdint>
#include <iostream>

namespace gnfs {

class BigInt {
public:
    // A 'limb' is our basic unit of storage, a 64-bit unsigned word.
    typedef uint64_t limb_t;

    // Constructors
    BigInt();                                      // Initializes to zero
    BigInt(int64_t value);                         // From standard 64-bit int
    BigInt(const std::string& str, int base = 10); // From string (supports hex/dec)
    
    // Standard copy and move semantics
    BigInt(const BigInt& other) = default;
    BigInt(BigInt&& other) noexcept = default;
    BigInt& operator=(const BigInt& other) = default;
    BigInt& operator=(BigInt&& other) noexcept = default;

    // Compound Arithmetic Operators
    // Implementation note: These often delegate to NASM for speed.
    BigInt& operator+=(const BigInt& other);
    BigInt& operator-=(const BigInt& other);
    BigInt& operator*=(const BigInt& other);
    BigInt& operator/=(const BigInt& other);
    BigInt& operator%=(const BigInt& other);
    uint64_t operator%(uint64_t divisor) const; // Fast remainder for single limb
    BigInt& operator<<=(size_t shift_bits);
    BigInt& operator>>=(size_t shift_bits);

    // Comparison Operators
    bool operator<(const BigInt& other) const;
    bool operator>(const BigInt& other) const;
    bool operator<=(const BigInt& other) const;
    bool operator>=(const BigInt& other) const;
    bool operator==(const BigInt& other) const;
    bool operator!=(const BigInt& other) const;

    // Unary Operators
    BigInt operator-() const;

    // Utilities & Conversions
    std::string toString(int base = 10) const;
    uint64_t toUint64() const; // Returns the lowest limb (useful for small mods)
    
    // Bitwise manipulation for sieving and binary algorithms
    void set_bit(size_t bit_index);
    bool get_bit(size_t bit_index) const;
    size_t bit_length() const;

    // Sign management
    bool is_negative() const { return negative; }
    void set_negative(bool is_neg);

    // Core Division Logic: Computes both quotient and remainder simultaneously
    static void div_mod(const BigInt& dividend, const BigInt& divisor, 
                        BigInt& quotient, BigInt& remainder);

private:
    std::vector<limb_t> limbs; // Magnitude of the number (little-endian)
    bool negative;             // Sign bit

    // Removes leading zero limbs to keep representations canonical
    void trim();
};

// Binary Arithmetic Operators
BigInt operator+(BigInt lhs, const BigInt& rhs);
BigInt operator-(BigInt lhs, const BigInt& rhs);
BigInt operator*(BigInt lhs, const BigInt& rhs);
BigInt operator/(BigInt lhs, const BigInt& rhs);
BigInt operator%(BigInt lhs, const BigInt& rhs);
BigInt operator<<(BigInt lhs, size_t shift_bits);
BigInt operator>>(BigInt lhs, size_t shift_bits);

// --- Low-Level Assembly Hooks ---
// These are implemented in asm/bigint_asm.asm
extern "C" {
    // Adds a and b, storing in res. Returns carry bit.
    BigInt::limb_t bigint_add_asm(BigInt::limb_t* res, const BigInt::limb_t* a, size_t a_len, 
                                  const BigInt::limb_t* b, size_t b_len);
    
    // Subtracts b from a, storing in res. Returns borrow bit.
    BigInt::limb_t bigint_sub_asm(BigInt::limb_t* res, const BigInt::limb_t* a, size_t a_len, 
                                  const BigInt::limb_t* b, size_t b_len);
    
    // Multiplies a and b, storing in res. res must be pre-allocated to a_len + b_len.
    void bigint_mul_asm(BigInt::limb_t* res, const BigInt::limb_t* a, size_t a_len, 
                        const BigInt::limb_t* b, size_t b_len);
}

} // namespace gnfs

#endif // BIGINT_H
