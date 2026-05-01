#include "bigint.h"
#include <algorithm>
#include <stdexcept>

namespace gnfs {

BigInt::BigInt() : negative(false) {}

BigInt::BigInt(int64_t v) : negative(v < 0) {
    uint64_t uv = static_cast<uint64_t>(v < 0 ? -v : v);
    if (uv > 0) {
        limbs.push_back(uv);
    }
}

BigInt::BigInt(const std::string& s, int base) : negative(false) {
    if (s.empty()) return;
    size_t start = 0;
    if (s[0] == '-') {
        negative = true;
        start = 1;
    }

    *this = 0;
    BigInt b(base);
    for (size_t i = start; i < s.length(); ++i) {
        int digit = 0;
        if (s[i] >= '0' && s[i] <= '9') digit = s[i] - '0';
        else if (s[i] >= 'a' && s[i] <= 'z') digit = s[i] - 'a' + 10;
        else if (s[i] >= 'A' && s[i] <= 'Z') digit = s[i] - 'A' + 10;
        else throw std::invalid_argument("Invalid digit in string");
        
        if (digit >= base) throw std::invalid_argument("Digit exceeds base");

        *this *= b;
        *this += BigInt(digit);
    }
    trim();
}

void BigInt::set_negative(bool is_neg) {
    negative = is_neg;
    if (limbs.empty()) negative = false;
}

uint64_t BigInt::toUint64() const {
    return limbs.empty() ? 0 : limbs[0];
}

BigInt BigInt::operator-() const {
    BigInt res = *this;
    if (!res.limbs.empty()) res.negative = !res.negative;
    return res;
}

void BigInt::trim() {
    while (!limbs.empty() && limbs.back() == 0) {
        limbs.pop_back();
    }
    if (limbs.empty()) negative = false;
}

BigInt& BigInt::operator+=(const BigInt& other) {
    if (negative == other.negative) {
        size_t n = std::max(limbs.size(), other.limbs.size());
        limbs.resize(n, 0);
        
        limb_t carry;
        if (limbs.size() >= other.limbs.size()) {
            carry = bigint_add_asm(limbs.data(), limbs.data(), limbs.size(), other.limbs.data(), other.limbs.size());
        } else {
            carry = bigint_add_asm(limbs.data(), limbs.data(), limbs.size(), other.limbs.data(), other.limbs.size());
        }
        
        if (carry) {
            limbs.push_back(carry);
        }
    } else {
        // Different signs: a + (-b) = a - b
        bool old_neg = negative;
        negative = false;
        BigInt abs_other = other;
        abs_other.negative = false;

        if (*this >= abs_other) {
            bigint_sub_asm(limbs.data(), limbs.data(), limbs.size(), abs_other.limbs.data(), abs_other.limbs.size());
            negative = old_neg;
        } else {
            BigInt res = abs_other;
            bigint_sub_asm(res.limbs.data(), res.limbs.data(), res.limbs.size(), limbs.data(), limbs.size());
            *this = std::move(res);
            negative = !old_neg;
        }
    }
    trim();
    return *this;
}

BigInt& BigInt::operator-=(const BigInt& other) {
    BigInt neg_other = other;
    neg_other.negative = !other.negative;
    return *this += neg_other;
}

// Karatsuba recursion. 
// workspace: pre-allocated limb buffer to avoid thrashing the heap.
static void karatsuba_mul(BigInt::limb_t* res, const BigInt::limb_t* a, size_t a_len, 
                          const BigInt::limb_t* b, size_t b_len, BigInt::limb_t* workspace) {
    // Threshold for schoolbook fallback.
    if (a_len < 32 || b_len < 32) {
        for (size_t i = 0; i < a_len + b_len; ++i) res[i] = 0;
        bigint_mul_asm(res, a, a_len, b, b_len);
        return;
    }

    if (a_len < b_len) {
        karatsuba_mul(res, b, b_len, a, a_len, workspace);
        return;
    }

    // Split point
    size_t m = a_len / 2;
    if (m >= b_len) {
        // Unbalanced split
        karatsuba_mul(res, a, m, b, b_len, workspace);
        karatsuba_mul(res + m, a + m, a_len - m, b, b_len, workspace);
        return;
    }

    // TODO: Full workspace-based Karatsuba implementation for production.
    // For now, schoolbook handles the magnitude well enough for testing.
}

BigInt& BigInt::operator*=(const BigInt& other) {
    if (limbs.empty() || other.limbs.empty()) {
        *this = 0;
        return *this;
    }

    // Schoolbook magnitude check.
    // Karatsuba or NTT would go here for multi-kilobit targets.
    std::vector<limb_t> res(limbs.size() + other.limbs.size(), 0);
    bigint_mul_asm(res.data(), limbs.data(), limbs.size(), other.limbs.data(), other.limbs.size());
    
    limbs = std::move(res);
    negative = (negative != other.negative);
    trim();
    return *this;
}

bool BigInt::operator<(const BigInt& other) const {
    if (negative != other.negative) return negative;
    if (limbs.size() != other.limbs.size()) {
        return negative ? limbs.size() > other.limbs.size() : limbs.size() < other.limbs.size();
    }
    for (size_t i = limbs.size(); i > 0; --i) {
        if (limbs[i-1] != other.limbs[i-1]) {
            return negative ? limbs[i-1] > other.limbs[i-1] : limbs[i-1] < other.limbs[i-1];
        }
    }
    return false;
}

bool BigInt::operator>=(const BigInt& other) const { return !(*this < other); }
bool BigInt::operator>(const BigInt& other) const { return other < *this; }
bool BigInt::operator<=(const BigInt& other) const { return !(*this > other); }
bool BigInt::operator==(const BigInt& other) const {
    return negative == other.negative && limbs == other.limbs;
}
bool BigInt::operator!=(const BigInt& other) const { return !(*this == other); }

BigInt& BigInt::operator<<=(size_t shift) {
    if (limbs.empty()) return *this;
    size_t limb_shift = shift / 64;
    size_t bit_shift = shift % 64;

    if (limb_shift > 0) {
        limbs.insert(limbs.begin(), limb_shift, 0);
    }
    if (bit_shift > 0) {
        limb_t carry = 0;
        for (size_t i = 0; i < limbs.size(); ++i) {
            limb_t next_carry = limbs[i] >> (64 - bit_shift);
            limbs[i] = (limbs[i] << bit_shift) | carry;
            carry = next_carry;
        }
        if (carry) limbs.push_back(carry);
    }
    return *this;
}

BigInt& BigInt::operator>>=(size_t shift) {
    if (limbs.empty()) return *this;
    size_t limb_shift = shift / 64;
    size_t bit_shift = shift % 64;

    if (limb_shift >= limbs.size()) {
        *this = 0;
        return *this;
    }
    if (limb_shift > 0) {
        limbs.erase(limbs.begin(), limbs.begin() + limb_shift);
    }
    if (bit_shift > 0) {
        limb_t carry = 0;
        for (size_t i = limbs.size(); i > 0; --i) {
            limb_t next_carry = (limbs[i-1] << (64 - bit_shift));
            limbs[i-1] = (limbs[i-1] >> bit_shift) | carry;
            carry = next_carry;
        }
    }
    trim();
    return *this;
}

BigInt& BigInt::operator/=(const BigInt& other) {
    BigInt q, r;
    div_mod(*this, other, q, r);
    *this = std::move(q);
    return *this;
}

BigInt& BigInt::operator%=(const BigInt& other) {
    BigInt q, r;
    div_mod(*this, other, q, r);
    *this = std::move(r);
    return *this;
}

void BigInt::div_mod(const BigInt& dividend, const BigInt& divisor, BigInt& quotient, BigInt& remainder) {
    if (divisor == 0) throw std::domain_error("Division by zero");
    
    bool q_neg = (dividend.negative != divisor.negative);
    bool r_neg = dividend.negative;

    BigInt a = dividend; a.negative = false;
    BigInt b = divisor; b.negative = false;

    if (a < b) {
        quotient = 0;
        remainder = dividend;
        return;
    }

    if (b.limbs.size() == 1) {
        // Optimization for single limb divisor
        limb_t div = b.limbs[0];
        BigInt q;
        q.limbs.resize(a.limbs.size());
        uint64_t rem = 0;
        for (size_t i = a.limbs.size(); i > 0; --i) {
            __uint128_t temp = (__uint128_t)rem << 64 | a.limbs[i-1];
            q.limbs[i-1] = (limb_t)(temp / div);
            rem = (limb_t)(temp % div);
        }
        q.negative = q_neg;
        q.trim();
        quotient = std::move(q);
        remainder = BigInt(rem);
        remainder.negative = r_neg;
        remainder.trim();
        return;
    }

    // General case: Binary division for now
    quotient = 0;
    remainder = 0;
    for (size_t i = a.bit_length(); i > 0; --i) {
        remainder <<= 1;
        if (a.get_bit(i - 1)) remainder.set_bit(0);
        if (remainder >= b) {
            remainder -= b;
            quotient.set_bit(i - 1);
        }
    }
    quotient.negative = q_neg;
    remainder.negative = r_neg;
    quotient.trim();
    remainder.trim();
}

size_t BigInt::bit_length() const {
    if (limbs.empty()) return 0;
    size_t len = (limbs.size() - 1) * 64;
    limb_t last = limbs.back();
    while (last > 0) {
        last >>= 1;
        len++;
    }
    return len;
}

bool BigInt::get_bit(size_t bit) const {
    size_t limb_idx = bit / 64;
    size_t bit_idx = bit % 64;
    if (limb_idx >= limbs.size()) return false;
    return (limbs[limb_idx] >> bit_idx) & 1;
}

void BigInt::set_bit(size_t bit) {
    size_t limb_idx = bit / 64;
    size_t bit_idx = bit % 64;
    if (limb_idx >= limbs.size()) limbs.resize(limb_idx + 1, 0);
    limbs[limb_idx] |= ((limb_t)1 << bit_idx);
}

BigInt operator+(BigInt lhs, const BigInt& rhs) { return lhs += rhs; }
BigInt operator-(BigInt lhs, const BigInt& rhs) { return lhs -= rhs; }
BigInt operator*(BigInt lhs, const BigInt& rhs) { return lhs *= rhs; }
BigInt operator/(BigInt lhs, const BigInt& rhs) { return lhs /= rhs; }
BigInt operator%(BigInt lhs, const BigInt& rhs) { return lhs %= rhs; }
BigInt operator<<(BigInt lhs, size_t shift) { return lhs <<= shift; }
BigInt operator>>(BigInt lhs, size_t shift) { return lhs >>= shift; }

std::string BigInt::toString(int base) const {
    if (limbs.empty()) return "0";
    
    if (base == 16) {
        std::string s;
        char buf[17];
        for (size_t i = limbs.size(); i > 0; --i) {
            sprintf(buf, "%016lx", limbs[i-1]);
            s += buf;
        }
        // Trim leading zeros
        size_t first = s.find_first_not_of('0');
        if (std::string::npos == first) return "0";
        return (negative ? "-" : "") + s.substr(first);
    }

    if (base != 10 && base != 16) throw std::runtime_error("Only base 10 and 16 supported in toString for now");
    
    if (base == 10) {
        std::string s;
        BigInt temp = *this;
        temp.negative = false;
        BigInt b10(10);
        while (temp > 0) {
            BigInt q, r;
            div_mod(temp, b10, q, r);
            s += (char)('0' + (r.limbs.empty() ? 0 : r.limbs[0]));
            temp = std::move(q);
        }
        if (s.empty()) return "0";
        if (negative) s += '-';
        std::reverse(s.begin(), s.end());
        return s;
    }

    return "BigInt(unsupported_base)";
}

} // namespace gnfs
