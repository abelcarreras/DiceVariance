#ifndef DICEVAR_DETERMINANT_H
#define DICEVAR_DETERMINANT_H

#include "definitions.h"
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

// Determinant as a bit string over spin-orbitals: bit p is spin-orbital p,
// where spin-orbitals 2k (alpha) and 2k+1 (beta) belong to spatial orbital k.
// This is the ordering of occupation_to_spinorbitals, so fermionic signs are
// the same. W 64-bit words hold up to 32*W spatial orbitals.
template <int W>
struct Det {
    std::array<std::uint64_t, W> w{};

    bool operator==(const Det&) const = default;

    void set(int p)   { w[p >> 6] |=  (std::uint64_t{1} << (p & 63)); }
    void clear(int p) { w[p >> 6] &= ~(std::uint64_t{1} << (p & 63)); }

    bool empty() const {
        for (std::uint64_t x : w) if (x) return false;
        return true;
    }
};

// Number of 64-bit words needed for norb spatial orbitals
inline int det_words(int norb) { return (2 * norb + 63) / 64; }

// Parity (0 even, 1 odd) of the number of occupied spin-orbitals below p
template <int W>
inline int parity_below(const Det<W>& d, int p) {
    const int k = p >> 6;
    std::uint64_t x = d.w[k] & ((std::uint64_t{1} << (p & 63)) - 1);
    for (int q = 0; q < k; ++q) x ^= d.w[q];  // popcount(a ^ b) has the parity of popcount(a) + popcount(b)
    return std::popcount(x) & 1;
}

// Spin-orbitals set in mask and empty in d
template <int W>
inline Det<W> unoccupied(const Det<W>& mask, const Det<W>& d) {
    Det<W> r;
    for (int k = 0; k < W; ++k) r.w[k] = mask.w[k] & ~d.w[k];
    return r;
}

// Spin-orbitals set in mask and occupied in d
template <int W>
inline Det<W> occupied(const Det<W>& mask, const Det<W>& d) {
    Det<W> r;
    for (int k = 0; k < W; ++k) r.w[k] = mask.w[k] & d.w[k];
    return r;
}

// Number of set bits
template <int W>
inline int count(const Det<W>& d) {
    int n = 0;
    for (std::uint64_t x : d.w) n += std::popcount(x);
    return n;
}

inline std::uint64_t mix64(std::uint64_t x) {  // splitmix64 finalizer
    x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27; x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

// 64-bit hash of a determinant; all bits are well mixed
template <int W>
inline std::uint64_t det_hash(const Det<W>& d) {
    std::uint64_t h = 0;
    for (int k = 0; k < W; ++k) h = mix64(h + d.w[k] + 0x9e3779b97f4a7c15ULL);
    return h;
}

// Bits of d strictly above position p
template <int W>
inline Det<W> bits_above(const Det<W>& d, int p) {
    Det<W> r = d;
    const int k = p >> 6;
    for (int q = 0; q < k; ++q) r.w[q] = 0;
    r.w[k] &= ~((std::uint64_t{2} << (p & 63)) - 1);  // 2 << 63 wraps to 0: clears the whole word
    return r;
}

// Call f(p) for every set bit p of m, in increasing order
template <int W, class F>
inline void for_each_set_bit(const Det<W>& m, F&& f) {
    for (int k = 0; k < W; ++k) {
        std::uint64_t x = m.w[k];
        while (x) {
            f(64 * k + std::countr_zero(x));
            x &= x - 1;
        }
    }
}

// All spin-orbitals of the given spin (0 alpha, 1 beta) among 2*norb
template <int W>
Det<W> spin_mask(int norb, int spin) {
    Det<W> m;
    for (int p = spin; p < 2 * norb; p += 2) m.set(p);
    return m;
}

// Occupation string ("2", "a", "b", "0" per orbital) to bit string
template <int W>
Det<W> det_from_occupation(const std::string& occ) {
    const std::vector<int> bits = occupation_to_spinorbitals(occ);
    if (bits.size() > 64 * static_cast<std::size_t>(W)) {
        throw std::runtime_error("Occupation string longer than the determinant bit string");
    }
    Det<W> d;
    for (std::size_t p = 0; p < bits.size(); ++p) {
        if (bits[p]) d.set(static_cast<int>(p));
    }
    if (d.empty()) throw std::runtime_error("Determinant without electrons: " + occ);
    return d;
}

// Bit string to occupation string of norb orbitals
template <int W>
std::string det_to_occupation(const Det<W>& d, int norb) {
    std::string occ(norb, '0');
    for (int k = 0; k < norb; ++k) {
        const bool alpha = (d.w[(2 * k) >> 6] >> ((2 * k) & 63)) & 1;
        const bool beta  = (d.w[(2 * k + 1) >> 6] >> ((2 * k + 1) & 63)) & 1;
        occ[k] = alpha ? (beta ? '2' : 'a') : (beta ? 'b' : '0');
    }
    return occ;
}

// Hash map Det -> double with open addressing and linear probing.
// Empty slots hold the all-zero determinant, so it cannot be a key; that is
// never needed because excitations conserve the (nonzero) electron count.
template <int W>
class DetMap {
public:
    explicit DetMap(std::size_t expected_size = 0) {
        std::size_t capacity = 16;
        while (capacity * max_load_num < expected_size * max_load_den) capacity *= 2;
        slots_.resize(capacity);
        mask_ = capacity - 1;
    }

    // Value stored for key, inserting 0.0 first if absent.
    // The reference is valid until the next insertion.
    double& operator[](const Det<W>& key) {
        if ((size_ + 1) * max_load_den > slots_.size() * max_load_num) rehash(2 * slots_.size());
        Slot& s = probe(key);
        if (s.key.empty()) {
            s.key = key;
            ++size_;
        }
        return s.value;
    }

    bool contains(const Det<W>& key) const {
        return !slots_[find_index(key)].key.empty();
    }

    std::size_t size() const { return size_; }

    // Call f(key, value) for every entry, in table order
    template <class F>
    void for_each(F&& f) const {
        for (const Slot& s : slots_) {
            if (!s.key.empty()) f(s.key, s.value);
        }
    }

private:
    struct Slot {
        Det<W> key;
        double value = 0.0;
    };

    // maximum load factor max_load_num / max_load_den
    static constexpr std::size_t max_load_num = 7;
    static constexpr std::size_t max_load_den = 10;

    std::vector<Slot> slots_;
    std::size_t mask_ = 0;
    std::size_t size_ = 0;

    // Index of the slot holding key, or of the empty slot where it would go
    // (uses the low bits of the hash; shards use the high bits)
    std::size_t find_index(const Det<W>& key) const {
        std::size_t i = det_hash(key) & mask_;
        while (!(slots_[i].key == key) && !slots_[i].key.empty()) i = (i + 1) & mask_;
        return i;
    }

    Slot& probe(const Det<W>& key) { return slots_[find_index(key)]; }

    void rehash(std::size_t capacity) {
        std::vector<Slot> old(capacity);
        old.swap(slots_);
        mask_ = capacity - 1;
        for (const Slot& s : old) {
            if (!s.key.empty()) probe(s.key) = s;
        }
    }
};

#endif //DICEVAR_DETERMINANT_H
