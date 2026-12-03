#ifndef VARIANCE_READING_H
#define VARIANCE_READING_H

#include <string>
#include <vector>


struct Determinant {
    double coefficient;
    std::string occupation;
};

struct WFN {
    int norb = 0;
    std::vector<Determinant> dets; // determinants list
};

struct FCIDUMP {
    int norb = 0;
    int nelec = 0;
    int ms2 = 0;

    double enuc = 0.0;

    // 1-electron integrals h(p,q)
    std::vector<double> h1; // size norb*norb

    // 2-electron integrals (pq|rs)
    std::vector<double> h2; // size norb^4
};

// Indices are computed in size_t: norb^4 overflows int for norb > 215
inline size_t idx2(int p, int q, int norb) {
    return size_t(p)*norb + q;
}

inline size_t idx4(int p, int q, int r, int s, int norb) {
    const size_t n = norb;
    return ((size_t(p)*n + q)*n + r)*n + s;
}

// IO functions
FCIDUMP read_fcidump(const std::string& filename);
WFN read_determinants(const std::string& filename);
void print_fcidump(const FCIDUMP& fcidump);

// Conversions
std::vector<int> occupation_to_spinorbitals(const std::string& occ);
std::string spinorbitals_to_occupation(const std::vector<int>& bits);
#endif //VARIANCE_READING_H