//
// Created by Abel Carreras on 19/1/26.
//
# include <fstream>
# include <vector>
# include "definitions.h"

// Convert occupation string ("2", "a", "b", "0") to spinorbitals vector
// 1 = occ, 0 = empty
std::vector<int> occupation_to_spinorbitals(const std::string& occ) {
    std::vector<int> bits;
    for (char c : occ) {
        switch(c) {
            case '2':
                bits.push_back(1); // alpha
                bits.push_back(1); // beta
                break;
            case 'a':
                bits.push_back(1); // alpha
                bits.push_back(0); // beta
                break;
            case 'b':
                bits.push_back(0); // alpha
                bits.push_back(1); // beta
                break;
            case '0':
                bits.push_back(0); // alpha
                bits.push_back(0); // beta
                break;
            default:
                throw std::runtime_error("Unknown occupation char: " + std::string(1, c));
        }
    }
    return bits;
}

std::string spinorbitals_to_occupation(const std::vector<int>& bits) {
    if (bits.size() % 2 != 0) {
        throw std::runtime_error("Spin-orbital vector size must be even");
    }

    std::string occ;
    occ.reserve(bits.size() / 2);

    for (std::size_t i = 0; i < bits.size(); i += 2) {
        int alpha = bits[i];
        int beta  = bits[i + 1];

        if (alpha == 1 && beta == 1) {
            occ.push_back('2');
        } else if (alpha == 1 && beta == 0) {
            occ.push_back('a');
        } else if (alpha == 0 && beta == 1) {
            occ.push_back('b');
        } else if (alpha == 0 && beta == 0) {
            occ.push_back('0');
        } else {
            throw std::runtime_error("Invalid spin-orbital occupation (must be 0 or 1)");
        }
    }

    return occ;
}
