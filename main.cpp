#include "definitions.h"
#include <iostream>
#include <string>
#include <vector>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>

//
int excitation_sign(const std::vector<int>& bits, int i, int a) {
    // Signe fermiónic: compta electrons ocupats entre posicions i i a
    if (i == a) return 1;
    int sign = 1;
    int start = std::min(i, a);
    int end   = std::max(i, a);
    for (int p = start + 1; p < end; ++p) {
        if (bits[p] == 1) sign = -sign;
    }
    return sign;
}


int fermionic_sign_single(const std::vector<int>& occ, int p) {
    int count = 0;
    for (int k = 0; k < p; ++k)
        count += occ[k];
    return (count % 2 == 0) ? +1 : -1;
}

int excitation_sign_double(
    const std::vector<int>& ref,
    int i, int j,
    int a, int b
) {
    int sign = +1;
    std::vector<int> occ = ref;

    // annihilate i
    sign *= fermionic_sign_single(occ, i);
    occ[i] = 0;

    // annihilate j
    sign *= fermionic_sign_single(occ, j);
    occ[j] = 0;

    // create a
    sign *= fermionic_sign_single(occ, a);
    occ[a] = 1;

    // create b
    sign *= fermionic_sign_single(occ, b);
    occ[b] = 1;

    return sign;
}


double projected_variance(const FCIDUMP& fcidump, const WFN& wfn) {
    int norb = fcidump.norb;
    int nspin = 2 * norb;

    std::unordered_map<std::string, double> acc;
    std::unordered_map<std::string, double> ref_dic;

    for (const auto& det : wfn.dets) {

        auto spin = [](int p) { return p % 2; };  // return spin from spinorbital number

        // Mapping a spinorbitals
        std::vector<int> ref_bits = occupation_to_spinorbitals(det.occupation);
        // std::cout << "REF " << ref_bits[0] << ref_bits[1] << ref_bits[2] << ref_bits[3] << std::endl;

        double cI = det.coefficient;

        // --- Singles ---
        for (int i = 0; i < nspin; ++i) {
            for (int a = 0; a < nspin; ++a) {

                // Slater-Condon rules
                if (spin(i) != spin(a)) continue;

                // apply hamiltonian into state
                std::vector<int> bitsA = ref_bits;
                if (bitsA[i] == 0) continue;
                bitsA[i] = 0;
                if (bitsA[a] == 1) continue;
                bitsA[a] = 1;

                double hAI = fcidump.h1[idx2(a/2, i/2, norb)]; // 1e
                if (hAI == 0) continue;


                int sign = excitation_sign(ref_bits, i, a);
                std::string key = spinorbitals_to_occupation(bitsA);

                acc[key] += cI * sign * hAI;

                #ifndef NDEBUG
                std::cout << std::endl;
                std::cout << "transition: " << i << " / " << a << " [ " << i/2 << " / " << a/2 << " ] " << std::endl;
                std::cout << "vector " << bitsA[0] << bitsA[1] << bitsA[2] << bitsA[3] << std::endl;
                std::cout << ">>> " << key << " " << sign << " " << hAI << " " << acc[key] << std::endl;
                #endif

            }
        }

        // --- Doubles ---
        for (int i = 0; i < nspin; ++i)
        for (int j = 0; j < nspin; ++j)
        for (int a = 0; a < nspin; ++a)
        for (int b = 0; b < nspin; ++b) {
            // continue;


            // Slater-Condon rules
            bool direct = (spin(i) == spin(a)) && (spin(j) == spin(b));
            bool exchange = (spin(i) == spin(b)) && (spin(j) == spin(a));
            if (!exchange) continue;

            // check operator algebra
            //if (i == j || a == b) continue;

            // apply hamiltonian into state
            std::vector<int> bitsA = ref_bits;
            if (bitsA[i] == 0) continue;
            bitsA[i] = 0;
            if (bitsA[j] == 0) continue;
            bitsA[j] = 0;
            if (bitsA[a] == 1) continue;
            bitsA[a] = 1;
            if (bitsA[b] == 1) continue;
            bitsA[b] = 1;

            double hAI = fcidump.h2[idx4(i/2, j/2, a/2, b/2, norb)];
            if (hAI == 0) continue;

            int sign = excitation_sign_double(ref_bits, i, j, a, b);
            std::string key = spinorbitals_to_occupation(bitsA);
            acc[key] += cI * sign * hAI;

            #ifndef NDEBUG
            std::cout << std::endl;
            std::cout << "transition: " << i << " " << j << " / " << a << " " << b <<
                " [" << i/2 << " " << j/2 << " / " << a/2 << " " << b/2 << "]" <<std::endl;
            std::cout << "vector " << bitsA[0] << bitsA[1] << bitsA[2] << bitsA[3]  << std::endl;
            std::cout << "coefficient " << hAI << std::endl;
            std::cout << "**> " << key << " " << sign << " " << hAI << " " << acc[key] << std::endl;
            #endif
        }
    }

    // determinats list
    std::cout << std::endl;

    #ifndef NDEBUG
    std::cout << "Determinants list" << std::endl;
    for (const auto& det : wfn.dets) std::cout << det.occupation << std::endl;
    std::cout << std::endl;
    #endif

    // --- Sum squares for variance ---
    std::cout << "Operated state (H | psi >)" << std::endl;
    double var = 0.0;
    for (const auto& kv : acc) {
        const std::string& key = kv.first;
        double value = kv.second;

        //std::cout << key << " " << value << std::endl;

        bool found = std::any_of(wfn.dets.begin(), wfn.dets.end(),
            [&](const Determinant& d) {return d.occupation == key;}
        );

        if (! found) {
            std::cout << "outside : " << key << " : " << value << std::endl;
            var += kv.second * kv.second;
        } else {
            std::cout << "inside  : " << key << " : " << value << std::endl;
        }
    }
    return var;
}

int main() {
    FCIDUMP fcidump = read_fcidump("/Users/abel/TEST/DICE/FCIDUMP");
    std::cout << "n_orb = " << fcidump.norb << std::endl;

    #ifndef NDEBUG
    print_fcidump(fcidump);
    #endif

    WFN wfn = read_determinants("/Users/abel/TEST/DICE/dets.bin");

    // Test Print determinants
    std::cout << std::endl << "Wave function" << std::endl;
    for (const auto& d : wfn.dets) {
        std::cout << "det : " << d.occupation << " : " << d.coefficient <<  "\n";
    }

    // compute projected variance here
    double variance = projected_variance(fcidump, wfn);
    std::cout << std::endl << "Final variance: " << variance << std::endl;

    return 0;
}