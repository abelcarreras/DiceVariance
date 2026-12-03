#include "definitions.h"
#include <iostream>
#include <iomanip>
#include <limits>
#include <chrono>
#include <string>
#include <vector>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>

// H|psi> expanded on configurations: occupation string -> coefficient
using HPsi = std::unordered_map<std::string, double>;


int excitation_sign_fast(const std::vector<int>& bits, int i, int a) {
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
    std::vector<int>& occ,
    int i, int j,
    int a, int b
) {
    int sign = +1;

    // annihilate i
    sign *= fermionic_sign_single(occ, i);
    if (occ[i] == 0) return 0;
    occ[i] = 0;

    // annihilate j
    sign *= fermionic_sign_single(occ, j);
    if (occ[j] == 0) return 0;
    occ[j] = 0;

    // create a
    sign *= fermionic_sign_single(occ, a);
    if (occ[a] == 1) return 0;
    occ[a] = 1;

    // create b
    sign *= fermionic_sign_single(occ, b);
    if (occ[b] == 1) return 0;
    occ[b] = 1;

    return sign;
}

int excitation_sign_single(
    std::vector<int>& occ,
    int i, int a
) {
    int sign = +1;

    // annihilate i
    sign *= fermionic_sign_single(occ, i);
    if (occ[i] == 0) return 0;
    occ[i] = 0;

    // create a
    sign *= fermionic_sign_single(occ, a);
    if (occ[a] == 1) return 0;
    occ[a] = 1;

    return sign;
}

// Accumulate H|psi> on every configuration connected to psi by single and
// double excitations (configurations of psi included)
HPsi apply_hamiltonian(const FCIDUMP& fcidump, const WFN& wfn) {
    int norb = fcidump.norb;
    int nspin = 2 * norb;

    HPsi acc;
    std::string key;
    int sign;
    double hAI;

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

                // apply excitation to reference configuration
                std::vector<int> bitsA = ref_bits;
                sign = excitation_sign_single(bitsA, i, a);
                if (sign == 0) continue;

                hAI = fcidump.h1[idx2(a/2, i/2, norb)]; // 1e
                if (hAI == 0) continue;

                key = spinorbitals_to_occupation(bitsA);
                acc[key] += cI * sign * hAI;

                #ifdef DICEVAR_TRACE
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

            // spin restrictions (exchange + direct removing double counting)
            // leaves only: aaaa bbbb abba & baab
            if (!((spin(i) == spin(b)) && (spin(j) == spin(a)))) continue;

            // apply excitation to reference configuration
            std::vector<int> bitsA = ref_bits;
            sign = excitation_sign_double(bitsA, i, j, a, b);
            if (sign == 0) continue;

            hAI = fcidump.h2[idx4(i/2, j/2, a/2, b/2, norb)];
            if (hAI == 0) continue;

            key = spinorbitals_to_occupation(bitsA);
            acc[key] += cI * sign * hAI;

            #ifdef DICEVAR_TRACE
            std::cout << std::endl;
            std::cout << "transition: " << i << " " << j << " / " << a << " " << b <<
                " [" << i/2 << " " << j/2 << " / " << a/2 << " " << b/2 << "]" <<std::endl;
            std::cout << "vector " << bitsA[0] << bitsA[1] << bitsA[2] << bitsA[3]  << std::endl;
            std::cout << "coefficient " << hAI << std::endl;
            std::cout << "**> " << key << " " << sign << " " << hAI << " " << acc[key] << std::endl;
            #endif
        }
    }

    return acc;
}

struct VarianceResult {
    double variance = 0.0;
    std::size_t n_outside = 0;  // connected configurations not in psi
};

// Sum the squares of the H|psi> components that lie outside psi.
// With verbose, also list every component (inside and outside psi).
VarianceResult outside_variance(const HPsi& acc, const WFN& wfn, bool verbose) {

    #ifdef DICEVAR_TRACE
    std::cout << std::endl << "Determinants list" << std::endl;
    for (const auto& det : wfn.dets) std::cout << det.occupation << std::endl;
    #endif

    // configurations of psi, for O(1) membership tests
    std::unordered_set<std::string> in_psi;
    in_psi.reserve(wfn.dets.size());
    for (const auto& det : wfn.dets) in_psi.insert(det.occupation);

    if (verbose) std::cout << "\nOperated state (H | psi >)\n";

    VarianceResult result;
    for (const auto& [key, value] : acc) {
        const bool inside = in_psi.count(key) > 0;
        if (!inside) {
            result.variance += value * value;
            ++result.n_outside;
        }
        if (verbose) std::cout << (inside ? "inside  : " : "outside : ") << key << " : " << value << '\n';
    }
    return result;
}

void print_usage(const char* prog) {
    std::cout << "usage: " << prog << " [-v | --verbose]\n"
              << "Reads FCIDUMP and dets.bin from the current directory and prints the projected variance.\n"
              << "  -v, --verbose   also list the wave function and every component of H|psi>\n";
}

using Clock = std::chrono::steady_clock;

double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

int main(int argc, char* argv[]) {
    bool verbose = false;
    for (int k = 1; k < argc; ++k) {
        const std::string arg = argv[k];
        if (arg == "-v" || arg == "--verbose") {
            verbose = true;
        } else if (arg == "-h" || arg == "--help") {
            print_usage(argv[0]);
            return 0;
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            print_usage(argv[0]);
            return 1;
        }
    }

    const auto t_start = Clock::now();

    auto t = Clock::now();
    FCIDUMP fcidump = read_fcidump("FCIDUMP");
    const double t_fcidump = seconds_since(t);
    std::cout << "n_orb = " << fcidump.norb << std::endl;

    #ifdef DICEVAR_TRACE
    print_fcidump(fcidump);
    #endif

    t = Clock::now();
    WFN wfn = read_determinants("dets.bin");
    const double t_dets = seconds_since(t);
    std::cout << "n_dets = " << wfn.dets.size() << std::endl;

    if (verbose) {
        std::cout << "\nWave function\n";
        for (const auto& d : wfn.dets) {
            std::cout << "det : " << d.occupation << " : " << d.coefficient << '\n';
        }
    }

    // H|psi> on all connected configurations
    t = Clock::now();
    const HPsi hpsi = apply_hamiltonian(fcidump, wfn);
    const double t_apply = seconds_since(t);

    // projected variance: sum over configurations outside psi
    t = Clock::now();
    const VarianceResult result = outside_variance(hpsi, wfn, verbose);
    const double t_variance = seconds_since(t);

    std::cout << "\nConnected configurations: " << hpsi.size()
              << " (outside psi: " << result.n_outside << ")\n";

    std::cout << std::fixed << std::setprecision(3)
              << "\nTimings (s)\n"
              << "  read FCIDUMP   " << std::setw(10) << t_fcidump << '\n'
              << "  read dets.bin  " << std::setw(10) << t_dets << '\n'
              << "  H|psi>         " << std::setw(10) << t_apply << '\n'
              << "  variance       " << std::setw(10) << t_variance << '\n'
              << "  total          " << std::setw(10) << seconds_since(t_start) << '\n';

    std::cout << std::defaultfloat << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "\nFinal variance: " << result.variance << std::endl;

    return 0;
}