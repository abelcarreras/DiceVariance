#include "definitions.h"
#include "determinant.h"
#include <iostream>
#include <iomanip>
#include <limits>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;

double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

// Accumulate H|psi> on every configuration connected to psi by single and
// double excitations (configurations of psi included).
//
// H = sum_pq h_pq a+_p a_q + 1/2 sum_pqrs (pq|rs) a+_p a+_r a_s a_q over
// spin-orbitals. For each determinant I of psi every connected configuration
// A gets a single update with the full <A|H|I>:
//  - diagonal:  sum_i h_ii + sum_{i<j} [(ii|jj) - d(i,j) (ij|ji)]
//  - single k -> c:  h_ck + sum_{l != k} [(kc|ll) - d(k,l) (kl|lc)]
//  - double i<j -> a,b:  (ib|ja) - d(i,j) (ia|jb), with a < b for equal spins,
//    and a with the spin of j, b with the spin of i for opposite spins
// where d(p,q) is 1 for equal spins, 0 otherwise; the fermionic sign of the
// excitation multiplies the singles and doubles. A configuration is updated
// whenever any integral in its element is nonzero.
template <int W>
DetMap<W> apply_hamiltonian(const FCIDUMP& fcidump, const WFN& wfn, const std::vector<Det<W>>& dets) {
    const int norb = fcidump.norb;
    const std::vector<double>& h1 = fcidump.h1;
    const std::vector<double>& h2 = fcidump.h2;

    // h_pq and (pq|rs) in chemists' notation for spatial orbitals
    // (read_fcidump stores h2[p,r,s,q] = (pq|rs)/2)
    const auto hcore = [&](int p, int q) { return h1[idx2(p, q, norb)]; };
    const auto eri = [&](int p, int q, int r, int s) { return 2.0 * h2[idx4(p, r, s, q, norb)]; };

    // spin-orbitals of each spin (spin-orbital p has spin p % 2)
    const Det<W> spin_orbitals[2] = {spin_mask<W>(norb, 0), spin_mask<W>(norb, 1)};

    DetMap<W> acc;

    for (std::size_t I = 0; I < dets.size(); ++I) {
        const Det<W>& ref = dets[I];
        const double cI = wfn.dets[I].coefficient;

        // empty spin-orbitals of each spin
        const Det<W> virt[2] = {unoccupied(spin_orbitals[0], ref), unoccupied(spin_orbitals[1], ref)};

        // --- Diagonal ---
        {
            double hII = 0.0;
            bool nonzero = false;
            for_each_set_bit(ref, [&](int i) {
                const double h = hcore(i / 2, i / 2);
                hII += h;
                nonzero |= (h != 0);
                for_each_set_bit(bits_above(ref, i), [&](int j) {
                    const double coulomb = eri(i / 2, i / 2, j / 2, j / 2);
                    const double exchange = ((i & 1) == (j & 1)) ? eri(i / 2, j / 2, j / 2, i / 2) : 0.0;
                    hII += coulomb - exchange;
                    nonzero |= (coulomb != 0 || exchange != 0);
                });
            });
            if (nonzero) {
                double& value = acc[ref];
                value += cI * hII;

                #ifdef DICEVAR_TRACE
                std::cout << "\ndiagonal: " << det_to_occupation(ref, norb) << " " << hII << " " << value << std::endl;
                #endif
            }
        }

        // --- Singles: k -> c, same spin ---
        for_each_set_bit(ref, [&](int k) {
            const int parity_k = parity_below(ref, k);
            Det<W> d1 = ref;
            d1.clear(k);

            for_each_set_bit(virt[k & 1], [&](int c) {
                double hAI = hcore(c / 2, k / 2);
                bool nonzero = (hAI != 0);
                for_each_set_bit(d1, [&](int l) {
                    const double coulomb = eri(k / 2, c / 2, l / 2, l / 2);
                    const double exchange = ((k & 1) == (l & 1)) ? eri(k / 2, l / 2, l / 2, c / 2) : 0.0;
                    hAI += coulomb - exchange;
                    nonzero |= (coulomb != 0 || exchange != 0);
                });
                if (!nonzero) return;

                const int sign = (parity_k ^ parity_below(d1, c)) ? -1 : 1;
                Det<W> A = d1;
                A.set(c);
                double& value = acc[A];
                value += cI * sign * hAI;

                #ifdef DICEVAR_TRACE
                std::cout << std::endl;
                std::cout << "transition: " << k << " / " << c << " [ " << k/2 << " / " << c/2 << " ] " << std::endl;
                std::cout << ">>> " << det_to_occupation(A, norb) << " " << sign << " " << hAI << " " << value << std::endl;
                #endif
            });
        });

        // --- Doubles: i < j -> a, b ---
        for_each_set_bit(ref, [&](int i) {
            const int parity_i = parity_below(ref, i);
            Det<W> d1 = ref;
            d1.clear(i);

            for_each_set_bit(bits_above(d1, i), [&](int j) {
                const int parity_ij = parity_i ^ parity_below(d1, j);
                Det<W> d2 = d1;
                d2.clear(j);
                const bool same_spin = (i & 1) == (j & 1);

                // a has the spin of j, b the spin of i; for equal spins a < b
                for_each_set_bit(virt[j & 1], [&](int a) {
                    const int parity_ija = parity_ij ^ parity_below(d2, a);
                    Det<W> d3 = d2;
                    d3.set(a);
                    const Det<W> b_choices = same_spin ? bits_above(virt[i & 1], a) : virt[i & 1];

                    for_each_set_bit(b_choices, [&](int b) {
                        const double direct = eri(i / 2, b / 2, j / 2, a / 2);
                        const double exchange = same_spin ? eri(i / 2, a / 2, j / 2, b / 2) : 0.0;
                        if (direct == 0 && exchange == 0) return;
                        const double hAI = direct - exchange;

                        const int sign = (parity_ija ^ parity_below(d3, b)) ? -1 : 1;
                        Det<W> A = d3;
                        A.set(b);
                        double& value = acc[A];
                        value += cI * sign * hAI;

                        #ifdef DICEVAR_TRACE
                        std::cout << std::endl;
                        std::cout << "transition: " << i << " " << j << " / " << a << " " << b <<
                            " [" << i/2 << " " << j/2 << " / " << a/2 << " " << b/2 << "]" << std::endl;
                        std::cout << "**> " << det_to_occupation(A, norb) << " " << sign << " " << hAI << " " << value << std::endl;
                        #endif
                    });
                });
            });
        });
    }

    return acc;
}

// Neumaier (compensated) summation: the rounding error stays at the level of
// the last digit instead of growing with the number of terms, so the result
// barely depends on the order in which terms are added
class CompensatedSum {
public:
    void add(double x) {
        const double t = sum_ + x;
        compensation_ += (std::abs(sum_) >= std::abs(x)) ? (sum_ - t) + x : (x - t) + sum_;
        sum_ = t;
    }
    double value() const { return sum_ + compensation_; }

private:
    double sum_ = 0.0;
    double compensation_ = 0.0;
};

struct VarianceResult {
    double variance = 0.0;
    std::size_t n_outside = 0;  // connected configurations not in psi
};

// Sum the squares of the H|psi> components that lie outside psi.
// With verbose, also list every component (inside and outside psi).
template <int W>
VarianceResult outside_variance(const DetMap<W>& hpsi, const std::vector<Det<W>>& dets, int norb, bool verbose) {

    #ifdef DICEVAR_TRACE
    std::cout << std::endl << "Determinants list" << std::endl;
    for (const auto& det : dets) std::cout << det_to_occupation(det, norb) << std::endl;
    #endif

    // configurations of psi, for O(1) membership tests
    DetMap<W> in_psi(dets.size());
    for (const auto& det : dets) in_psi[det] = 1.0;

    if (verbose) std::cout << "\nOperated state (H | psi >)\n";

    VarianceResult result;
    CompensatedSum variance;
    hpsi.for_each([&](const Det<W>& key, double value) {
        const bool inside = in_psi.contains(key);
        if (!inside) {
            variance.add(value * value);
            ++result.n_outside;
        }
        if (verbose) {
            std::cout << (inside ? "inside  : " : "outside : ") << det_to_occupation(key, norb) << " : " << value << '\n';
        }
    });
    result.variance = variance.value();
    return result;
}

struct RunResult {
    double variance = 0.0;
    std::size_t n_connected = 0;  // configurations in H|psi>, psi included
    std::size_t n_outside = 0;    // configurations in H|psi> not in psi
    double t_apply = 0.0;         // seconds building H|psi>
    double t_variance = 0.0;      // seconds summing the variance
};

// Projected variance with determinants stored in W 64-bit words
template <int W>
RunResult projected_variance(const FCIDUMP& fcidump, const WFN& wfn, bool verbose) {
    std::vector<Det<W>> dets;
    dets.reserve(wfn.dets.size());
    for (const auto& det : wfn.dets) dets.push_back(det_from_occupation<W>(det.occupation));

    RunResult result;

    // H|psi> on all connected configurations
    auto t = Clock::now();
    const DetMap<W> hpsi = apply_hamiltonian(fcidump, wfn, dets);
    result.t_apply = seconds_since(t);
    result.n_connected = hpsi.size();

    // projected variance: sum over configurations outside psi
    t = Clock::now();
    const VarianceResult var = outside_variance(hpsi, dets, fcidump.norb, verbose);
    result.t_variance = seconds_since(t);
    result.variance = var.variance;
    result.n_outside = var.n_outside;

    return result;
}

// Projected variance, using the smallest bit-string width that fits norb orbitals
RunResult projected_variance(const FCIDUMP& fcidump, const WFN& wfn, bool verbose) {
    switch (det_words(fcidump.norb)) {
        case 1: return projected_variance<1>(fcidump, wfn, verbose);
        case 2: return projected_variance<2>(fcidump, wfn, verbose);
        case 3: return projected_variance<3>(fcidump, wfn, verbose);
        case 4: return projected_variance<4>(fcidump, wfn, verbose);
        case 5: return projected_variance<5>(fcidump, wfn, verbose);
        case 6: return projected_variance<6>(fcidump, wfn, verbose);
        case 7: return projected_variance<7>(fcidump, wfn, verbose);
        case 8: return projected_variance<8>(fcidump, wfn, verbose);
        default:
            throw std::runtime_error("Too many orbitals (" + std::to_string(fcidump.norb) + "): at most 256 are supported");
    }
}

void print_usage(const char* prog) {
    std::cout << "usage: " << prog << " [-v | --verbose]\n"
              << "Reads FCIDUMP and dets.bin from the current directory and prints the projected variance.\n"
              << "  -v, --verbose   also list the wave function and every component of H|psi>\n";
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

    if (wfn.norb != fcidump.norb) {
        std::cerr << "Error: dets.bin has " << wfn.norb << " orbitals but FCIDUMP has " << fcidump.norb << "\n";
        return 1;
    }

    if (verbose) {
        std::cout << "\nWave function\n";
        for (const auto& d : wfn.dets) {
            std::cout << "det : " << d.occupation << " : " << d.coefficient << '\n';
        }
    }

    const RunResult result = projected_variance(fcidump, wfn, verbose);

    std::cout << "\nConnected configurations: " << result.n_connected
              << " (outside psi: " << result.n_outside << ")\n";

    std::cout << std::fixed << std::setprecision(3)
              << "\nTimings (s)\n"
              << "  read FCIDUMP   " << std::setw(10) << t_fcidump << '\n'
              << "  read dets.bin  " << std::setw(10) << t_dets << '\n'
              << "  H|psi>         " << std::setw(10) << result.t_apply << '\n'
              << "  variance       " << std::setw(10) << result.t_variance << '\n'
              << "  total          " << std::setw(10) << seconds_since(t_start) << '\n';

    std::cout << std::defaultfloat << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "\nFinal variance: " << result.variance << std::endl;

    return 0;
}
