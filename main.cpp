#include "definitions.h"
#include "determinant.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using Clock = std::chrono::steady_clock;

double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

// Number of threads used by parallel regions
int max_threads() {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

// Configurations A connected to a determinant I by the Hamiltonian, with <A|H|I>.
//
// H = sum_pq h_pq a+_p a_q + 1/2 sum_pqrs (pq|rs) a+_p a+_r a_s a_q over
// spin-orbitals. Every connected configuration A gets the full <A|H|I>:
//  - diagonal:  sum_i h_ii + sum_{i<j} [(ii|jj) - d(i,j) (ij|ji)]
//  - single k -> c:  h_ck + sum_{l != k} [(kc|ll) - d(k,l) (kl|lc)]
//  - double i<j -> a,b:  (ib|ja) - d(i,j) (ia|jb), with a < b for equal spins,
//    and a with the spin of j, b with the spin of i for opposite spins
// where d(p,q) is 1 for equal spins, 0 otherwise; the fermionic sign of the
// excitation multiplies the singles and doubles. A configuration is reported
// whenever any integral in its element is nonzero.
template <int W>
class Connections {
public:
    explicit Connections(const FCIDUMP& fcidump)
        : norb_(fcidump.norb), h1_(fcidump.h1), h2_(fcidump.h2),
          spin_orbitals_{spin_mask<W>(fcidump.norb, 0), spin_mask<W>(fcidump.norb, 1)} {}

    // Upper bound on the number of configurations connected to ref (ref included)
    std::size_t max_count(const Det<W>& ref) const {
        std::size_t n[2], v[2];
        for (int s = 0; s < 2; ++s) {
            n[s] = count(occupied(spin_orbitals_[s], ref));
            v[s] = norb_ - n[s];
        }
        const auto pairs = [](std::size_t x) { return x * (x - 1) / 2; };
        return 1 + n[0] * v[0] + n[1] * v[1]
                 + pairs(n[0]) * pairs(v[0]) + pairs(n[1]) * pairs(v[1]) + n[0] * n[1] * v[0] * v[1];
    }

    // Call sink(A, cI * <A|H|ref>) for every configuration A connected to ref
    // (ref itself included)
    template <class Sink>
    void for_each(const Det<W>& ref, double cI, Sink&& sink) const {
        // empty spin-orbitals of each spin
        const Det<W> virt[2] = {unoccupied(spin_orbitals_[0], ref), unoccupied(spin_orbitals_[1], ref)};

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
                sink(ref, cI * hII);

                #ifdef DICEVAR_TRACE
                std::cout << "\ndiagonal: " << det_to_occupation(ref, norb_) << " " << hII << " " << cI * hII << std::endl;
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
                sink(A, cI * sign * hAI);

                #ifdef DICEVAR_TRACE
                std::cout << std::endl;
                std::cout << "transition: " << k << " / " << c << " [ " << k/2 << " / " << c/2 << " ] " << std::endl;
                std::cout << ">>> " << det_to_occupation(A, norb_) << " " << sign << " " << hAI << " " << cI * sign * hAI << std::endl;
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
                        sink(A, cI * sign * hAI);

                        #ifdef DICEVAR_TRACE
                        std::cout << std::endl;
                        std::cout << "transition: " << i << " " << j << " / " << a << " " << b <<
                            " [" << i/2 << " " << j/2 << " / " << a/2 << " " << b/2 << "]" << std::endl;
                        std::cout << "**> " << det_to_occupation(A, norb_) << " " << sign << " " << hAI << " " << cI * sign * hAI << std::endl;
                        #endif
                    });
                });
            });
        });
    }

private:
    // h_pq and (pq|rs) in chemists' notation for spatial orbitals
    // (read_fcidump stores h2[p,r,s,q] = (pq|rs)/2)
    double hcore(int p, int q) const { return h1_[idx2(p, q, norb_)]; }
    double eri(int p, int q, int r, int s) const { return 2.0 * h2_[idx4(p, r, s, q, norb_)]; }

    int norb_;
    const std::vector<double>& h1_;
    const std::vector<double>& h2_;
    Det<W> spin_orbitals_[2];  // spin-orbitals of each spin (spin-orbital p has spin p % 2)
};

// H|psi> is accumulated in 2^shard_bits independent hash maps (shards),
// chosen by the high bits of each configuration's hash. The number of shards
// does not depend on the number of threads, so neither do the results.
constexpr int shard_bits = 10;
constexpr std::size_t n_shards = std::size_t{1} << shard_bits;
static_assert(shard_bits <= 16, "shard numbers are stored in 16 bits");

template <int W>
inline std::size_t shard_of(const Det<W>& d) { return det_hash(d) >> (64 - shard_bits); }

// H|psi>: configuration -> coefficient, one map per shard
template <int W>
using HPsi = std::vector<DetMap<W>>;

// Contributions cI <A|H|I> of a range of determinants I, grouped by the shard
// of A, keeping their generation order within each shard
template <int W>
struct ContributionBuffer {
    struct Entry {
        Det<W> key;
        double value;
    };

    std::vector<Entry> generated;      // in generation order
    std::vector<Entry> grouped;        // grouped[start[s] .. start[s+1]) belong to shard s
    std::vector<std::size_t> start;

    // Stable counting sort of generated into grouped
    void group_by_shard() {
        const std::size_t n = generated.size();
        shard_.resize(n);
        start.assign(n_shards + 1, 0);
        for (std::size_t k = 0; k < n; ++k) {
            shard_[k] = static_cast<std::uint16_t>(shard_of(generated[k].key));
            ++start[shard_[k] + 1];
        }
        for (std::size_t s = 0; s < n_shards; ++s) start[s + 1] += start[s];

        grouped.resize(n);
        next_.assign(start.begin(), start.end() - 1);
        for (std::size_t k = 0; k < n; ++k) grouped[next_[shard_[k]]++] = generated[k];
    }

private:
    std::vector<std::uint16_t> shard_;  // shard of each generated entry
    std::vector<std::size_t> next_;     // next free position of each shard in grouped
};

// How the determinants of psi are split for the parallel accumulation
struct BatchPlan {
    std::size_t n_batches = 0;
    std::size_t batch_dets = 0;  // determinants per batch (the last one may have fewer)
    std::size_t chunk_dets = 0;  // determinants per task within a batch
};

// Accumulate H|psi> on every configuration connected to psi (psi included).
//
// Determinants are processed in batches whose buffered contributions take
// at most about buffer_bytes (but at least a few determinants per thread).
// In each batch, threads first generate the contributions of chunks of
// determinants, grouped by shard; then each shard adds the contributions of
// all chunks in determinant order. Every component of H|psi> is thus summed
// in the same order whatever the number of threads.
template <int W>
HPsi<W> apply_hamiltonian(const FCIDUMP& fcidump, const WFN& wfn, const std::vector<Det<W>>& dets,
                          std::size_t buffer_bytes, BatchPlan& plan) {
    using Entry = typename ContributionBuffer<W>::Entry;

    const Connections<W> connections(fcidump);
    HPsi<W> hpsi(n_shards);

    const std::size_t n_dets = dets.size();
    if (n_dets == 0) return hpsi;

    std::size_t max_per_det = 1;
    for (const auto& det : dets) max_per_det = std::max(max_per_det, connections.max_count(det));

    // each contribution is stored twice (generated and grouped) plus its shard number
    const std::size_t bytes_per_det = max_per_det * (2 * sizeof(Entry) + sizeof(std::uint16_t));
    const std::size_t n_threads = max_threads();
    plan.batch_dets = std::min(n_dets, std::max(buffer_bytes / bytes_per_det, 4 * n_threads));
    plan.chunk_dets = std::max<std::size_t>(1, plan.batch_dets / (16 * n_threads));
    plan.n_batches = (n_dets + plan.batch_dets - 1) / plan.batch_dets;

    std::vector<ContributionBuffer<W>> buffers((plan.batch_dets + plan.chunk_dets - 1) / plan.chunk_dets);

    for (std::size_t first = 0; first < n_dets; first += plan.batch_dets) {
        const std::size_t last = std::min(n_dets, first + plan.batch_dets);
        const auto n_chunks = static_cast<std::int64_t>((last - first + plan.chunk_dets - 1) / plan.chunk_dets);

        // 1) contributions of each chunk of determinants, grouped by shard
        #pragma omp parallel for schedule(dynamic, 1)
        for (std::int64_t c = 0; c < n_chunks; ++c) {
            ContributionBuffer<W>& buffer = buffers[c];
            const std::size_t begin = first + c * plan.chunk_dets;
            const std::size_t end = std::min(last, begin + plan.chunk_dets);

            buffer.generated.clear();
            buffer.generated.reserve((end - begin) * max_per_det);
            for (std::size_t I = begin; I < end; ++I) {
                connections.for_each(dets[I], wfn.dets[I].coefficient, [&](const Det<W>& A, double contribution) {
                    buffer.generated.push_back({A, contribution});
                });
            }
            buffer.group_by_shard();
        }

        // 2) add them to each shard, in determinant order
        #pragma omp parallel for schedule(dynamic, 1)
        for (std::int64_t s = 0; s < static_cast<std::int64_t>(n_shards); ++s) {
            DetMap<W>& shard = hpsi[s];
            for (std::int64_t c = 0; c < n_chunks; ++c) {
                const ContributionBuffer<W>& buffer = buffers[c];
                for (std::size_t k = buffer.start[s]; k < buffer.start[s + 1]; ++k) {
                    shard[buffer.grouped[k].key] += buffer.grouped[k].value;
                }
            }
        }
    }

    return hpsi;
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
    void add(const CompensatedSum& other) {
        add(other.sum_);
        compensation_ += other.compensation_;
    }
    double value() const { return sum_ + compensation_; }

private:
    double sum_ = 0.0;
    double compensation_ = 0.0;
};

struct VarianceResult {
    double variance = 0.0;
    std::size_t n_connected = 0;  // configurations in H|psi>, psi included
    std::size_t n_outside = 0;    // configurations in H|psi> not in psi
};

// Sum the squares of the H|psi> components that lie outside psi.
// With verbose, also list every component (inside and outside psi).
template <int W>
VarianceResult outside_variance(const HPsi<W>& hpsi, const std::vector<Det<W>>& dets, int norb, bool verbose) {

    #ifdef DICEVAR_TRACE
    std::cout << std::endl << "Determinants list" << std::endl;
    for (const auto& det : dets) std::cout << det_to_occupation(det, norb) << std::endl;
    #endif

    // configurations of psi, for O(1) membership tests
    DetMap<W> in_psi(dets.size());
    for (const auto& det : dets) in_psi[det] = 1.0;

    const auto n = static_cast<std::int64_t>(hpsi.size());
    std::vector<CompensatedSum> shard_sum(n);
    std::vector<std::size_t> shard_outside(n);

    #pragma omp parallel for schedule(dynamic, 1)
    for (std::int64_t s = 0; s < n; ++s) {
        CompensatedSum sum;
        std::size_t n_outside = 0;
        hpsi[s].for_each([&](const Det<W>& key, double value) {
            if (!in_psi.contains(key)) {
                sum.add(value * value);
                ++n_outside;
            }
        });
        shard_sum[s] = sum;
        shard_outside[s] = n_outside;
    }

    // combine the shards in order, so the result does not depend on the threads
    VarianceResult result;
    CompensatedSum variance;
    for (std::int64_t s = 0; s < n; ++s) {
        variance.add(shard_sum[s]);
        result.n_outside += shard_outside[s];
        result.n_connected += hpsi[s].size();
    }
    result.variance = variance.value();

    if (verbose) {
        std::cout << "\nOperated state (H | psi >)\n";
        for (const auto& shard : hpsi) {
            shard.for_each([&](const Det<W>& key, double value) {
                std::cout << (in_psi.contains(key) ? "inside  : " : "outside : ")
                          << det_to_occupation(key, norb) << " : " << value << '\n';
            });
        }
    }
    return result;
}

struct RunResult {
    VarianceResult variance;
    BatchPlan plan;
    double t_apply = 0.0;     // seconds building H|psi>
    double t_variance = 0.0;  // seconds summing the variance
};

// Projected variance with determinants stored in W 64-bit words
template <int W>
RunResult projected_variance(const FCIDUMP& fcidump, const WFN& wfn, bool verbose, std::size_t buffer_bytes) {
    std::vector<Det<W>> dets;
    dets.reserve(wfn.dets.size());
    for (const auto& det : wfn.dets) dets.push_back(det_from_occupation<W>(det.occupation));

    RunResult result;

    // H|psi> on all connected configurations
    auto t = Clock::now();
    const HPsi<W> hpsi = apply_hamiltonian(fcidump, wfn, dets, buffer_bytes, result.plan);
    result.t_apply = seconds_since(t);

    // projected variance: sum over configurations outside psi
    t = Clock::now();
    result.variance = outside_variance(hpsi, dets, fcidump.norb, verbose);
    result.t_variance = seconds_since(t);

    return result;
}

// Projected variance, using the smallest bit-string width that fits norb orbitals
RunResult projected_variance(const FCIDUMP& fcidump, const WFN& wfn, bool verbose, std::size_t buffer_bytes) {
    switch (det_words(fcidump.norb)) {
        case 1: return projected_variance<1>(fcidump, wfn, verbose, buffer_bytes);
        case 2: return projected_variance<2>(fcidump, wfn, verbose, buffer_bytes);
        case 3: return projected_variance<3>(fcidump, wfn, verbose, buffer_bytes);
        case 4: return projected_variance<4>(fcidump, wfn, verbose, buffer_bytes);
        case 5: return projected_variance<5>(fcidump, wfn, verbose, buffer_bytes);
        case 6: return projected_variance<6>(fcidump, wfn, verbose, buffer_bytes);
        case 7: return projected_variance<7>(fcidump, wfn, verbose, buffer_bytes);
        case 8: return projected_variance<8>(fcidump, wfn, verbose, buffer_bytes);
        default:
            throw std::runtime_error("Too many orbitals (" + std::to_string(fcidump.norb) + "): at most 256 are supported");
    }
}

void print_usage(const char* prog) {
    std::cout << "usage: " << prog << " [-v | --verbose] [--buffer-mb N]\n"
              << "Reads FCIDUMP and dets.bin from the current directory and prints the projected variance.\n"
              << "  -v, --verbose   also list the wave function and every component of H|psi>\n"
              << "  --buffer-mb N   memory for buffered contributions, in MB (default 512); larger\n"
              << "                  values mean fewer synchronization points between threads\n"
              << "The number of threads is set with OMP_NUM_THREADS.\n";
}

int main(int argc, char* argv[]) {
    bool verbose = false;
    std::size_t buffer_mb = 512;
    for (int k = 1; k < argc; ++k) {
        const std::string arg = argv[k];
        if (arg == "-v" || arg == "--verbose") {
            verbose = true;
        } else if (arg == "--buffer-mb" && k + 1 < argc) {
            const std::string value = argv[++k];
            if (value.empty() || value.size() > 9 || value.find_first_not_of("0123456789") != std::string::npos
                || std::stoull(value) == 0) {
                std::cerr << "--buffer-mb needs a positive integer, got: " << value << "\n";
                return 1;
            }
            buffer_mb = std::stoull(value);
        } else if (arg == "-h" || arg == "--help") {
            print_usage(argv[0]);
            return 0;
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            print_usage(argv[0]);
            return 1;
        }
    }

    #if defined(DICEVAR_TRACE) && defined(_OPENMP)
    omp_set_num_threads(1);  // keep the trace output in order
    #endif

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
    std::cout << "threads = " << max_threads() << std::endl;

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

    const RunResult result = projected_variance(fcidump, wfn, verbose, buffer_mb << 20);

    std::cout << "\nConnected configurations: " << result.variance.n_connected
              << " (outside psi: " << result.variance.n_outside << ")\n"
              << "Batches: " << result.plan.n_batches << " of up to " << result.plan.batch_dets
              << " determinants, in tasks of " << result.plan.chunk_dets << "\n";

    std::cout << std::fixed << std::setprecision(3)
              << "\nTimings (s)\n"
              << "  read FCIDUMP   " << std::setw(10) << t_fcidump << '\n'
              << "  read dets.bin  " << std::setw(10) << t_dets << '\n'
              << "  H|psi>         " << std::setw(10) << result.t_apply << '\n'
              << "  variance       " << std::setw(10) << result.t_variance << '\n'
              << "  total          " << std::setw(10) << seconds_since(t_start) << '\n';

    std::cout << std::defaultfloat << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "\nFinal variance: " << result.variance.variance << std::endl;

    return 0;
}
