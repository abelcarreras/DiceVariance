#include "definitions.h"
#include <iostream>
#include <fstream>
#include <string>


FCIDUMP read_fcidump(const std::string& filename) {
    FCIDUMP fcidump;

    std::ifstream file(filename);
    if (!file) {
        throw std::runtime_error("Cannot open FCIDUMP file");
    }

    std::string header_line;
    std::string line;
    bool in_header = false;

    while (std::getline(file, line)) {
        if (line.find("&FCI") != std::string::npos) {
            in_header = true;
        }

        if (in_header) {
            if (line.find("&END") != std::string::npos) {
                break;
            }
            header_line += line;
        }
    }

    if (header_line.find("NORB=") != std::string::npos) {
        auto pos_i = header_line.find("NORB=");
        header_line = header_line.substr(pos_i + 5);
        auto pos_f = header_line.find(',');
        fcidump.norb = std::stoi(header_line.substr(0, pos_f));

    } if (header_line.find("NELEC=") != std::string::npos) {
        auto pos_i = header_line.find("NELEC=");
        header_line = header_line.substr(pos_i + 6);
        auto pos_f = header_line.find(',');
        fcidump.nelec = std::stoi(header_line.substr(0, pos_f));

    } if (header_line.find("MS2=") != std::string::npos) {
        auto pos_i = header_line.find("MS2=");
        header_line = header_line.substr(pos_i + 4);
        auto pos_f = header_line.find(',');
        fcidump.ms2 = std::stoi(header_line.substr(0, pos_f));
    }

    int n = fcidump.norb;
    fcidump.h1.assign(n*n, 0.0);
    fcidump.h2.assign(n*n*n*n, 0.0);

    // Now read integrals
    double value;
    int i, j, k, l;

    while (file >> value >> i >> j >> k >> l) {

        // Nuclear repulsion energy
        if (i == 0 && j == 0 && k == 0 && l == 0) {
            fcidump.enuc = value;
            continue;
        }

        // Convert to 0-based indices
        i--; j--; k--; l--;

        if (k == -1 && l == -1) {
            // 1-electron integral
            // std::cout << idx2(i, j, n) << " "  << value << std::endl;

            fcidump.h1[idx2(i, j, n)] = value;
            fcidump.h1[idx2(j, i, n)] = value; // hermitian
        } else {
            // 2-electron integral (ij|kl)

            std::cout << "transition: " << i << " " << j << " / " << k << " " << l << "|" << value << std::endl;

            // Exploit permutational symmetry
            // std::cout << idx4(j, i, k, l, n) << std::endl;

            fcidump.h2[idx4(i, j, k, l, n)] = value/2;
            fcidump.h2[idx4(j, i, k, l, n)] = value/2;

            fcidump.h2[idx4(i, j, l, k, n)] = value/2;
            fcidump.h2[idx4(j, i, l, k, n)] = value/2;

            fcidump.h2[idx4(k, l, i, j, n)] = value/2;
            fcidump.h2[idx4(l, k, i, j, n)] = value/2;

            fcidump.h2[idx4(k, l, j, i, n)] = value/2;
            fcidump.h2[idx4(l, k, j, i, n)] = value/2;
        }
    }

    return fcidump;
}

WFN read_determinants(const std::string& filename) {
    WFN wfn;

    std::ifstream file(filename, std::ios::binary);
    if (!file) {
        throw std::runtime_error("Cannot open dets file");
    }

    int32_t n_dets = 0;
    int32_t det_size = 0;

    // Read header
    file.read(reinterpret_cast<char*>(&n_dets), sizeof(int32_t));
    file.read(reinterpret_cast<char*>(&det_size), sizeof(int32_t));

    if (!file) {
        // std::cerr << "Error reading header\n";
        throw std::runtime_error("Error reading header");
    }

    wfn.dets.reserve(n_dets);
    wfn.norb = det_size;

    for (int i = 0; i < n_dets; ++i) {
        double coeff;
        file.read(reinterpret_cast<char*>(&coeff), sizeof(double));

        std::string occ(det_size, '\0');
        file.read(&occ[0], det_size);

        if (!file) {
            std::cerr << "Error reading determinant " << i << "\n";
            //throw std::runtime_error("Error reading header");
        }

        wfn.dets.push_back({coeff, occ});
    }
    return wfn;
}
