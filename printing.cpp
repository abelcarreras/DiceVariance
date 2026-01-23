//
// Created by Abel Carreras on 19/1/26.
//
# include "definitions.h"
# include <iostream>

void print_fcidump(FCIDUMP fcidump) {

    auto spin = [](int p) { return p % 2; };  // return spin from spinorbital number

    double coeff, coeff2;
    int nspin = fcidump.norb * 2;
    for (int i = 0; i < nspin; ++i)
        for (int a = 0; a < nspin; ++a) {
            // Slater-Condon rules
            if (spin(i) != spin(a)) continue;

            coeff = fcidump.h1[idx2(i/2, a/2, nspin/2)];
            if (abs(coeff) > 1e-5) std::cout << i << " / " << a <<
                " [ " << i/2 << " / " << a/2 <<  " ]" << " | " << coeff << std::endl;
        }

    for (int i = 0; i < nspin; ++i)
        for (int j = 0; j < nspin; ++j)
            for (int a = 0; a < nspin; ++a)
                for (int b = 0; b < nspin; ++b) {
                    // check operator algebra
                    // if (i == j || a == b) continue;

                    // Slater-Condon rules
                    bool direct = (spin(i) == spin(a)) && (spin(j) == spin(b));
                    bool exchange = (spin(i) == spin(b)) && (spin(j) == spin(a));
                    if (!exchange) continue;

                    coeff = fcidump.h2[idx4(i/2, j/2, a/2, b/2, nspin/2)];

                    if (abs(coeff) > 1e-5) std::cout << i << " " << j << " / " << a << " " << b <<
                        "  [ " << i/2 << " " << j/2 << " / " << a/2 << " " << b/2 << " | " << coeff << " "  << std::endl;

                }
}
