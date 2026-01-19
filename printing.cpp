//
// Created by Abel Carreras on 19/1/26.
//
# include "definitions.h"
# include <iostream>

void print_fcidump(FCIDUMP fcidump) {

    auto spin = [](int p) { return p % 2; };  // return spin from spinorbital number

    double coeff;
    int nspin = fcidump.norb * 2;
    for (int i = 0; i < nspin; ++i)
        for (int a = 0; a < nspin; ++a) {
            //if ((i - a) % 2 != 0) continue;

            // Slater-Condon rules
            if (spin(i) != spin(a)) continue;

            coeff = fcidump.h1[idx2(a/2, i/2, nspin/2)];
            if (abs(coeff) > 1e-5) std::cout << i << " " << a << " | " << coeff << std::endl;
        }


    for (int i = 0; i < nspin; ++i)
        for (int j = 0; j < nspin; ++j)
            for (int a = 0; a < nspin; ++a)
                for (int b = 0; b < nspin; ++b) {
                    // check spin symmetry
                    //if (((i + j) - (a + b)) % 2 != 0) continue;
                    //if (((i - a) % 2 != 0) && ((i - b) % 2 != 0) ) continue;

                    // Slater-Condon rules
                    bool direct = (spin(i) == spin(a)) && (spin(j) == spin(b));
                    bool exchange = (spin(i) == spin(b)) && (spin(j) == spin(a));

                    if (!(direct || exchange)) continue;

                    coeff = fcidump.h2[idx4(a/2, b/2, i/2, j/2, nspin/2)];
                    if (abs(coeff) > 1e-5) std::cout << i << " " << j << " " << a << " " << b << " | " << coeff << std::endl;
                }
}
