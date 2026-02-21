#ifndef READNASAGLENN_H
#define READNASAGLENN_H

#include "../common/common.h"
#include "../physics/dataStructures.h"
#include <cctype>
#include <regex>

/**
 *  This header file is used for reading in species data from the thermo.inp file. It contains the 9 coefficients
 *  for the NASA polynomials to compute nondimensionalized quantities for H0, S0, Cp0, S0, and mu0. It is used inside
 *  of the read_chemistry() function in ../readers/reader.h that is an all in one function for getting all data necessary
 *  for simulating thermochemical nonequilibrium flow.
 */
 

inline std::string trim(const std::string& s) {
    size_t first = 0;
    while (first < s.size() &&
           isspace(static_cast<unsigned char>(s[first]))) ++first;

    ssize_t last = s.size();
    while (last > first &&
           isspace(static_cast<unsigned char>(s[last - 1]))) --last;

    return s.substr(first, last - first);
}

inline double fortran_to_double(std::string s) {
    replace(s.begin(), s.end(), 'D', 'E');
    replace(s.begin(), s.end(), 'd', 'e');
    try {
        return stod(s);
    } catch (const std::invalid_argument&) {
        throw std::runtime_error("Cannot parse numeric value from field '" + s + "'");
    }
}

inline int compute_charge_from_name(const std::string& name) {
    int q = 0;
    for (char c : name) {
        if (c == '+') q++;
        else if (c == '-') q--;
    }
    return q;
}

inline std::vector<double> parse_poly_block(const std::string& line1, const std::string& line2, int max_coeffs) {
    std::string block = line1 + " " + line2;

    // Match Fortran-style reals like -7.453750000D+02 or 1.234567890E-01
    std::regex num_re(R"(([+-]?\d+\.\d+(?:[DdEe][+-]\d+)))");

    std::vector<double> coeffs;
    coeffs.reserve(max_coeffs);

    for (std::sregex_iterator it(block.begin(), block.end(), num_re),
                              end;
         it != end; ++it)
    {
        std::string s = (*it)[1].str();
        coeffs.push_back(fortran_to_double(s));
        if ((int)coeffs.size() >= max_coeffs)
            break;
    }

    if ((int)coeffs.size() != max_coeffs) {
        throw std::runtime_error(
            "Expected " + std::to_string(max_coeffs) +
            " polynomial coefficients, got " + std::to_string(coeffs.size()));
    }

    return coeffs;
}

inline void read_species_Glenn(ReactionSet& RS, Thermo& thermo) {

    std::string filename = "thermo.inp";

    std::ifstream fin;
    try {
        fin = openDataFile(filename);
    } catch (const std::exception& e) {
        std::cerr << "Parse error: " << e.what() << "\n";
    }

    for (int i = 0; i < RS.NS; ++i) {

        fin.clear();                 // clear EOF/fail flags
        fin.seekg(0, std::ios::beg); // go back to start of file

        thermo.q[i] = compute_charge_from_name(RS.names[i]);
        thermo.glenn[i].clear();
        std::string line;

        // ===== 1. Find species header line (e.g. "Ag-" or "e-") =====
        bool found = false;
        while (getline(fin, line)) {
            if (line.size() >= RS.names[i].size() &&
                line.compare(0, RS.names[i].size(), RS.names[i]) == 0 &&
                (line.size() == RS.names[i].size() ||
                isspace(static_cast<unsigned char>(line[RS.names[i].size()]))))
            {
                found = true;
                break;
            }
        }

        if (!found) {
            throw std::runtime_error("Species '" + RS.names[i] + "' not found in file.");
        }

        // ===== 2. Next line: MW and Hf(298) at the end =====
        if (!getline(fin, line)) {
            throw std::runtime_error("Unexpected EOF after species line for " + RS.names[i]);
        }

        // ===== 3. NASA-9 polynomials: 3 ranges × 9 coeffs =====
        const int NRANGES    = 3;
        const int NCOEFF_PER = 9;

        for (int r = 0; r < NRANGES; ++r) {
            // --- Line A: T_low, T_high, ..., href (last field) ---
            if (!std::getline(fin, line)) {
                throw std::runtime_error("Unexpected EOF reading T-range line for " + RS.names[i]);
            }

            // --- Lines B & C: 9 coeffs total (a1..a9) ---
            std::string lineB, lineC;
            if (!std::getline(fin, lineB)) {
                throw std::runtime_error("Unexpected EOF reading coeff line 1 for " + RS.names[i]);
            }
            if (!std::getline(fin, lineC)) {
                throw std::runtime_error("Unexpected EOF reading coeff line 2 for " + RS.names[i]);
            }

            std::vector<double> coeffs = parse_poly_block(lineB, lineC, NCOEFF_PER);

            thermo.glenn[i].insert(thermo.glenn[i].end(), coeffs.begin(), coeffs.end());
        }
    }
}

#endif