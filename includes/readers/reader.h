#ifndef READER_H
#define READER_H

#include "../xml/XMLreader.h"               // For reading XML files.
#include "../physics/dataStructures.h"      // For putting data thats read in into the proper data structures.
#include "readNasaGlenn.h"                  // For reading Nasa Glenn coefficients.


// This functions is for creating lines of "-" or "=" or anything else.
static void hr(char ch='-', int w=100) {
    for (int i = 0; i < w; i++) 
        std::cout << ch;
    std::cout << "\n";
}

// Trimmer
static std::string trim_one_line(std::string s) {
    // collapse whitespace/newlines for equation printing
    for (auto& c : s) if (c == '\n' || c == '\r' || c == '\t') c = ' ';
    // squeeze multiple spaces
    std::string out;
    out.reserve(s.size());
    bool prev_space = false;
    for (char c : s) {
        bool is_space = (c == ' ');
        if (is_space) {
            if (!prev_space) out.push_back(' ');
        } else {
            out.push_back(c);
        }
        prev_space = is_space;
    }
    // trim ends
    while (!out.empty() && out.front()==' ') out.erase(out.begin());
    while (!out.empty() && out.back() ==' ') out.pop_back();
    return out;
}

// For checking that everything reads in properly.
void print_reaction_set_pretty(const ReactionSet& RS, const Thermo& thermo) {

    constexpr int W = 150;           // overall width
    constexpr int col_sp = 12;       // species name column width
    constexpr int col_val = 10;      // numeric column width

    // Print header
    std::cout << "\n";
    hr('=', W);
    std::cout << "CHEMISTRY SUMMARY\n";
    hr('=', W);
    std::cout << "Species: " << RS.NS
              << " | Reactions: " << RS.NR
              << " | Molecules: " << RS.NMOL
              << "\n\n";

    // Print species table    
    std::cout << "Species (name, MW, theta_v, hf):\n";
    hr('-', W);
    for (int i = 0; i < RS.NS; ++i) {
        std::cout << "  " << std::left << std::setw(5) << i
                    << std::left << std::setw(6) << RS.names[i]
                    << "MW [kg/mol] = " << std::right << std::setw(5) << std::fixed << std::setprecision(6)
                    << RS.MWs[i]
                    << "  theta_v [K] = " << std::right << std::setw(10) << std::fixed << std::setprecision(4)
                    << RS.theta_vs[i]
                    << "  ef [J/kg] = " << std::right << std::setw(11) << std::fixed << std::scientific << std::setprecision(4)
                    << RS.efs[i]
                    << "  rdof = " << std::right << std::setw(3) << std::fixed << std::scientific << std::setprecision(4)
                    << RS.rot_dof[i]
                    << "  cv_tr = " << std::right << std::setw(4) << std::fixed << std::scientific << std::setprecision(4)
                    << RS.cv_trs[i]
                    << "  q = " << std::right << std::setw(3) << std::fixed << std::setprecision(4)
                    << thermo.q[i] << "\n";
    }

    hr('-', W);
    if (RS.Te_check) {
        std::cout << "Backward rate Te dependancy is true." << std::endl;
    } else {
        std::cout << "Backward rate Te dependancy is false." << std::endl;
    }
    std::cout << "\n";

    hr('-', W);
    std::cout << "Polyatomic molecules: ";
    for (auto i : RS.patoms)
        std::cout << RS.names[i] << " ";
    std::cout << "\n";

    hr('=', W);
    std::cout << "Relaxation parameters:\n";

    std::cout << "\n";
    std::cout << "A_sr";
    std::cout << "\n";
    hr('-', W);

    for (auto i : RS.patoms) {

        std::cout << "  " << std::left << std::setw(5) << "Molecule: "
                    << std::left << std::setw(6) << RS.names[i] << "\t";

        for (int j = 0; j < RS.NS; ++j) {
            std::cout << "Collider: " << RS.names[j] << std::right << std::fixed << std::setprecision(2) << " = " << RS.Asr[i][j] << "\t";
        }
        std::cout << "\n";
    }

    std::cout << "\n";
    std::cout << "B_sr";
    std::cout << "\n";
    hr('-', W);

    for (auto i : RS.patoms) {

        std::cout << "  " << std::left << std::setw(5) << "Molecule: "
                    << std::left << std::setw(6) << RS.names[i] << "\t";

        for (int j = 0; j < RS.NS; ++j) {
            std::cout << "Collider: " << RS.names[j] << std::right << std::fixed << std::setprecision(4) << " = " << RS.Bsr[i][j] << "\t";
        }
        std::cout << "\n";
    }

    hr('-', W);
    std::cout << "\n";

    // Print Glenn coefficients
    for (int i = 0; i < RS.NS; ++i) {

        std::cout << RS.names[i] << "\n";

        int j = 0;
        for (const auto& g : thermo.glenn[i]) {
            std::cout << std::setw(18) << std::setprecision(9) << std::scientific << g << "\t";

            if ((j + 1) % 9 == 0)
                std::cout << "\n";
            j++;
        }
        std::cout << std::endl;
    }  

    // Print reactions
    for (const auto& r : RS.reactions) {

        // Header
        hr('=', W);
        std::cout << "Reaction " << r.id << "\n";
        hr('-', W);

        // Equation (single-line)
        std::cout << "Equation: " << trim_one_line(r.equation) << "\n\n";

        // Species in reaction
        std::cout << "Reactants: ";
        for (const auto& i : r.sp_idx[0]) {
            std::cout << RS.names[i] << " ";
        }

        std::cout << "\n\nProducts: ";
        for (const auto& i : r.sp_idx[1]) {
            std::cout << RS.names[i] << " ";
        }
        std::cout << "\n\n";

        // Rate & equilibrium scalars
        std::cout << "Rate model parameters:\n";
        std::cout << "  C  = " << std::scientific << std::setprecision(6) << r.C
                  << "   Txf = " << std::setprecision(2) << r.txf
                  << "   Txb = " << std::setprecision(2) << r.txb
                  << "   Tef = " << std::setprecision(2) << r.tef
                  << "   Teb = " << std::setprecision(2) << r.teb
                  << "   Ea = " << std::fixed << std::setprecision(3) << r.Ea
                  << "   N = " << std::setprecision(6) << r.N
                  << "\n";

        // Stoichiometry table
        std::cout << std::endl << "Stoichiometry (nu_f reactants, nu_b products, nu_tot):\n";
        hr('-', W);

        // table header
        std::cout << std::left
                  << std::setw(6) << "idx"
                  << std::setw(col_sp) << "species"
                  << std::right
                  << std::setw(col_val) << "nu_f"
                  << std::setw(col_val) << "nu_b"
                  << std::setw(col_val) << "nu_tot";

        if (r.third_body) {
            std::cout << std::setw(col_val+4) << "eff";
        }
        std::cout << "\n";
        hr('-', W);

        // rows
        for (int i = 0; i < RS.NS; ++i) {

            std::cout << std::left
                      << std::setw(6) << i
                      << std::setw(col_sp) << RS.names[i]
                      << std::right
                      << std::setw(col_val) << r.nus_f[i]
                      << std::setw(col_val) << r.nus_b[i]
                      << std::setw(col_val) << r.sp_nu_tot[i];;

            if (r.third_body) {
                // guard: efficiencies should be sized to n_species
                double eff = (i < (int)r.efficiencies.size()) ? r.efficiencies[i] : 1.0;
                std::cout << std::setw(col_val+4) << std::fixed << std::setprecision(3) << eff;
            }

            std::cout << "\n";
        }

        hr('-', W);
        std::cout << "nu_m = " << r.nu_m << std::endl;
        std::cout << "\n";
    }

    hr('=', W);
    std::cout << "End of chemistry summary.\n";
    hr('=', W);
    std::cout << std::flush;
}

// Opens species-data.xml to read in species specific information.
void read_species_data(std::string& filename, ReactionSet& RS) {

    try{
        std::string xml = read_file(filename);
        xmlNode root = parse_document(xml);

        // --------------------- Find root name -----------------------
        if (root.name != "species_data")
            throw std::runtime_error("-- Expected <species_data> root");

        // ---------------------- Find version ------------------------
        std::string version = require_attr(root, "version");
        std::cout << "-- Species data version = " << version << "\n";

        // ---- Holder variables ----
        double mw, theta_v, vibc1, Rs, ef;
        bool inlist;
        int rdof;
        std::string name;
        
        RS.NS = RS.names.size(); // Set number of species

        // ----------------- Enter <species> blocks --------------------
        for (const auto& ch : root.children) {

            if (ch.name != "species")
                continue;
                
            name = require_child(ch, "name").text;
            inlist = false;

            int idx;
            for (int i = 0; i < RS.NS; i++) {
                if (name == RS.names[i]) {
                    inlist = true;
                    idx = i;
                }                    
            }

            if (!inlist)
                continue;

            mw = to_double(require_child(ch, "MW").text);           // Molecular weight
            vibc1 = to_double(require_child(ch, "vibc1").text);     // Vibrational constant
            ef = to_double(require_child(ch, "hf").text);
            rdof = to_int(require_child(ch, "rdof").text);          // Rotational degrees of freedom

            if (rdof > 0) {
                theta_v = vibc1 * planck * light_speed / boltzmann * 100.0; // convert to K
            }
            else {
                theta_v = 0.0;
            }

            Rs = ugconn / mw;

            // Add to species list
            RS.MWs[idx] = mw;
            RS.theta_vs[idx] = theta_v;
            RS.Rs[idx] = Rs;
            RS.efs[idx] = ef;
            RS.rot_dof[idx] = rdof;
            RS.cv_trs[idx] = (1.5 + static_cast<double>(rdof)) * Rs;
        }

    }
    catch (const std::exception& e) {
        throw std::runtime_error("Error reading species file '" + filename + "': " + e.what());
    }
}


// Opens species-data.xml to read in species specific information.
void read_relaxation_data(std::string& filename, 
                          ReactionSet& RS) {


    try{
        std::string xml = read_file(filename);
        xmlNode root = parse_document(xml);

        // ---------------------- Find root name -------------------------
        if (root.name != "relaxation_data")
            throw std::runtime_error("-- Expected <relaxation_data> root");

        // ---------------------- Find version ---------------------------
        std::string version = require_attr(root, "version");
        std::cout << "-- Relaxation data version = " << version << "\n";

        RS.Asr = std::vector<std::vector<double>>(RS.NS, std::vector<double>(RS.NS, 0.0));
        RS.Bsr = std::vector<std::vector<double>>(RS.NS, std::vector<double>(RS.NS, 0.0));
        int mol_idx;

        //----------- Enter <relaxation> blocks for species 's' -----------
        for (auto r : root.children) {

            if (r.name != "relaxation")
                continue;

            std::string sp_name = require_child(r, "s").text;
            bool inlist = false;
            for (int i = 0; i < RS.NS; ++i) {
                if (RS.names[i] == sp_name) {
                    inlist = true;
                    mol_idx = i;
                    break;
                }
            }

            if (!inlist)
                continue;

            // --------------- Read colliders 'r' Asr and Bsr ----------------
            for (auto c : r.children) {

                if (c.name != "collider")
                    continue;

                std::string r_name = require_child(c, "r").text;
                double A = to_double(require_child(c, "A").text);
                double B = to_double(require_child(c, "B").text);

                // find collider index
                for (int i = 0; i < RS.NS; ++i) {
                    if (RS.names[i] == r_name) {
                        RS.Asr[mol_idx][i] = A;
                        RS.Bsr[mol_idx][i] = B;
                        break;
                    }
                }
            }
        }
    }
    catch (const std::exception& e) {
        throw std::runtime_error("Error reading species file '" + filename + "': " + e.what());
    }
}



// Only function that needs to be called for reading in properties.
void read_chemistry(std::string& rates_file, 
                    std::string& species_data_file, 
                    std::string& relaxation_data_file,
                    ReactionSet& RS,
                    Thermo& thermo) {

    try {
        std::string xml = read_file(rates_file);
        xmlNode root = parse_document(xml);

        // ---------------- Find root name and file version ----------------
        if (root.name != "chemistry")
            throw std::runtime_error("-- Expected <chemistry> root");

        std::string version = require_attr(root, "version");
        std::cout << "-- Chemistry version = " << version << "\n";

        // ---------------- Enter <species> section ------------------------
        const xmlNode& species = require_child(root, "species");

        // ---------------- Enter <num_species> section --------------------
        const xmlNode& nsp = require_child(species, "num_species");
        RS.NS = to_int(nsp.text);

        RS.MWs = std::vector<double>(RS.NS, 0.0);
        RS.Rs = std::vector<double>(RS.NS, 0.0);
        RS.efs = std::vector<double>(RS.NS, 0.0);
        RS.theta_vs = std::vector<double>(RS.NS, 0.0);
        RS.cv_trs = std::vector<double>(RS.NS, 0.0);
        RS.rot_dof = std::vector<int>(RS.NS, 0.0);

        // ---------------- Allocate NASA data vectors ---------------------
        thermo.H0_RT = std::vector<double>(RS.NS);
        thermo.U0_RT = std::vector<double>(RS.NS);
        thermo.S0_R = std::vector<double>(RS.NS);
        thermo.mu0_RT = std::vector<double>(RS.NS);
        thermo.CP0_R = std::vector<double>(RS.NS);
        thermo.glenn = std::vector<std::vector<double>>(RS.NS, std::vector<double>(27));  
        thermo.q = std::vector<int>(RS.NS);

        // ------------------- Enter <species_names> -----------------------
        const xmlNode& species_names = require_child(species, "species_names");

        // ------------------- Get each species name -----------------------
        for (const auto& spnames : species_names.children) {
            if (spnames.name != "sp")
                continue;

            std::string name = require_attr(spnames, "name");
            RS.names.push_back(name);             
        }   



        // --------------------- Read in species data  ----------------------
        read_species_data(species_data_file, RS);
        std::cout << "-- Species data read in." << std::endl;

        // -------------- Find polyatom count and set indices ------------
        RS.NMOL = 0;
        for (int i = 0; i < RS.NS; ++i) {
            if (RS.rot_dof[i] >= 1) {
                RS.NMOL++;
                RS.patoms.push_back(i);
            }
        }

        // -------------------- Read in relaxation data ---------------------
        read_relaxation_data(relaxation_data_file, RS);
        std::cout << "-- Relaxation data read in." << std::endl;

        // ----------------- Read in Nasa Glenn coefficients ----------------
        read_species_Glenn(RS, thermo); 
        std::cout << "-- Lewis data read in." << std::endl;

        // ----------------- Enter <reactions> section ----------------------
        const xmlNode& rxns = require_child(root, "reactions");

        // ------------------ Read number of reactions ----------------------
        const xmlNode& num = require_child(rxns, "num_reactions");
        RS.NR = to_int(num.text);
        RS.Te_check = false;

        // ---------------- Loop through <reaction> blocks ------------------
        for (const auto& rnode : rxns.children) {

            if (rnode.name != "reaction")
                continue;

            // ----- Create a reaction struct and allocate vectors -----
            Reaction R; 
            R.sp_idx.resize(2);
            R.sp_nu_tot = std::vector<int>(RS.NS, 0);
            R.nus_f = std::vector<int>(RS.NS, 0);
            R.nus_b = std::vector<int>(RS.NS, 0);
            
            // ----- Read in reaction id, ionization, equation -----
            R.id = to_int(require_attr(rnode, "id"));
            R.ionized = to_bool(require_attr(rnode, "ionized"));
            R.equation = require_child(rnode, "equation").text;

            // ------ Read in reactants and stoichiometry ------
            const xmlNode& reactants = require_child(rnode, "reactants");
            for (auto& sp : reactants.children) {
                if (sp.name != "sp")
                    continue;

                std::string name;
                double nu;

                name = require_attr(sp, "name");
                nu = to_int(require_attr(sp, "nu"));

                for (int i = 0; i < RS.NS; ++i) {
                    if (RS.names[i] == name) {
                        R.sp_idx[0].push_back(i);
                        R.nus_f[i] = nu;
                        break;
                    }
                }
            }

            // -------- Read in products and stoichiometry ---------
            const xmlNode& products = require_child(rnode, "products");
            for (auto& sp : products.children) {
                if (sp.name != "sp")
                    continue;

                std::string name;
                int nu;

                name = require_attr(sp, "name");
                nu = to_int(require_attr(sp, "nu"));

                for (int i = 0; i < RS.NS; ++i) {
                    if (RS.names[i] == name) {
                        R.sp_idx[1].push_back(i);
                        R.nus_b[i] = nu;
                        break;
                    }
                }
            }

            // ------- Compute nu_m for the reaction ---------
            R.nu_m = 0;
            for (int i = 0; i < RS.NS; ++i) {
                R.sp_nu_tot[i] = R.nus_b[i] - R.nus_f[i];
                R.nu_m += R.sp_nu_tot[i];
            }

            // ---- Read in forward rate coefficient data ----
            const xmlNode& rate = require_child(rnode, "rate");
            const xmlNode& Cnode = require_child(rate, "C");
            std::string C_units = require_attr(Cnode, "units");
            if (C_units != "cm^3/(mol-sec)")
                throw std::runtime_error("Invalid units for C: " + C_units);
            R.C  = to_double(Cnode.text) * 1e-6; // convert to m^3/(mol-sec)
            
            // ----- Rate controlling temp coefficients -----
            R.txf = to_double(require_child(rate, "txf").text);
            R.txb = to_double(require_child(rate, "txb").text); 
            R.tef = to_double(require_child(rate, "tef").text); 
            R.teb = to_double(require_child(rate, "teb").text); 

            if (R.teb > 0.0) {
                RS.Te_check = true;
            }

            R.N  = to_double(require_child(rate, "N").text);
            R.Ea = to_double(require_child(rate, "Ea").text);

            // ----- Read in third body reaction efficiencies if possible -----      
            R.efficiencies = std::vector<double>(RS.NS);
            if (const xmlNode* third = rnode.child("third-body")) {

                for (const auto& e : third->children) {
                    if (e.name != "eff")
                        continue;

                    std::string sp = require_attr(e, "sp");
                    double val = to_double(require_attr(e, "efficiency"));

                    for (int i = 0; i < RS.NS; ++i) {
                        if (RS.names[i] == sp) {
                            R.efficiencies[i] = val;
                        }
                    }
                }

                R.third_body = true;
            } else {
                // no third-body block → bimolecular reaction
                R.third_body = false;
            }
            RS.reactions.push_back(std::move(R));
        }
        std::cout << "-- Reading in of chemistry completed.\n";
    }
    catch (const std::exception& e) {
        std::cerr << "Parse error: " << e.what() << "\n";
    }
}

#endif