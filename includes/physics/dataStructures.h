#ifndef DATASTRUCTURES_H
#define DATASTRUCTURES_H

#include "../common/common.h"

struct Reaction{
    bool third_body;                        // Third-body reaction boolean
    bool ionized;                           // Ionized reaction boolean  (currently unused)

    double C;                               // Leading Ahrrenius coefficient
    double Ea;                              // Activation energy
    double N;                               // Temperature exponent

    std::vector<std::vector<int>> sp_idx;   // 2D array. Index 0 is forward, idx 1 is backward. Tells what species is in a reaction
    std::vector<int> sp_nu_tot;             // (nu_b - nu_f) for each species in a reaction.
    int nu_m;                               // sum over sp_nu_tot

    int id;                                 // Reaction ID
    std::string equation;                   // Reaction Equation 
    std::vector<double> efficiencies;       // Efficiencies for 3rd body

    double txf;                             // Forward temperature exponent modifier
    double txb;                             // Backward temperature exponent modifier
    double tef;                             // Forward electron temperature exponent modifier
    double teb;                             // Backward electron temperature exponent modifier

    std::vector<int> nus_f;                 // Total forward reaction stoichiometric set
    std::vector<int> nus_b;                 // Total backward reaction stoichiometric set 

    double F, B;
};

struct ReactionSet{
    std::vector<std::string> names;         // Vector of species names.
    std::vector<Reaction> reactions;        // Vector of reactions 
    std::vector<double> MWs;                // Molecular weights of species (kg/mol)
    std::vector<double> Rs;                 // Specific gas constants of species (J/[kg-K])
    std::vector<double> theta_vs;           // Characteristic vibrational temperatures of species (K)
    std::vector<double> efs;                // Energy of formation at Tref = 0K (J/[kg-K])
    std::vector<double> cv_trs;             // Translational-rotational Cv.
    std::vector<int> rot_dof;               // Rotational degrees of freedom.
    std::vector<int> patoms;                // Vector of indices of polyatomic molecules 

    std::vector<std::vector<double>> Asr, Bsr;

    int NR;                                 // Number of reactions
    int NS;                                 // Number of species
    int NMOL;                               // Number of molecular species
    bool Te_check;                          // Current elementary temperature check. 
};

struct Thermo {
    std::vector<double> H0_RT, S0_R, mu0_RT, CP0_R, U0_RT;  // NASA polynomial curve fit data
    std::vector<std::vector<double>> glenn;                 // NASA polynomial coefficients (NS x 27)
    std::vector<int> q;                                     // Charge of species    (currently unused)
};



#endif