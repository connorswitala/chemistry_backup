#ifndef COMMONPHYSICS_H
#define COMMONPHYSICS_H

#include "commonConstants.h"


void compute_mass_fractions(std::vector<double>& Ys,
                       std::vector<double>& rhos,
                       double& rho_mix,
                       int& NS) {

    for (int i = 0; i < NS; ++i)
        Ys[i] = rhos[i] / rho_mix;
}    

void mass_to_mole_frac(double* X,           // Mass fractions to be altered
                       const double* Y,     // Mole fractions input
                       const double* MW,    // Molecular weights 
                       const int& NS) {      // Number of species

    double denom = 0.0;
    for (int i = 0; i < NS; ++i) 
        denom += Y[i] / MW[i];    

    for (int i = 0; i < NS; ++i) 
        X[i] = (Y[i] / MW[i]) / denom;    
}

void mixture_gas_constant(double& R_mix,        // Mixture gas constant to be altered
                          const double* Y,      // Mass fractions input
                          const double* MW,     // Molecular weights
                          const int& NS) {      // Number of species

    R_mix = 0.0;
    for (int i = 0; i < NS; ++i) 
        R_mix += Y[i] * (ugconn / MW[i]);
    
}

void mole_to_mass_frac(double* Y,           // Mass fractions to be altered
                       const double* X,     // Mole fractions input
                       const double* MW,    // Molecular weights
                       const int& NS) {     // Number of species

    double denom = 0.0;
    for (int i = 0; i < NS; ++i) 
        denom += X[i] * MW[i];
    

    for (int i = 0; i < NS; ++i) 
        Y[i] = (X[i] * MW[i]) / denom;    
}

void total_density(double& rho_tot,         // Total density to be altered
                   const double* rho_s,
                   const int& NS) {     // Mass fractions input

    rho_tot = 0.0;
    for (int i = 0; i < NS; ++i) 
        rho_tot += rho_s[i];

}

void compute_pressure(double& p,            // Pressure to be altered
                      const double& rho,    // Density
                      const double& R_mix,  // Mixture gas constant
                      const double& T) {    // Temperature 

    p = rho * R_mix * T;
}

void compute_cvs(double& cv_mix,            // Mixture Cv
                 const std::vector<double>& Ys,          // Mass fractions
                 const double* cv_trs,      // Translational-Rotational Cvs (constant always)
                 const int NS               // Number of species
                ) {

    cv_mix = 0.0;

    for (int i = 0; i < NS; ++i) {        
        cv_mix += Ys[i] * cv_trs[i]; 
    }
}

void mixture_MW(double& MW_mix,
                const double* Xs,
                const double* MWs,
                const int NS) {

                    MW_mix = 0.0;

                    for (int i = 0; i < NS; ++i) 
                        MW_mix += Xs[i] * MWs[i];
                }


void unpack_U(std::vector<double>& U,
              std::vector<double>& MWs,
              std::vector<double>& rho_s,
              double& rho_mix,
              std::vector<double>& vels,
              double& Ev,
              double& E,
              std::vector<double>& Ys,
              std::vector<double>& Xs,
              double& MW_mix,
              double& R_mix,
              int& NS,
              int& NMOM) {

    // Calculate mixture density
    rho_mix = 0.0;                
    for (int i = 0; i < NS; ++i) {
        rho_s[i] = U[i];
        rho_mix += rho_s[i];
    }
    
    // Calculate velocities
    for (int i = 0; i < NMOM; ++i) 
        vels[i] = U[NS + i] / rho_mix;

    Ev = U[NS + NMOM];
    E = U[NS + NMOM + 1];


    compute_mass_fractions(Ys, rho_s, rho_mix, NS);
    mixture_gas_constant(R_mix, Ys.data(), MWs.data(), NS);
    mass_to_mole_frac(Xs.data(), Ys.data(), MWs.data(), NS);
    mixture_MW(MW_mix, Xs.data(), MWs.data(), NS);
}

void pack_U(std::vector<double>& U,
              std::vector<double>& rho_s,
              double& rho_mix,
              std::vector<double>& vels,
              double& Ev,
              double& E,
              int& NS,
              int& NMOM) {

    // Calculate mixture density
              
    for (int i = 0; i < NS; ++i) 
        U[i] = rho_s[i];
    

    for (int i = 0; i < NMOM; ++i) 
        U[NS + i] = rho_mix * vels[i];

    U[NS + NMOM] = Ev;
    U[NS + NMOM + 1] = E;
}

#endif