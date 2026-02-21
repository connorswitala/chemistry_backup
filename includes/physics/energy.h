#ifndef ENERGY_H
#define ENERGY_H

#include "dataStructures.h"
#include "../common/common.h"

/**
 *      Functions:
 * 
 *      Ev_sho() - form vibration energy using simple harmonic oscillator
 * 
 *      invert_Ev() - Find T_v from Ev. Only works with single species
 * 
 *      initialize_energy() - Initialize energy modes from RRSHO model at start of simulation.
 * 
 *      find_Ts() - Newton solver to compute T_tr, and T_vib from energies.
 * 
 *      MWP_relaxation() - Compute vibrational energy source term for T_tr - T_v relaxation
 * 
 *      CV_relaxation() - Compute vibrational energy source term for Chemical-Vibrational coupling * 
 *      
 */


void Ev_sho(double& Ev,                     // Vibrational energy [J/kg] (to be calculated)
            const double& Tv,               // Vibrational temperature [K]
            const double& rho_s,            // Density of species [kg/m^3]
            const double& R_s,              // Speciific gas constant [J/kg-K]
            const double& theta_v) {        // Characteristic vibrational temperature [K]

    Ev = rho_s * R_s * theta_v / (exp(theta_v / Tv) - 1.0);
}

void invert_Ev(double& Tv,                  // Vibrational temperature [K] (to be calculated)
            const double& Ev,               // Vibrational energy [J/kg]
            const double& rho_s,            // Partial densities [kg/m^3]
            const double& R_s,              // Speciific gas constant [J/kg-K]
            const double& theta_v) {        // Characteristic vibrational temperature [K]

    Tv = theta_v / (log(theta_v * R_s * rho_s / Ev + 1));
}

void initialize_energy(double& E_tot,           // Total energy [J/m^3] (to be calculated)
                       double& E_vib,           // Total vibration energy [J/m^3] (to be calculated)
                       double* vels,
                       double& rho,
                       const ReactionSet& RS,   // Reaction set
                       const double* rho_s,     // Partial densities [kg/m^3]
                       const std::vector<double>& Ts) {      // Temperatures [K]

    E_tot = 0.0;
    E_vib = 0.0;
    double ev;

    for (int i = 0; i < RS.NS; ++i) {

        // Add translational energy
        E_tot += rho_s[i] * ( RS.cv_trs[i] * Ts[0] + RS.efs[i]);
    }

    // Add vibrational energy if molecule
    for (auto j : RS.patoms) {
        Ev_sho(ev, Ts[1], rho_s[j], RS.Rs[j], RS.theta_vs[j]);
        E_tot += ev;
        E_vib += ev;
    }

    // Add kinetic energy
    for (int i = 0; i < 3; ++i)
        E_tot += 0.5 * rho * vels[i] * vels[i];
}

void find_Ts(std::vector<double>& Ts,                // Temperatures [K] (to be calculated)
             const ReactionSet& RS,     // Reaction Set
             const double E_total,      // Total energy [J/m^3]
             const double E_vib,        // Vibrational energy [J/m^3]
             const double* rho_s,       // Partial densities [kg/m^3]
             const double& rho_tot,
             const double* vels) {   // Total density [kg/m^3]

    double Tv = Ts[1]; // initial guess

    // Newton solver for Tv
    for (int iter = 0; iter < 50; ++iter) {

        double F = 0.0;   // function = 0
        double Fp = 0.0;  // derivative of function

        for (auto i : RS.patoms) {

            const double theta = RS.theta_vs[i];   // K
            const double Ri    = RS.Rs[i];         // J/(kg K)
            const double rhoi  = rho_s[i];

            double x = theta / Tv;

            // exp(x) can overflow if x is huge; clamp x

            double ex = std::exp(x);
            double denom = ex - 1.0;

            // e_v,i(T) = R_i * theta / (exp(theta/T)-1)
            double ev = Ri * theta / denom;               // J/kg
            F += rhoi * ev;                        // J/m^3

            // derivative: de_v/dT = R_i * theta^2 / T^2 * exp(x) / (exp(x)-1)^2
            double dev_dT = Ri * (theta * theta) / (Tv * Tv) * ex / (denom * denom);  // J/(kg K)
            Fp += rhoi * dev_dT;                      // J/(m^3 K)
        }

        F -= E_vib;

        // convergence on energy residual
        if (std::abs(F) < 1e-6) 
            break;

        Tv -= F / Fp;
    }

    Ts[1] = Tv;

    // ---- compute Ttr from Etr = E_total - E_vib - sum rho_i ef_i ----
    double Etr = E_total - E_vib;  // J/m^3

    for (int i = 0; i < RS.NS; ++i)
        Etr -= rho_s[i] * RS.efs[i];   // ef [J/kg]

    for (int i = 0; i < 3; ++i) 
        Etr -= 0.5 * rho_tot * vels[i] * vels[i];

    double sum_rho_cv = 0.0; // J/(m^3 K)
    for (int i = 0; i < RS.NS; ++i) {
        sum_rho_cv += rho_s[i] * RS.cv_trs[i];
    }

    double Ttr = Etr / sum_rho_cv;
    Ts[0] = Ttr;
}

void MWP_relaxation(double* S,                      // Source term (to be calculated)
                   ReactionSet& RS,                 // Reaction set
                   const std::vector<double>& Ts,                // Temperatures [K]
                   const double* rho_s,             // Partial densities [kg/m^3]
                   const std::vector<double>& Ys,   // Mass fractions
                   const std::vector<double>& Xs,   // Molar fractions
                   const double& R_mix,
                   const double& p_Pa) {             // Pressure [Pa]

    int NMOM = 3;
    S[RS.NS + NMOM] = 0.0;

    const double T  = Ts[0];                        // T_tr
    const double Tv = Ts[1];                        // T_v

    std::vector<double> tau_sr(RS.NS * RS.NS); // Vector of relaxation time for mmolecule-collider pairs.

    // Constants
    double C, sigma, p_atm, tau_p, n = 0.0;

    int idx; // Index
    int base;
    
    p_atm = p_Pa / 101325.0;
    n = p_Pa / (boltzmann * T);
    sigma = 3.0e-21 * 50000.0 * 50000.0 / (T * T); // collision cross section
    C = std::sqrt(8.0 * R_mix * T / pi); // mean thermal speed
    tau_p = 1.0 / (C * sigma * n);
	tau_p = 0.0;

    // Build pair relaxation times for molecular relaxers s with colliders r
    for (auto s : RS.patoms) {
        for (int r = 0; r < RS.NS; ++r) {

            idx = s * RS.NS + r;

            // MW relaxation
            tau_sr[idx] = (1.0 / p_atm) * std::exp(RS.Asr[s][r] * (std::pow(T, -1.0/3.0) - RS.Bsr[s][r]) - 18.42);

            // Parks correction
            tau_sr[idx] += tau_p;   
        }
    }

    double denom, num;

    // Mixture-averaged tau_v for each molecular species s
    for (auto s : RS.patoms) {

        // Helper function
        auto ev_sho = [&](double TT){
            double x = RS.theta_vs[s] / TT;
            return RS.Rs[s] * RS.theta_vs[s] / (std::exp(x) - 1.0); // J/kg
        };

        denom = 0.0;
        num = 0.0;

        // Loop over colliders
        for (int r = 0; r < RS.NS; ++r) {           
            idx = s * RS.NS + r;
            denom += Xs[r] / tau_sr[idx];
            num += Xs[r];
        }

        double tau_s = num / denom;

        const double ev   = ev_sho(Tv);
        const double eveq = ev_sho(T);

        S[RS.NS + NMOM] += rho_s[s] * (eveq - ev) / tau_s + S[s] * ev;
    }
}


#endif
