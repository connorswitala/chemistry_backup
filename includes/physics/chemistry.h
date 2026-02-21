#ifndef CHEMISTRY_H
#define CHEMISTRY_H

#include "../readers/reader.h"
#include "dataStructures.h"

/**
 *      Functions:
 *      
 *      NASA_fits() - Use Lewis curve fits from thermo.inp to find thermodynamic values.
 * 
 *      backward_rates() - compute backward rate coefficients for each reaction.
 *      
 *      compute_rates() - compute chemical production rates for each species.
 */

inline void NASA_fits(Thermo& thermo,    // Input reaction set (to be modified in this function)
                      const double& T) { // Temperature

    // Get temperature range

    int N_G_COEF = 9;   // Number of coefficients in each temperature range.
    int T_flag;         // Index for separate temperatures

    // Find temperature zone.
    if      (T >= 200.0   && T <= 1000.0)   T_flag = 0;
    else if (T >  1000.0  && T <= 6000.0)   T_flag = 1;
    else if (T >  6000.0  && T <= 20000.0)  T_flag = 2;
    else {
        T_flag = -1;    // Will crash program if T is outside of curve fit range
        std::cout << "T = " << T << ", outside polynomial range\n";
    }


    // Produce Temperature terms
    std::array<double, 7> Ts;
    double Ti = 1/T;

    Ts[0] = Ti * Ti;  // 1 / T^2
    Ts[1] = Ti;  // 1 / T
    Ts[2] = log(T);     // ln(T)
    Ts[3] = T;          // T
    Ts[4] = Ts[3] * T;  // T^2
    Ts[5] = Ts[4] * T;  // T^3
    Ts[6] = Ts[5] * T;  // T^4

    // Loop over all species to compute curve-fit variables
    for (int j = 0; j < thermo.q.size(); ++j) {

        // Pointer to Lewis coefficients
        const auto& poly = thermo.glenn[j];
        const double* coeff = &poly.at(T_flag * N_G_COEF);

        // Standard state enthlapy
        thermo.H0_RT[j] = - coeff[0] * Ts[0]
                   + coeff[1] * Ts[1] * Ts[2]
                   + coeff[2]
                   + 0.5 * coeff[3] * Ts[3]
                   + coeff[4] * Ts[4] / 3.0
                   + 0.25 * coeff[5] * Ts[5]
                   + 0.2 * coeff[6] * Ts[6]
                   + coeff[7] * Ts[1];                  

        // Standard state entropy                   
        thermo.S0_R[j] = - 0.5 * coeff[0] * Ts[0]
                   - coeff[1] * Ts[1]
                   + coeff[2] * Ts[2]
                   + coeff[3] * Ts[3]
                   + 0.5 * coeff[4] * Ts[4]
                   + coeff[5] * Ts[5] / 3.0
                   + 0.25 * coeff[6] * Ts[6]
                   + coeff[8];

        // Standard state chemical potential
        thermo.mu0_RT[j] = thermo.H0_RT[j] - thermo.S0_R[j];

        // Currently unused:

        // Standard state specific heat
        // thermo.CP0_R[j] = coeff[0] * Ts[0]
        //              + coeff[1] * Ts[1]
        //              + coeff[2]
        //              + coeff[3] * Ts[3]
        //              + coeff[4] * Ts[4]
        //              + coeff[5] * Ts[5]
        //              + coeff[6] * Ts[6];

        // Standard state internal energy
        // thermo.U0_RT[j] = thermo.H0_RT[j] - 1.0;
    }
}


inline void backward_rates_explicit(double* Kb,              // Vector of backward rate coefficients
                           const ReactionSet& RS,    // Inputs reaction set
                           Thermo& thermo,           // Lewis Thermo
                           const std::vector<double>& Ts) {       // Temperatures

    double sum, T, kf;
    NASA_fits(thermo, Ts[0]);   // Update NASA polynomial fits using T_tr (most reactions use this for backward rates)

    // Loop over reactions
    for (auto r : RS.reactions) {

        // If r.teb > 0.0, then Te is used to calculate backward rate. Skip for now.
        if (r.teb != 0.0)
            continue;

        sum = 0.0;
        kf = r.C * pow(Ts[0], r.N) * exp(-r.Ea / Ts[0]); // Base backward reaction coefficient - kb = m^3/[mol-sec]

        for (int i = 0; i < RS.NS; ++i) {           
            sum += r.sp_nu_tot[i] * thermo.mu0_RT[i];
        }

        Kb[r.id] = kf / (pow(BAR / (ugconn * Ts[0]), r.nu_m) * exp(-sum));
    }

    // If Te_check = true, then we know that some number of reactions need Te to compute kb. 
    // Loop over those reactions here.

    if (RS.Te_check) {

        NASA_fits(thermo, Ts[2]); // Recompute Nasa fits with Te

        for (auto r : RS.reactions) {

            // If r.teb = 0.0, we already computed above.
            if (r.teb == 0.0)
                continue;

            sum = 0.0;

            for (int i = 0; i < RS.NS; ++i) {           
                sum += r.sp_nu_tot[i] * thermo.mu0_RT[i];
            }

            Kb[r.id] = kf / (pow(BAR / (ugconn * Ts[2]), r.nu_m) * exp(-sum));  
        }
    }    
}

inline void backward_rates_implicit(double* Kb,              // Vector of backward rate coefficients
                           double* nuH0,
                           const ReactionSet& RS,    // Inputs reaction set
                           Thermo& thermo,           // Lewis Thermo
                           const std::vector<double>& Ts) {       // Temperatures

    double sum, T, kf;
    NASA_fits(thermo, Ts[0]);   // Update NASA polynomial fits using T_tr (most reactions use this for backward rates)

    // Loop over reactions
    for (auto r : RS.reactions) {

        // If r.teb > 0.0, then Te is used to calculate backward rate. Skip for now.
        if (r.teb != 0.0)
            continue;

        nuH0[r.id] = 0.0;
        sum = 0.0;
        kf = r.C * pow(Ts[0], r.N) * exp(-r.Ea / Ts[0]); // Base backward reaction coefficient - kb = m^3/[mol-sec]

        for (int i = 0; i < RS.NS; ++i) {           
            sum += r.sp_nu_tot[i] * thermo.mu0_RT[i];
            nuH0[r.id] += r.sp_nu_tot[i] * thermo.H0_RT[i];
        }

        Kb[r.id] = kf / (pow(BAR / (ugconn * Ts[0]), r.nu_m) * exp(-sum));
    }

    // If Te_check = true, then we know that some number of reactions need Te to compute kb. 
    // Loop over those reactions here.

    if (RS.Te_check) {

        NASA_fits(thermo, Ts[2]); // Recompute Nasa fits with Te

        for (auto r : RS.reactions) {

            // If r.teb = 0.0, we already computed above.
            if (r.teb == 0.0)
                continue;

            sum = 0.0;
            nuH0[r.id] = 0.0;

            for (int i = 0; i < RS.NS; ++i) {           
                sum += r.sp_nu_tot[i] * thermo.mu0_RT[i];
                nuH0[r.id] += r.sp_nu_tot[i] * thermo.H0_RT[i];
            }

            Kb[r.id] = kf / (pow(BAR / (ugconn * Ts[2]), r.nu_m) * exp(-sum));  
        }
    }    
}


inline void compute_rates(double* S,        // Source term array (to be modified in this function)
    ReactionSet& RS,                        // Reaction set
    Thermo& thermo,                         // Nasa thermo data
    const double* rho_s,                    // Species densities
    const std::vector<double> Ts,           // Temperatures
    const double& P) {                      // Pressure in Pascals

    std::vector<double> C(RS.NS);           // Molar concentration array (one for each species)
    std::vector<double> kbs(RS.NR);         // Backward rate coefficient array (one for each reaction)
    std::vector<std::vector<double>> dXdt(RS.NR, std::vector<double>(RS.NS, 0.0));
    double kf, R, f, b, nu, Tfa, M_eff;     // Math variables

    // Compute concentrations
    for (int i = 0; i < RS.NS; ++i) 
        C[i] = rho_s[i] / RS.MWs[i]; // mol/m^3        

    // Calculate equilibrium constants for every reaction.
    backward_rates_explicit(kbs.data(), RS, thermo, Ts);   

    // Calculate rates from each reaction.
    for (auto& r : RS.reactions) {

        Tfa = pow(Ts[0], r.txf) * pow(Ts[1], (1.0 - r.txf));    // Forward rate-controlling temperature
        kf = r.C * pow(Tfa, r.N) * exp(-r.Ea/Tfa);              // Base forward reaction coefficient - k_f = m^3/[mol-sec]

        f = 1.0;     // Forward part of reaction
        b = 1.0;     // Backward part of reaction

        // Compute forward part. 
        // Loop over species only in forward reaction.
        for (auto i : r.sp_idx[0]) {
            nu = r.nus_f[i];
            if (nu == 0)
                continue;
            f *= pow(C[i], nu);
        }

        // Compute backward part.
        // Loop over species only in backward reaction.
        for (auto i : r.sp_idx[1]) {
            nu = r.nus_b[i];
            if (nu == 0)
                continue;
            b *= pow(C[i], nu);
        }

        // Compute reaction rate depending on reaction type (third body uses efficiencies)
        if (r.third_body) {

            M_eff = 0.0;
            for (int i = 0; i < RS.NS; ++i) {
                M_eff += C[i] * r.efficiencies[i];
            }

            R = M_eff * (kf * f - kbs[r.id] * b );
        }
        else {
            R = kf * f - kbs[r.id] * b; // mol/[m^3 - sec] - check units
        }    

        // Compute dXdt 
        for (auto i : r.sp_idx[0]) 
            dXdt[r.id][i] = r.sp_nu_tot[i] * R; // mol/[m^3-sec]

        for (auto i : r.sp_idx[1])
            dXdt[r.id][i] = r.sp_nu_tot[i] * R;
        
    }

    // Add contributions from each reaction for total rate w_i
    for (int i = 0; i < RS.NS; ++i) {
        S[i] = 0.0;
        for (auto& r : RS.reactions) {
            S[i] += RS.MWs[i] * dXdt[r.id][i];
        }
    }
}


#endif