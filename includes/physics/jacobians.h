#ifndef JACOBIANS_H
#define JACOBIANS_H

#include "../common/common.h"
#include "dataStructures.h"
#include "chemistry.h"

void compute_source_jacobians(double* dSdU,                             // Source Jacobian (to changed)
                              const ReactionSet& RS, 
                              double* S,                                // Reaction Rates
                              const std::vector<double>& Ys,            // Mass fractions
                              const std::vector<double>& Xs,            // Molar fractions
                              const std::vector<double>& Ts,            // Temperatures
                              Thermo& thermo,                           // Nasa Lewis Thermo
                              const double& rho,                        // Mixture Density
                              const std::vector<double> rho_s,
                              const std::vector<double> vels,
                              const double& p,
                              const double& MW_mix,
                              const double& R_mix
                               ) {

    int NRHO = RS.NS;   // Number of mass equations
    int NMOM = 3;       // Number of momentum equations
    int NNRG = 2;       // Number of energy equations

    double T = Ts[0];
    double Tv = Ts[1];

    double udotu = vels[0] * vels[0] + vels[1] * vels[1] + vels[2] * vels[2]; //u^2 + v^2 + w^2

    int NEQ = NRHO + NMOM + NNRG;

    double common; // Used for a common value in a derivative.

    std::vector<std::vector<double>> dRdU(RS.NR, std::vector<double>(NEQ, 0.0)); // Jacobian of reaction wrt conserved variables.

    // -----------------------------------------------------------------------------------------------
    // ==================================== Compute mixture cv =======================================
    // -----------------------------------------------------------------------------------------------
    double cv_mix;
    compute_cvs(cv_mix, Ys, RS.cv_trs.data(), RS.NS);

    // -----------------------------------------------------------------------------------------------


    // -----------------------------------------------------------------------------------------------
    // ================================= Compute vibrational energies ================================
    // -----------------------------------------------------------------------------------------------
    std::vector<double> evs(RS.NS, 0.0);
    std::vector<double> evsS(RS.NS, 0.0);

    for (auto i : RS.patoms) {
        evs[i] = RS.Rs[i] * RS.theta_vs[i] / (exp(RS.theta_vs[i] / Tv) - 1.0);
        evsS[i] = RS.Rs[i] * RS.theta_vs[i] / (exp(RS.theta_vs[i] / T) - 1.0);
    }
    // -----------------------------------------------------------------------------------------------


    // -----------------------------------------------------------------------------------------------
    // ============================== Compute Temperature derivatives ================================
    // -----------------------------------------------------------------------------------------------
    std::vector<double> dTdU(NEQ, 0.0);
    common = 1.0 / (rho * cv_mix);

    // dT/d(rho_j)
    for (int i = 0; i < NRHO; ++i)
        dTdU[i] = common * (-RS.cv_trs[i] * T + 0.5 * udotu - RS.efs[i]);


    // dT/d(rho u_j)
    for (int i = 0; i < NMOM; ++i)
        dTdU[NRHO + i] = -vels[i] * common;

    dTdU[NRHO + NMOM] = -common;     // dT/d(Ev)
    dTdU[NRHO + NMOM + 1] = common;   // dT/dE
    // print_vector("dTdU", dTdU);
    // -----------------------------------------------------------------------------------------------


    // -----------------------------------------------------------------------------------------------
    // ============================== Compute e_vs derivatives wrt Tv ================================
    // -----------------------------------------------------------------------------------------------
    std::vector<double> devsdTv(RS.NS, 0.0);
    std::vector<double> devsSdTv(RS.NS, 0.0);

    for (auto i : RS.patoms) {
        double x1 = RS.theta_vs[i] / Tv;
        double x2 = RS.theta_vs[i] / T;

        devsdTv[i] = RS.Rs[i] * x1 * x1 * exp(x1) / ((exp(x1) - 1.0) * (exp(x1) - 1.0));
        devsSdTv[i] = RS.Rs[i] * x2 * x2 * exp(x2) / ((exp(x2) - 1.0) * (exp(x2) - 1.0));
    }
    // -----------------------------------------------------------------------------------------------


    // -----------------------------------------------------------------------------------------------
    // ================================ Compute Pressure derivatives =================================
    // -----------------------------------------------------------------------------------------------

    std::vector<double> dpdU(NEQ, 0.0);
    common = R_mix / cv_mix;

    // dp/d(rho_j)
    for (int i = 0; i < NRHO; ++i)
        dpdU[i] = (RS.Rs[i] - RS.cv_trs[i] * common) * T + common * (0.5 * udotu - RS.efs[i]);

    // dp/d(rho u_j)
    for (int i = 0; i < NMOM; ++i)
        dpdU[NRHO + i] = -vels[i] * common;

    dpdU[NRHO + NMOM] = -common; // dpd(Ev)
    dpdU[NRHO + NMOM + 1] = common; //
    // print_vector("dpdU", dpdU);
    // -----------------------------------------------------------------------------------------------


    // -----------------------------------------------------------------------------------------------
    // =================================== Compute Tv derivatives ====================================
    // -----------------------------------------------------------------------------------------------
    std::vector<double> dTvdU(NEQ);
    double sum = 0.0;

    for (int j = 0; j < NRHO; ++j)
        sum += rho_s[j] * devsdTv[j];

    // d(Tv) / d(rho_j)
    for (int i = 0; i < NRHO; ++i)
        dTvdU[i] = -evs[i] / sum;

    // d(Tv) / d(rho u_j)
    for (int i = 0; i < NMOM; ++i)
        dTvdU[NRHO + i] = 0.0;

    dTvdU[NRHO + NMOM] = 1.0 / sum; // d(Tv)/d(Ev)
    dTvdU[NRHO + NMOM + 1] = 0.0;   // d(Tv)/dE
    // -----------------------------------------------------------------------------------------------


    // Variables used in reaction rate Jacobians
    int idx;
    double F, B, Fc, Bc, kf, Tfa, Tba, M_eff, R, dkdT, dLdU, dMdU, q, dkfdt, dkbdt;
    std::vector<double> nuH0(RS.NR);
    std::vector<double> C(RS.NS), kbs(RS.NR);

    // Compute concentrations
    for (int i = 0; i < RS.NS; ++i)
        C[i] = rho_s[i] / RS.MWs[i]; // mol/m^3

    // Calculate equilibrium constants for every reaction.
    backward_rates_implicit(kbs.data(), nuH0.data(), RS, thermo, Ts);

    // ================================= Compute Reaction Jacobians =================================

    for (auto& r : RS.reactions) {

        // Rate-controlling temperatures
        q = r.txf;
        Tfa = pow(T, q) * pow(Tv, (1.0 - q));
        Tba = pow(T, r.txb) * pow(Tv, (1.0 - r.txb));

        // Base forward rate coefficient.
        kf = r.C * pow(Tfa, r.N) * exp(-r.Ea/Tfa);

        dkfdt = 1.0 / T * (r.N * q + r.Ea * q / Tfa);
        dkbdt = 1.0 / T * (r.N + r.Ea / T + r.nu_m - nuH0[r.id]);

        // Third-body dissociation specific derivatives
        if (r.third_body) {

            // Forward part of reaction
            idx = r.sp_idx[0][0];
            F = kf * pow(C[idx], r.nus_f[idx]);

            // Backward part of reaction
            idx = r.sp_idx[1][0];
            B = kbs[r.id] * pow(C[idx], r.nus_b[idx]);

            // Set efficiency to 0 for sum.
            M_eff = 0.0;

            // Find weighted efficiency.
            for (int j = 0; j < RS.NS; ++j)
                M_eff += C[j] * r.efficiencies[j];

            // Loop over every conserved variables and compute derivatives
            for (int i = 0; i < NEQ; ++i) {

                // d(M_eff) / dU = 0.0 unless U_j = rho_j
                dMdU = 0.0;

                // Constants from derivatives
                Fc = dkfdt * dTdU[i];
                Bc = dkbdt * dTdU[i];

                // Check to add certain terms if U_j = rho_j
                if (i < NRHO) {
                    Fc += r.nus_f[i] / rho_s[i];
                    Bc += r.nus_b[i] / rho_s[i];
                    dMdU = r.efficiencies[i] / RS.MWs[i];
                }

                dLdU =  F * Fc - B * Bc;

                // Final derivative
                dRdU[r.id][i] = dMdU * (F - B) + M_eff * dLdU;
            }
        }
        else { // All other derivatives

            F = kf;
            B = kbs[r.id];

            // Compute forward part.
            // Loop over species only in forward reaction.
            for (auto i : r.sp_idx[0]) 
                F *= pow(C[i], r.nus_f[i]);            

            // Compute backward part.
            // Loop over species only in backward reaction.
            for (auto i : r.sp_idx[1]) 
                B *= pow(C[i], r.nus_b[i]);
            

            // Compute derivative of reaction R wrt Uj
            for (int i = 0; i < NEQ; ++i) {

                // Constants from derivatives
                Fc = dkfdt * dTdU[i];
                Bc = dkbdt * dTdU[i];

                if (i < NRHO) {
                    Fc += r.nus_f[i] / rho_s[i];
                    Bc += r.nus_b[i] / rho_s[i];
                }

                dRdU[r.id][i] =  F * Fc - B * Bc;
            }
        }
    }

    // Find Jacobians for mass production.
    for (int j = 0; j < RS.NS; ++j) {
        for (int i = 0; i < NEQ; ++i) {
            idx = j * NEQ + i;
            dSdU[idx] = 0.0;

            for (int r = 0; r < RS.NR; ++r) {
                dSdU[idx] += RS.MWs[j] * RS.reactions[r].sp_nu_tot[j] * dRdU[r][i];
            }
        }
    }

    // // ================================================================================================
    // // ============================== Compute Energy Source term reactions ===========================
    // // ================================================================================================


    // // -------------- Compute Relaxation times --------------
    std::vector<double> tau_sr_mw(RS.NS * RS.NS, 0.0);  // Vector of relaxation time for molecule-collider pairs, MW only.
    std::vector<double> tau_sr(RS.NS * RS.NS, 0.0);     // Vector of relacation time for molecule-collider pairs, MW + Park
    std::vector<double> tau_s(RS.NS, 0.0);              // Molar averaged relaxation time for species s

    // Constants
    double c, sigma, n, tau_p;
    double p_atm = p / 101325.0;

    n = p / (boltzmann * T);                        // Number density
    sigma = 3.0e-21 * 50000.0 * 50000.0 / (T * T);  // collision cross section
    c = sqrt(8.0 * R_mix * T / pi);                 // mean thermal speed
    tau_p = 1.0 / (c * sigma * n); // Park's high temperature correction. Unless sigma is changed, this is constant.
    tau_p = 0.0;
    // Build pair relaxation times for molecular relaxers s with colliders r (tau_sr)
    for (auto s : RS.patoms) {

        for (int r = 0; r < RS.NS; ++r) {

            idx = s * RS.NS + r;

            // MW relaxation
            tau_sr_mw[idx] = 1.0 / p_atm * std::exp(RS.Asr[s][r] * (std::pow(T, -1.0/3.0) - RS.Bsr[s][r]) - 18.42);

            // Parks correction
            tau_sr[idx] = tau_sr_mw[idx] + tau_p;
        }
    }

    double denom, num;

    // Mixture-averaged tau_v for each molecular species s
    for (auto s : RS.patoms) {

        denom = 0.0;
        num = 0.0;

        // Loop over colliders
        for (int r = 0; r < RS.NS; ++r) {
            idx = s * RS.NS + r;
            denom += Xs[r] / tau_sr[idx];
            num += Xs[r];
        }

        tau_s[s] = num / denom;
    }

    // // ========================================= Begin derivatives ==================================================
    std::vector<std::vector<double>> DtausDUj(NRHO, std::vector<double>(NEQ, 0.0));   // d(tau_s) / d(U_j)
    std::vector<std::vector<double>> DtausrDUj(NRHO, std::vector<double>(NEQ, 0.0));  // d(tau_sr) / d(U_j)
    std::vector<std::vector<double>> dQdU(NRHO, std::vector<double>(NEQ, 0.0));

    double MW_c;    // Contant in front Millikan-white tau_sr
    double P_c;     // Constant in front of Park correction
    double taus_c;  // Constant in front of tau_s term.

    // Loop over all molecules
    for (auto s : RS.patoms) {

        // Loop over all colliding pairs
        for (int i = 0; i < NEQ; ++i) {
    
            P_c = 2.5 / T * dTdU[i] - 1.0 / p * dpdU[i];

            // Special term if U_j = rho_j
            if (i < NRHO)
                P_c += 0.5 / rho * (1.0 - MW_mix / RS.MWs[i]);

            // Loop over all conserved variables to compute derivatives.
            for (int r = 0; r < RS.NS; ++r) {

                MW_c = 1.0 / p * dpdU[i] + 1.0 / 3.0 * dTdU[i] * pow(T, -4.0/3.0) * RS.Asr[s][r];

                // This compute d(tau_sr)d(U_j). It hold s constant, and varies r and conserved quantity.
                // Cannot be used anywhere else but inside this s-loop.
                DtausrDUj[r][i] = - tau_sr_mw[s * RS.NS + r] * MW_c + tau_p * P_c;
            }
        }

        for (int i = 0; i < NEQ; ++i) {

            taus_c = 0.0;

            for (int r = 0; r < RS.NS; ++r) {
                idx = s * RS.NS + r;
                taus_c -= Xs[r] / (tau_sr[idx] * tau_sr[idx]) * DtausrDUj[r][i];
            }

            if (i < NRHO)
                    taus_c += MW_mix / (rho * RS.MWs[i]) * (1.0 / tau_sr[s * RS.NS + i] - 1.0 / tau_s[s]);

            DtausDUj[s][i] = -tau_s[s] * tau_s[s] * taus_c;

        }

    }

    double dqdu, TAUS, deveqdU, devdU;

    // // Go through and compute d(Q_(t-v,s))/d(Uj)
    for (int i = 0; i < NEQ; ++i) {
        for (const int s : RS.patoms) {

            TAUS = tau_s[s];
            deveqdU = devsSdTv[s] * dTdU[i];
            devdU = devsdTv[s] * dTvdU[i];

            //dqdu = rho_s[s] * ((deveqdU - devdU) / TAUS - (evsS[s] - evs[s]) / (TAUS * TAUS) * DtausDUj[s][i]) + dSdU[s * NEQ + i] * evs[s] + S[s] * devdU;
            dqdu = rho_s[s] * (deveqdU - devdU) / TAUS;
            std::cout << "Term 1 for " << RS.names[s] << " + " << i << " " << dqdu << std::endl; 
	        dqdu += rho_s[s] * (evsS[s] - evs[s]) / (TAUS * TAUS) * DtausDUj[s][i];
            std::cout << "Term 2 for " << RS.names[s] << " + " << i << " " << dqdu << std::endl;
	        dqdu += dSdU[s * NEQ + i] * evs[s] + S[s] * devdU;
            std::cout << "Term 3 for " << RS.names[s] << " + " << i << " " << dqdu << std::endl;

            if (i == s) 
	            dqdu += (evsS[s] - evs[s]) / TAUS;
	    
            dQdU[s][i] = dqdu;
        }
    }

    for (int i = 0; i < NEQ; ++i) {
        idx = (NRHO + NMOM) * NEQ + i;
        dSdU[idx] = 0.0;

        for (auto s : RS.patoms)
            dSdU[idx] += dQdU[s][i];        
    }
}




#endif
