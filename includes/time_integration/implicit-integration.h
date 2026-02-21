#ifndef IMPLICIT_H
#define IMPLICIT_H

#include "../physics/dataStructures.h"
#include "../physics/chemistry.h"
#include "../physics/energy.h"
#include "../physics/jacobians.h"
#include "../common/common.h"



void Newton (std::vector<double>& U_new,
             std::vector<double>& U_in,
             std::vector<double>& Ts,
             std::vector<double>& MWs,
             ReactionSet& rxns,
             Thermo& thermo,
             int& NS,
             int& NMOM,
             int& NEQ,
             double& dt,
             int& kmax,
             double& res) {

    std::vector<double> rho_s(NS), Ys(NS), Xs(NS), vels(NMOM), U_old(NEQ);
    double MW_mix, R_mix, p, rho_mix, Ev, E, norm;
    int counter = 0;
    double tol = 1e-10;
    res = 1.0;

    std::vector<double> S(NEQ, 0.0), R(NEQ, 0.0), rhs(NEQ, 0.0), dU(NEQ, 0.0);
    std::vector<double> J(NEQ * NEQ, 0.0), A(NEQ * NEQ, 0.0), Id(NEQ * NEQ, 0.0);

    Id = identity(NEQ);

    for (int i = 0; i < NEQ; ++i) 
        U_old[i] = U_in[i];

    while (counter < kmax) {

        std::fill(S.begin(), S.end(), 0.0);
        std::fill(J.begin(), J.end(), 0.0);

        unpack_U(U_old, rxns.MWs, rho_s, rho_mix, vels, Ev, E, Ys, Xs, MW_mix, R_mix, NS, NMOM);
        find_Ts(Ts, rxns, E, Ev, rho_s.data(), rho_mix, vels.data());
        compute_pressure(p, rho_mix, R_mix, Ts[0]);
        compute_rates(S.data(), rxns, thermo, rho_s.data(), Ts, p); 
        MWP_relaxation(S.data(), rxns, Ts, rho_s.data(), Ys, Xs, R_mix, p);
        compute_source_jacobians(J.data(), rxns, S.data(), Ys, Xs, Ts, thermo, rho_mix, rho_s, vels, p, MW_mix, R_mix);

        for (int i = 0; i < NEQ; ++i) {
            R[i] = U_old[i] - U_in[i] - dt * S[i];
            rhs[i] = -R[i];
        }

        for (int i = 0; i < NEQ * NEQ; ++i)
            A[i] = Id[i] - dt * J[i];

        matrix_divide(A.data(), rhs.data(), dU.data(), NEQ, 1);

        for (int i = 0; i < NEQ; ++i)
            U_new[i] = U_old[i] + dU[i];

        norm = 0.0;
        for (int i = 0; i < NEQ; ++i) {
            norm += R[i] * R[i];
        }

        res = sqrt(norm);

        for (int i = 0; i < NEQ; ++i) 
            U_old[i] = U_new[i];
        

        counter++; 
        if (res < tol)
            break;
    }
}  



#endif