#include "../includes/readers/reader.h"
#include "../includes/physics/chemistry.h"
#include "../includes/physics/energy.h"
#include "../includes/physics/jacobians.h"

int main() {

    ReactionSet rxns;
    Thermo thermo;

    // std::string park90 = "anthony.xml";
    std::string park90 = "air5-park-90-rates.xml";
    std::string species_data = "species-data.xml";
    std::string relaxation_data = "relaxation-data.xml";

    read_chemistry(park90, species_data, relaxation_data, rxns, thermo);
    //print_reaction_set_pretty(rxns,thermo);
    int NS = rxns.NS;
    int NMOM = 3;
    int NNRG = 2;

    int NEQ = NS + NMOM + NNRG;


    std::vector<double> rates(rxns.NS, 0.0);
    std::vector<double> rho_s(rxns.NS, 0.0);
    std::vector<double> Ys(rxns.NS, 0.0);
    std::vector<double> Xs(rxns.NS, 0.0);
    std::vector<double> dSdU(NEQ * NEQ, 0.0);
    std::vector<double> vels(3, 0.0);
    std::vector<double> S(NEQ, 0.0);


    std::vector<double> Ts(3);
    Ts = {15000.0, 300.0, 1000.0};   // T_tr, T_v, T_e
    vels = {100.0, 50.0, 25.0};

    double P = 20.42 * 101325.0;
    double E;
    double Ev;
    double rho;
    double R_mix;
    double Q_vt, Q_cv;
    double MW_mix;

    // Initialize species densities (kg/m^3)
    double Ysum = 0.0;

    for (int i = 0; i < NS; ++i) {
        Ys[i] = 1.0 / static_cast<double>(NS);
        Ysum += Ys[i];
    }

    for (int i = 0; i < NS; ++i)
        Ys[i] = Ys[i] / Ysum;
        

    mixture_gas_constant(R_mix, Ys.data(), rxns.MWs.data(), rxns.NS);

    rho = P / (R_mix * Ts[0]);
    for (int i = 0; i < NS; ++i) {
        rho_s[i] = Ys[i] * rho;
    }

    mass_to_mole_frac(Xs.data(), Ys.data(), rxns.MWs.data(), rxns.NS);
    initialize_energy(E, Ev, vels.data(), rho, rxns, rho_s.data(), Ts);

    mixture_gas_constant(R_mix, Ys.data(), rxns.MWs.data(), rxns.NS);
    mixture_MW(MW_mix, Xs.data(), rxns.MWs.data(), rxns.NS);
    mass_to_mole_frac(Xs.data(), Ys.data(), rxns.MWs.data(), rxns.NS);
    find_Ts(Ts, rxns, E, Ev, rho_s.data(), rho, vels.data());
    compute_pressure(P, rho, R_mix, Ts[0]);


    compute_rates(S.data(), rxns, thermo, rho_s.data(), Ts, P);
    MWP_relaxation(S.data(), rxns, Ts, rho_s.data(), Ys, Xs, R_mix, P);
    compute_source_jacobians(dSdU.data(), rxns, S.data(), Ys, Xs, Ts, thermo, rho, rho_s, vels, P, MW_mix, R_mix);

    print_vector("S", S);
    print_matrix("dSdU", dSdU, NEQ, NEQ);

    return 0;
}
