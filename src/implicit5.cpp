#include "../includes/readers/reader.h"
#include "../includes/physics/chemistry.h"
#include "../includes/physics/energy.h"
#include "../includes/physics/jacobians.h"
#include "../includes/time_integration/implicit-integration.h"


inline void write_0D_header(const std::string& filename,
                            const ReactionSet RS
    ) {

    std::ofstream out(filename, std::ios::out | std::ios::trunc);
    if (!out) throw std::runtime_error("Could not open " + filename);

    out << "t,res,T_tr,T_v,E,Ev,R_mix,rho,p";

    for (const auto& nm : RS.names)
        out << ",X_" << nm;

    out << "\n";
}

inline void append_0D_row(const std::string& filename,
                          double t,
                          const std::vector<double> Ts,        // Ts[0]=T_tr, Ts[1]=T_v
                          const double& E,
                          const double& Ev,
                          const double* X_s,
                          const double& rho,
                          const double& p,
                          const double& R_mix,
                          int& n_species,
                          double& inner_res) {

        std::ofstream out(filename, std::ios::out | std::ios::app);
        if (!out) throw std::runtime_error("Could not open " + filename + " for append");

        double sum = 0.0;
        out << t << "," << inner_res<< "," << Ts[0] << "," << Ts[1];

        out << "," << E << "," << Ev << "," << R_mix << "," << rho << "," << p;
        for (int i = 0; i < n_species; ++i) out << "," << X_s[i];
        out << "\n";
    }



int main(int argc, char* argv[]) {

    ReactionSet rxns;
    Thermo thermo;

    std::string park90, dts;
    double dt;

    park90 = "air5-park-90-rates.xml";
    dt = 2.45e-4;

    if (argc == 2) {
        park90 = "air5-park-90-rates.xml";
        dts = std::string(argv[1]);
        dt = std::stod(dts);
    } 
    
    if (argc == 3) {
        park90 = std::string(argv[1]);
        dts = std::string(argv[2]);
        dt = std::stod(dts);
    } 

    std::string species_data = "species-data.xml";
    std::string relaxation_data = "relaxation-data.xml";

    read_chemistry(park90, species_data, relaxation_data, rxns, thermo);
    print_reaction_set_pretty(rxns, thermo);

    std::string filename = "../files/5sp_reactor_imp.csv";
    write_0D_header(filename, rxns);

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

    double P = 20.42 * 101325.0;
    double E;
    double Ev;
    double rho;
    double R_mix;
    double MW_mix;

    // Initialize species densities (kg/m^3)
    double Ysum = 0.0;

    for (int i = 0; i < NS; ++i) {
        if (rxns.names[i] == "O2")
            Ys[i] = 0.233;
        else if (rxns.names[i] == "N2")
            Ys[i] = 0.767;
        else
            Ys[i] = 1e-8;   // trace species

        Ysum += Ys[i];
    }

    // Normalize to enforce ΣY = 1
    for (int i = 0; i < NS; ++i) {
        Ys[i] /= Ysum;
    }

    mixture_gas_constant(R_mix, Ys.data(), rxns.MWs.data(), rxns.NS);

    rho = P / (R_mix * Ts[0]);
    for (int i = 0; i < NS; ++i) {
        rho_s[i] = Ys[i] * rho;
    }

    mass_to_mole_frac(Xs.data(), Ys.data(), rxns.MWs.data(), rxns.NS);
    initialize_energy(E, Ev, vels.data(), rho, rxns, rho_s.data(), Ts);

    double t = 0.0;
    double tmax = 1e-2;
    int kmax = 8;
    std::cout << "-- dt = " << dt << std::endl;

    int NWRITE = 1;

    int counter = 0;

    bool crash = false;
    std::string crash_result;
    double crash_val;
    double inner_res = 1.0;

    std::vector<double> U_new(NEQ, 0.0);
    std::vector<double> U_old(NEQ, 0.0);

    pack_U(U_old, rho_s, rho, vels, Ev, E, NS, NMOM);

    std::cout << "-- Starting time loop." << std::endl;
    auto start = NOW;

    while (t < tmax) {


        unpack_U(U_old, rxns.MWs, rho_s, rho, vels, Ev, E, Ys, Xs, MW_mix, R_mix, NS, NMOM);
        find_Ts(Ts, rxns, E, Ev, rho_s.data(), rho, vels.data());
        compute_pressure(P, rho, R_mix, Ts[0]);

        Newton(U_new, U_old, Ts, rxns.MWs, rxns, thermo, NS, NMOM, NEQ, dt, kmax, inner_res); 

        for (int i = 0; i < NEQ; ++i)
            U_old = U_new;

        t += dt;
        counter++;
        // std::cout << counter << std::endl;

        if (counter % NWRITE == 0) {
            append_0D_row(filename, t, Ts, E, Ev, Xs.data(), rho, P, R_mix, rxns.NS, inner_res);
        }       
    }

    auto end = NOW;
    auto elapsed = std::chrono::duration<double>(end-start);
    std::cout << "Duration: " << elapsed.count();
    std::cout << "\nTime per timestep = " << std::setprecision(8) << elapsed.count() / counter << " seconds." << std::endl;

    return 0;
}
