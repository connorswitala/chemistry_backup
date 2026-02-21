#include "../includes/readers/reader.h"
#include "../includes/physics/chemistry.h"
#include "../includes/physics/energy.h"


inline void write_0D_header(const std::string& filename,
                            const ReactionSet RS
    ) {

    std::ofstream out(filename, std::ios::out | std::ios::trunc);
    if (!out) throw std::runtime_error("Could not open " + filename);

    out << "t,T_tr,T_v,E,Ev,R_mix,rho,p";

    for (const auto& nm : RS.names) 
        out << ",X_" << nm;

    out << "\n";
}   

inline void append_0D_row(const std::string& filename,
                          double t,
                          const std::vector<double>& Ts,        // Ts[0]=T_tr, Ts[1]=T_v
                          const double& E,
                          const double& Ev,
                          const double* X_s,
                          const double& rho,
                          const double& p,
                          const double& R_mix,
                          int n_species) {

        std::ofstream out(filename, std::ios::out | std::ios::app);
        if (!out) throw std::runtime_error("Could not open " + filename + " for append");

        double sum = 0.0;
        out << t << "," << Ts[0] << "," << Ts[1];

        out << "," << E << "," << Ev << "," << R_mix << "," << rho << "," << p;
        for (int i = 0; i < n_species; ++i) out << "," << X_s[i];
        out << "\n";
    }

int main(int argc, char* argv[]) {

    ReactionSet rxns;
    Thermo thermo;

    std::string park90, dts;
    double dt;

    if (argc == 1) {
        park90 = "air5-park-90-rates.xml";
        dts = std::string(argv[0]);
        dt = std::stod(dts);
    } else if (argc == 2) {
        park90 = std::string(argv[0]);
        dts = std::string(argv[1]);
        dt = std::stod(dts);
    } else {
        park90 = "air5-park-90-rates.xml";
        dt = 1.0e-9;
    }


    std::string species_data = "species-data.xml";
    std::string relaxation_data = "relaxation-data.xml";

    read_chemistry(park90, species_data, relaxation_data, rxns, thermo);

    int NS = rxns.NS;
    int NMOM = 3;
    int NNRG = 2;

    int NEQ = NS + NMOM + NNRG;

    std::vector<double> rates(rxns.NS, 0.0);
    std::vector<double> rho_s(rxns.NS, 0.0);
    std::vector<double> Ys(rxns.NS, 0.0);
    std::vector<double> Xs(rxns.NS, 0.0);
    std::vector<double> S(NEQ, 0.0);

    std::vector<double> Ts(3);
    Ts = {15000.0, 300.0, 1000.0};   // T_tr, T_v, T_e

    double P = 20.42 * 101325.0;
    double E;
    double Ev;
    double rho;
    double R_mix;
    double Q_vt, Q_cv; 
    std::vector<double> vels = {0.0, 0.0, 0.0};

    std::string filename = "../files/5sp_reactor_exp.csv";

    // Initialize species densities (kg/m^3)
    for (int i = 0; i < rxns.NS; ++i) {
        if (rxns.names[i] == "O2") 
            Ys[i] = 0.233; // Example density for O2
        else if (rxns.names[i] == "N2") 
            Ys[i] = 0.767; // Example density for N2
        else
            Ys[i] = 0.0; // Arbitrary small density
    }

    mixture_gas_constant(R_mix, Ys.data(), rxns.MWs.data(), rxns.NS);

    rho = P / (R_mix * Ts[0]);
    for (int i = 0; i < rxns.NS; ++i) {
        rho_s[i] = Ys[i] * rho;
    }

    mass_to_mole_frac(Xs.data(), Ys.data(), rxns.MWs.data(), rxns.NS);

    initialize_energy(E, Ev, vels.data(), rho, rxns, rho_s.data(), Ts);

    double t = 0.0;

    int NWRITE = 1;
    write_0D_header(filename, rxns);

    int counter = 0;

    auto start = NOW;
    while (t < 1.0e-5) {

        mixture_gas_constant(R_mix, Ys.data(), rxns.MWs.data(), rxns.NS);
        mass_to_mole_frac(Xs.data(), Ys.data(), rxns.MWs.data(), rxns.NS);
        find_Ts(Ts, rxns, E, Ev, rho_s.data(), rho, vels.data());
        compute_pressure(P, rho, R_mix, Ts[0]);
        compute_rates(S.data(), rxns, thermo, rho_s.data(), Ts, P);   
        MWP_relaxation(S.data(), rxns, Ts, rho_s.data(), Ys, Xs, R_mix, P);
        

        for (int i = 0; i < rxns.NS; ++i) {
            rho_s[i] += S[i] * dt;
        }

        for (int i = 0; i < rxns.NS; ++i) {
            Ys[i] = rho_s[i] / rho;
        }

        Ev += S[NS + NMOM] * dt;
        t += dt;     
        counter++;

        if (counter % NWRITE == 0) {
            append_0D_row(filename, t, Ts, E, Ev, Xs.data(), rho, P, R_mix, rxns.NS);
        }

    }

    auto end = NOW;
    auto elapsed = std::chrono::duration<double>(end-start);
    std::cout << "Duration: " << elapsed.count();    
    std::cout << "\nTime per timestep = " << std::setprecision(8) << elapsed.count() / counter << " seconds." << std::endl;

    return 0;
}
