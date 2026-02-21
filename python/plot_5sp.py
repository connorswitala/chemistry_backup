import numpy as np
import matplotlib.pyplot as plt
import subprocess

run = True

if run:
    subprocess.run(["cmake", "--build", "."], cwd="../build", check=True)
    subprocess.run(["./../build/explicit5"], check=True)



plot = True
plot_imp = True
if plot:

    IMP = np.genfromtxt("../files/5sp_reactor_imp.csv", delimiter=",", names=True)
    EXP = np.genfromtxt("../files/5sp_reactor_exp.csv", delimiter=",", names=True)

    it     = IMP["t"]
    iT_tr  = IMP["T_tr"]
    iT_v   = IMP["T_v"]
    iE = IMP["E"]
    iEv = IMP["Ev"]

    iX_N2  = IMP["X_N2"]
    iX_N   = IMP["X_N"]
    iX_O2  = IMP["X_O2"]
    iX_O   = IMP["X_O"]
    iX_NO  = IMP["X_NO"]

    et     = EXP["t"]
    eT_tr  = EXP["T_tr"]
    eT_v   = EXP["T_v"]
    eE = EXP["E"]
    eEv = EXP["Ev"]

    eX_N2  = EXP["X_N2"]
    eX_N   = EXP["X_N"]
    eX_O2  = EXP["X_O2"]
    eX_O   = EXP["X_O"]
    eX_NO  = EXP["X_NO"]

    res = IMP["res"]


    # --- Plot 2: Temperatures and Molar fractions
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))

    # --- Subplot 1: Temperatures
    if plot_imp:
        ax[0].plot(it, iT_tr, label="T_imp")
        ax[0].plot(it, iT_v,  linestyle=":", label="Tv_imp")

    ax[0].plot(et, eT_tr,  linestyle="--", label="Tv_exp")    
    ax[0].plot(et, eT_v,  linestyle="--", label="Tv_exp")

    ax[0].set_xscale("log")
    ax[0].set_xlabel("Time [s]")
    ax[0].set_ylabel("Temperature [K]")

    ax[0].minorticks_on()
    ax[0].grid(which="major", linestyle="-",  alpha=0.7)
    ax[0].grid(which="minor", linestyle="--", alpha=0.4)
    ax[0].legend()

    # --- Subplot 2: Species
    if plot_imp:
        ax[1].plot(it, iX_N2, label="N2_imp")
        ax[1].plot(it, iX_N,  label="N_imp")
        ax[1].plot(it, iX_O2, label="O2_imp")
        ax[1].plot(it, iX_O,  label="O_imp")
        ax[1].plot(it, iX_NO, label="NO_imp")

    ax[1].plot(et, eX_N2,  linestyle="--", label="N2_exp")
    ax[1].plot(et, eX_N,  linestyle="--",  label="N_exp")
    ax[1].plot(et, eX_O2,  linestyle="--", label="O2_exp")
    ax[1].plot(et, eX_O,  linestyle="--",  label="O_exp")
    ax[1].plot(et, eX_NO,  linestyle="--", label="NO_exp")

    ax[1].set_xscale("log")
    ax[1].set_xlabel("Time [s]")
    ax[1].set_ylabel("Mole fraction")

    ax[1].minorticks_on()
    ax[1].grid(which="major", linestyle="-",  alpha=0.7)
    ax[1].grid(which="minor", linestyle="--", alpha=0.4)
    ax[1].legend()

    fig.tight_layout()
    fig.savefig("park5sp_summary.png", dpi=300)
    plt.show()


    if plot_imp:
        # --- Subplot 1: Residual
        plt.figure()
        plt.plot(it, res, label="Residual")
        plt.xscale("log")
        plt.yscale("log")


        plt.xlabel("Time [s]")
        plt.ylabel("Residual")
        plt.minorticks_on()
        plt.grid(which="major", linestyle="-",  alpha=0.7)
        plt.grid(which="minor", linestyle="--", alpha=0.4)
        plt.legend()
        plt.tight_layout()
        plt.savefig("implicit_residual.png", dpi=300)
        plt.close()
