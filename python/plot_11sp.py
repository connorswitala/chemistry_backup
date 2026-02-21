import numpy as np
import matplotlib.pyplot as plt
import subprocess

subprocess.run(["cmake", "--build", "."], cwd="../build", check=True)
subprocess.run(["./../build/11sp_reactor"], check=True)

data = np.genfromtxt("../files/11sp_reactor.csv", delimiter=",", names=True)
print(data.dtype.names)
t     = data["t"]
T_tr  = data["T_tr"]
T_v   = data["T_v"]
E = data["E"]
Ev = data["Ev"]

X_N2  = data["X_N2"]
X_N   = data["X_N"]
X_O2  = data["X_O2"]
X_O   = data["X_O"]
X_NO  = data["X_NO"]
X_Np   = data["X_N_1"]
X_O2p  = data["X_O2_1"]
X_Op   = data["X_O_1"]
X_NOp  = data["X_NO_1"]
X_e = data["X_e"]
X_N2p  = data["X_N2_1"]

# Mask zeros for log plots
X_NO[X_NO <= 0] = np.nan

# --------------------
# Figure 1: Temperatures
# --------------------
plt.figure()
plt.plot(t, T_tr, label="T_tr")
plt.plot(t, T_v,  label="T_v")
plt.xlim(1e-10,1e-6)
plt.xscale("log")
plt.xlabel("Time [s]")
plt.ylabel("Temperature [K]")
plt.minorticks_on()
plt.grid(which="major", linestyle="-",  alpha=0.7)
plt.grid(which="minor", linestyle="--", alpha=0.4)
plt.legend()
plt.tight_layout()
plt.savefig("park11sp_temp.png", dpi=300)
plt.close()

# --------------------
# Figure 2: Species
# --------------------
plt.figure()
plt.plot(t, X_N2, label="N2")
plt.plot(t, X_N,  label="N")
plt.plot(t, X_O2, label="O2")
plt.plot(t, X_O,  label="O")
plt.plot(t, X_NO, label="NO")
plt.plot(t, X_N2p, label="N2+")
plt.plot(t, X_Np,  label="N+")
plt.plot(t, X_O2p, label="O2+")
plt.plot(t, X_Op,  label="O+")
plt.plot(t, X_NOp, label="NO+")
plt.plot(t, X_e, label="e-")

plt.xscale("log")
plt.yscale("log")
plt.xlim(1e-10, 1e-6)
plt.ylim(1e-10, 1e0)


plt.xlabel("Time [s]")
plt.ylabel("Mole fraction")

plt.minorticks_on()
plt.grid(which="major", linestyle="-",  alpha=0.7)
plt.grid(which="minor", linestyle="--", alpha=0.4)

plt.legend()

plt.legend(
    loc="lower right",   # south-east corner
    ncol=3               # horizontal layout (adjust as needed)
)

plt.tight_layout()
plt.savefig("park11sp_molef.png", dpi=300)
plt.close()
