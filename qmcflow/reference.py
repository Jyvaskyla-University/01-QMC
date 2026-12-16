"""Numbers from the paper (Della Pia et al., J. Chem. Phys. 163, 104110), for sanity checks.

Total energies (Hartree): Fig. 4 -- mean over the eleven codes and the standard deviation across codes.
Interaction energies (meV): Fig. 2 -- mean and standard deviation across codes.
Reference: CCSDT(Q) interaction energy about -27 meV (Fig. 1).

A single-code result is NOT expected to equal the mean exactly; agreement within a few sigma of the
cross-code spread (and within your own error bars) is the thing to look for.
"""

CCSDT_Q_MEV = -27.0

# scheme: (dimer, methane, water) mean total energies and their cross-code sigmas
TOTALS = {
    "LA":  {"dimer": (-25.32521, 0.00068), "methane": (-8.08264, 0.00050), "water": (-17.24157, 0.00042)},
    "TM":  {"dimer": (-25.32155, 0.00015), "methane": (-8.08100, 0.00008), "water": (-17.23955, 0.00012)},
    "DLA": {"dimer": (-25.33171, 0.00023), "methane": (-8.08445, 0.00007), "water": (-17.24619, 0.00017)},
    "DTM": {"dimer": (-25.31433, 0.00014), "methane": (-8.07855, 0.00005), "water": (-17.23473, 0.00009)},
}

# scheme: (mean, sigma) of the zero-time-step interaction energy across codes, meV
INTERACTION_MEV = {"LA": (-27.0, 7.0), "TM": (-27.0, 2.0), "DLA": (-29.0, 2.0), "DTM": (-28.0, 1.0)}
