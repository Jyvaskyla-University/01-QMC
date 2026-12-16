"""Zero-time-step extrapolation (numpy required; any machine that can run qmca has it).

Following the paper's SI the interaction energy is extrapolated directly:
    Eint(tau) = E_dimer(tau) - E_methane(tau) - E_water(tau)   ->   weighted polynomial fit, tau -> 0
(errors of the three independent runs add in quadrature).
"""
import csv
import math
from collections import defaultdict

from . import reference

HA_TO_MEV = 27211.386245988


def combine(values):
    """Inverse-variance weighted mean of independent runs [(E, sigma), ...] -> (E, sigma)."""
    weights = [1.0 / (sigma * sigma) for _, sigma in values]
    total = sum(weights)
    return sum(w * e for w, (e, _) in zip(weights, values)) / total, math.sqrt(1.0 / total)


def read_runs(path):
    """results.csv -> runs[(scheme, system, tau)] = list of rows (dict) -- one row per DMC run (replica)."""
    runs = defaultdict(list)
    with open(str(path)) as handle:
        for row in csv.DictReader(handle):
            runs[(row["scheme"], row["system"], float(row["tau"]))].append(row)
    return runs


def read_results(path):
    """results.csv -> data[scheme][system][tau] = (energy_Ha, error_Ha); replicas are combined (inverse-variance)."""
    data = defaultdict(lambda: defaultdict(dict))
    for (scheme, system, tau), rows in read_runs(path).items():
        data[scheme][system][tau] = combine([(float(r["energy"]), float(r["error"])) for r in rows])
    return data


def polyfit_zero(taus, values, sigmas, degree):
    """Weighted polynomial fit; returns dict(value, error, chi2_red, rmsr, dof)."""
    import numpy as np
    taus, values, sigmas = np.array(taus), np.array(values), np.array(sigmas)
    dof = len(taus) - (degree + 1)
    if dof < 0:
        raise ValueError("%d points are too few for a degree-%d fit" % (len(taus), degree))
    coef, cov = np.polyfit(taus, values, degree, w=1.0 / sigmas, cov="unscaled")
    resid = values - np.polyval(coef, taus)
    chi2 = float(np.sum((resid / sigmas) ** 2) / dof) if dof > 0 else float("nan")
    return {"value": float(coef[-1]), "error": float(math.sqrt(cov[-1, -1])), "chi2_red": chi2,
            "rmsr": float(math.sqrt(float(np.mean(resid ** 2)))), "dof": dof}


def interaction(scheme_data, taumax=None):
    """Eint(tau) in meV for the taus present in all three systems -> (taus, E, sigma)."""
    sets = [set(scheme_data[s]) for s in ("dimer", "methane", "water") if s in scheme_data]
    if len(sets) < 3:
        return [], [], []
    taus = sorted(set.intersection(*sets))
    if taumax is not None:
        taus = [t for t in taus if t <= taumax]
    e, s = [], []
    for t in taus:
        d, m, w = (scheme_data[k][t] for k in ("dimer", "methane", "water"))
        e.append((d[0] - m[0] - w[0]) * HA_TO_MEV)
        s.append(math.sqrt(d[1] ** 2 + m[1] ** 2 + w[1] ** 2) * HA_TO_MEV)
    return taus, e, s


def report(path, degree=2, taumax=None, totals=False):
    data = read_results(path)
    print("Interaction energy, tau -> 0, degree-%d weighted fit  (CCSDT(Q) reference ~ %.0f meV)"
          % (degree, reference.CCSDT_Q_MEV))
    print("%-6s %-26s %-9s %-9s %-20s" % ("scheme", "Eint(0) [meV]", "chi2_red", "points", "paper (mean +/- sigma)"))
    for scheme in ("LA", "TM", "DLA", "DTM"):
        if scheme not in data:
            continue
        taus, e, s = interaction(data[scheme], taumax)
        if len(taus) < degree + 1:
            print("%-6s too few complete tau points (%d)" % (scheme, len(taus)))
            continue
        fit = polyfit_zero(taus, e, s, degree)
        ref = reference.INTERACTION_MEV[scheme]
        print("%-6s %8.2f +/- %-14.2f %-9.2f %-9d %6.1f +/- %.0f"
              % (scheme, fit["value"], fit["error"], fit["chi2_red"], len(taus), ref[0], ref[1]))
    if totals:
        print("\nTotal energies, tau -> 0 [Ha] vs paper cross-code mean (sigma)")
        for scheme in ("LA", "TM", "DLA", "DTM"):
            for system in ("dimer", "methane", "water"):
                if scheme not in data or system not in data[scheme]:
                    continue
                pts = sorted(data[scheme][system].items())
                if taumax is not None:
                    pts = [p for p in pts if p[0] <= taumax]
                if len(pts) < degree + 1:
                    continue
                fit = polyfit_zero([p[0] for p in pts], [p[1][0] for p in pts], [p[1][1] for p in pts], degree)
                ref = reference.TOTALS[scheme][system]
                print("%-4s %-8s %.6f +/- %.6f   paper %.5f (%.5f)"
                      % (scheme, system, fit["value"], fit["error"], ref[0], ref[1]))
