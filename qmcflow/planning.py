"""`python3 -m qmcflow plan`: how much more sampling does a target precision need?

Statistical error of independent DMC runs of identical settings is the same for each run, and the error of N such runs
combined is sigma/sqrt(N).  From the runs you already have (results.csv: error, wall time, nodes) the number of
runs needed for a target error per total energy is therefore  N = ceil((sigma_run / sigma_target)^2), where
sigma_run = sigma_combined * sqrt(n_runs_so_far).  No model of the physics is involved; the only assumption is that
the extra runs have the same settings (blocks, walkers) as the ones measured.  Add runs by raising `replicas` in
config.ini and running `submit` again (existing runs are skipped).
"""
import math
from collections import defaultdict

from . import fitting

HA_TO_MEV = fitting.HA_TO_MEV


def report(path, target, max_nodes_hours=None):
    runs = fitting.read_runs(path)
    flagged = set((b[0], b[1], b[2]) for b in outliers(runs))
    rows = []
    for (scheme, system, tau), group in sorted(runs.items()):
        n = len(group)
        comb_e, comb_s = fitting.combine([(float(r["energy"]), float(r["error"])) for r in group])
        sigma_run = comb_s * math.sqrt(n)
        need = int(math.ceil((sigma_run / target) ** 2))
        walls = [float(r["wall_s"]) for r in group if r.get("wall_s")]
        nodes = float(group[0].get("nodes") or 1)
        hours = (sum(walls) / len(walls)) / 3600.0 * nodes if walls else float("nan")
        rows.append((scheme, system, tau, n, comb_s, sigma_run, need, hours))

    print("target: %.1e Ha on every total energy  (-> about %.2f meV on the interaction energy before the tau->0 extrapolation)"
          % (target, math.sqrt(3.0) * target * HA_TO_MEV))
    print("%-6s %-8s %-8s %5s %12s %12s %9s %10s %12s" %
          ("scheme", "system", "tau", "runs", "sigma_now", "sigma/run", "runs_tot", "node-h/run", "node-h more"))
    total_more = 0.0
    need_by_scheme = {}
    for scheme, system, tau, n, comb_s, sigma_run, need, hours in rows:
        more = max(0, need - n) * hours
        mark = ""
        if (scheme, system, tau) in flagged:
            mark = "  <-- OUTLIER (excluded from totals; run `qmcflow inspect`)"
        else:
            total_more += 0.0 if math.isnan(more) else more
            need_by_scheme[scheme] = max(need_by_scheme.get(scheme, 0), need)
        print("%-6s %-8s %-8g %5d %12.2e %12.2e %9d %10.2f %12.1f%s" % (scheme, system, tau, n, comb_s, sigma_run, need, hours, more, mark))
    overall = max(need_by_scheme.values()) if need_by_scheme else 1
    print("\nadditional compute for this target: about %.0f node-hours (the smallest tau dominates)" % total_more)
    print("largest run count needed (outliers excluded): %d.  NOTE: at most 24 independent runs per (system, scheme, tau) are possible "
          "(seed windows), so large counts must be met with LONGER runs (raise `blocks`).  Use `plan --eint-mev X` for a ready recommendation." % overall)
    print("(extrapolating to tau -> 0 inflates the final error by a factor of roughly 2-4 relative to the per-tau errors)")
    if max_nodes_hours:
        print("budget %.0f node-hours: %s" % (max_nodes_hours, "fits" if total_more <= max_nodes_hours else "DOES NOT FIT: raise the target, drop the smallest tau, or run fewer schemes"))


def _median(values):
    values = sorted(values)
    n = len(values)
    return values[n // 2] if n % 2 else 0.5 * (values[n // 2 - 1] + values[n // 2])


def outliers(runs, factor=3.0):
    """Runs whose error is more than `factor` times the median error of the same (scheme, system): spikes, instabilities."""
    sigmas = defaultdict(list)
    for (scheme, system, tau), group in runs.items():
        for row in group:
            sigmas[(scheme, system)].append(float(row["error"]))
    medians = dict((k, _median(v)) for k, v in sigmas.items())
    bad = []
    for (scheme, system, tau), group in sorted(runs.items()):
        for row in group:
            if float(row["error"]) > factor * medians[(scheme, system)]:
                bad.append((scheme, system, tau, row.get("replica", "1"), float(row["error"]), medians[(scheme, system)]))
    return bad


def eint_design(cfg, path, target_mev, deg=2, taumax=None, schemes=None, max_hours=20.0, replica_limit=None):
    """Equal-sampling design for the FINAL (tau -> 0) interaction-energy error.

    With the same sampling at every tau, the extrapolated error is  f * sigma_pt / sqrt(n)  where sigma_pt is the
    interaction-energy error of one measured run per tau (the three independent systems add in quadrature) and f depends
    only on the tau set and fit degree: f = sqrt([(X^T X)^-1]_00) for X = Vandermonde(tau).  Solving for n gives the
    number of measured-run equivalents per tau.  Equal sampling is slightly more expensive than the mathematical optimum,
    which would sit on only deg+1 time steps and leave no check of the polynomial model."""
    import numpy as np
    runs = fitting.read_runs(path)
    bad = outliers(runs)
    badkeys = set((b[0], b[1], b[2], b[3]) for b in bad)
    equil = cfg.s("dmc", "equil_blocks", int)
    schemes = schemes or sorted(set(k[0] for k in runs))
    taus_all = sorted(set(k[2] for k in runs if taumax is None or k[2] <= taumax))
    X = np.vander(np.array(taus_all), deg + 1, increasing=True)
    f = math.sqrt(np.linalg.inv(X.T.dot(X))[0, 0])
    print("fit: degree %d through %d time steps (%s); error amplification f = %.2f; target %.2f meV after extrapolation"
          % (deg, len(taus_all), ", ".join("%g" % t for t in taus_all), f, target_mev))
    if bad:
        print("excluded as outliers (error > 3x the median of the same scheme/system) -- inspect them, re-run with another seed:")
        for scheme, system, tau, rep, err, med in bad:
            print("   %-4s %-8s tau %-7g run %s: sigma %.2e vs median %.2e" % (scheme, system, tau, rep, err, med))
    print()
    print("%-6s %12s %10s %12s %14s" % ("scheme", "sigma_pt[meV]", "n units", "node-h total", "node-h to add"))
    worst_hours, n_max, blocks0, unit_total = 0.0, 1.0, [], 0.0
    for scheme in schemes:
        sig, unit_hours = {}, 0.0
        for system in ("dimer", "methane", "water"):
            good = [(tau, row) for (sc, sy, tau), grp in runs.items() if sc == scheme and sy == system and tau in taus_all
                    for row in grp if (sc, sy, tau, row.get("replica", "1")) not in badkeys]
            if not good:
                sig = None
                break
            sig[system] = _median([float(r["error"]) * math.sqrt(len(runs[(scheme, system, t)])) for t, r in good])
            for tau in taus_all:
                walls = [float(r["wall_s"]) for (sc, sy, t), grp in runs.items() if sc == scheme and sy == system and t == tau
                         for r in grp if r.get("wall_s")]
                if walls:
                    hours = _median(walls) / 3600.0 * float(runs[(scheme, system, tau)][0].get("nodes") or 1)
                    unit_hours += hours
                    worst_hours = max(worst_hours, hours)
            blocks0 += [float(r["blocks"]) for (sc, sy, t), grp in runs.items() if sc == scheme and sy == system for r in grp]
        if sig is None:
            print("%-6s missing data for a system -- skipped" % scheme)
            continue
        sigma_pt = math.sqrt(sum(v * v for v in sig.values()))
        n = max(1.0, (f * sigma_pt * HA_TO_MEV / target_mev) ** 2)
        n_max = max(n_max, n)
        unit_total += unit_hours
        print("%-6s %12.1f %10.0f %12.0f %14.0f" % (scheme, sigma_pt * HA_TO_MEV, n, n * unit_hours, max(0.0, n - 1) * unit_hours))
    b0 = _median(blocks0) if blocks0 else 400.0
    prod0 = max(1.0, b0 - equil)
    extra = max(0.0, n_max - 1.0)
    if extra == 0:
        print("\nThe runs you already have meet the target.")
        return
    replicas_new = max(1, int(math.ceil(extra * worst_hours / max_hours)))
    limit = replica_limit or 24
    if replicas_new > limit - 1:
        print("\nWARNING: %d extra replicas would be needed for jobs of at most %.0f h, but at most %d are possible (seed windows):"
              " increase --max-hours or lower the target." % (replicas_new, max_hours, limit - 1))
        replicas_new = limit - 1
    blocks_new = equil + int(math.ceil(prod0 * extra / replicas_new))
    hours_new = worst_hours * (blocks_new - equil) / prod0
    print("\nRecommended settings for ALL schemes listed (set in [dmc] of config.ini; the first-pass runs count as replica 1):")
    print("    replicas = %d" % (replicas_new + 1))
    print("    blocks   = %d          (first pass: %d)" % (blocks_new, int(b0)))
    print("    -> about %.0f node-hours in total for these settings (%d schemes x 3 systems x %d time steps, all at n = %.0f units;"
          " plan a scheme subset with --schemes and set `schemes` in config.ini to avoid over-sampling the cheaper ones)"
          % (extra * unit_total, len(schemes), len(taus_all), n_max))
    print("    walltime_dmc >= %s in your cluster profile (longest job, the dimer at the smallest tau: ~%.1f h, plus margin)"
          % ("%d:00:00" % int(math.ceil(hours_new * 1.25 + 0.25)), hours_new))
    print("Then:  python3 -m qmcflow generate --cluster ... ; submit    (runs already submitted are left untouched)")
