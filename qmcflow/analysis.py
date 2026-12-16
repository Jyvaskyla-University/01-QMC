"""Post-processing built on QMCPACK's `qmca` tool (part of Nexus).

qmca output format (QMCPACK manual, 'Analyzing QMCPACK data'), for `qmca -q ev -e N files`:

    opt  series 0  -44.823616 +/- 0.007430   7.054219 +/- 0.041998   0.1574
                    energy       error         variance   error      variance/|E|

Series numbering: the energy printed for series k is that of the wavefunction written to
`<id>.s<k-1>.opt.xml` by the previous optimisation step (manual: 'The output line containing
`opt series 1` corresponds to the trial wavefunction parameterized during the `series 0` step').
"""
import csv
import getpass
import json
import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path

from .render import render_file

_NUM = r"[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?"
_EV = re.compile(r"series\s+(\d+)\s+(%s)\s+\+/-\s+(%s)\s+(%s)\s+\+/-\s+(%s)\s+(%s)" % ((_NUM,) * 5))
LOG = "[qmcflow] "


# ---------------------------------------------------------------------------------------------
#  qmca wrapper
# ---------------------------------------------------------------------------------------------
def parse_ev(text):
    """Parse `qmca -q ev` output into a list of dicts (one per line that matches)."""
    rows = []
    for line in text.splitlines():
        m = _EV.search(line)
        if m:
            rows.append({"series": int(m.group(1)), "e": float(m.group(2)), "de": float(m.group(3)),
                         "v": float(m.group(4)), "dv": float(m.group(5)), "ratio": float(m.group(6)),
                         "label": line.split("series")[0].strip()})
    return rows


def run_qmca(cfg, files, equil):
    """Run `qmca -q ev -e <equil>` on `files` and return the parsed rows (same order as qmca prints)."""
    base = shlex.split(cfg.s("paths", "qmca")) + ["-q", "ev", "-e", str(equil)]    # may be e.g. "apptainer exec x.sif qmca"
    files = [str(f) for f in files]
    last_error = ""
    for extra in (["--fp=16.10f"], []):          # --fp = more digits; retry without if unsupported
        done = subprocess.run(base + extra + files, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True)
        rows = parse_ev(done.stdout)
        if done.returncode == 0 and len(rows) == len(files):
            return rows
        last_error = done.stdout.strip()[-400:]
    raise RuntimeError("qmca failed or its output was not understood:\n" + last_error)


def _wall_seconds(logfile):
    """DMC wall time printed by QMCPACK ('DMCBatched Execution time = 5.33e+00 secs'), or None (killed/unfinished)."""
    try:
        with open(str(logfile), errors="replace") as handle:
            text = handle.read()
    except IOError:
        return None
    found = re.findall(r"DMCBatched Execution time\s*=\s*(%s)\s*secs" % _NUM, text)
    return float(found[-1]) if found else None


def _blocks_in(scalar_file):
    with open(str(scalar_file)) as handle:
        return sum(1 for line in handle if line.strip() and not line.startswith("#"))


# ---------------------------------------------------------------------------------------------
#  choose the optimised wavefunction and complete the DMC input
# ---------------------------------------------------------------------------------------------
def pickwf(cfg, optdir, template, out):
    """Pick the best optimised wavefunction, copy it here, and fill @@WFN@@ in `template`.

    Rule (manual, 'Judging wavefunction optimization'): among the optimisation steps with a sane
    variance/|E| ratio take the lowest-energy one.  Only the second half of the iterations is considered
    (the first half is still converging), and the very last parameter set has no energy estimate yet.
    The `.vp.h5` file written next to each `.opt.xml` must be copied with it (manual: 'Variational
    parameter storage')."""
    optdir = Path(optdir)
    scalars = sorted(optdir.glob("opt.s*.scalar.dat"))
    if not scalars:
        raise FileNotFoundError("no opt.s*.scalar.dat in %s -- has the optimisation run?" % optdir)
    n = len(scalars)
    limit = cfg.s("optimization", "max_variance_ratio", float)
    chosen, why = max(n - 2, 0), "fallback: last parameter set with a measured energy"
    try:
        rows = run_qmca(cfg, scalars, 0)
        pool = [r for r in rows if r["series"] >= max(1, n // 2)]
        good = [r for r in pool if r["ratio"] < limit]
        if good:
            best = min(good, key=lambda r: r["e"])
            chosen = best["series"] - 1
            why = "E = %.6f +/- %.6f Ha, variance/|E| = %.4f (series %d of %d)" % (
                best["e"], best["de"], best["ratio"], best["series"], n)
        else:
            why = "WARNING: no series with variance/|E| < %.3f -- check the optimisation!" % limit
    except Exception as exc:
        # Without qmca the wavefunction cannot be vetted.  Do not silently continue with a different one: stop the job
        # (set QMCFLOW_ALLOW_FALLBACK=1 only if you knowingly accept the last parameter set with a measured energy).
        if os.environ.get("QMCFLOW_ALLOW_FALLBACK") != "1":
            raise RuntimeError("qmca unavailable, wavefunction cannot be selected: %s" % str(exc).splitlines()[0])
        why = "WARNING: qmca unavailable (%s); using the fallback" % str(exc).splitlines()[0]
    stem = "opt.s%03d" % chosen
    copied = []
    for suffix in (".opt.xml", ".vp.h5"):
        src = optdir / (stem + suffix)
        if src.exists():
            shutil.copy(str(src), str(Path.cwd() / src.name))
            copied.append(src.name)
    if (stem + ".opt.xml") not in copied:
        raise FileNotFoundError("%s.opt.xml not found in %s" % (stem, optdir))
    Path(out).write_text(render_file(template, {"WFN": stem + ".opt.xml"}))
    print(LOG + "wavefunction %s.opt.xml chosen: %s; copied %s" % (stem, why, ", ".join(copied)))
    return stem


# ---------------------------------------------------------------------------------------------
#  collect production results from all DMC runs
# ---------------------------------------------------------------------------------------------
def _dmc_runs(cfg):
    for meta_file in sorted((cfg.run_dir / "dmc").glob("*/meta.json")):
        meta = json.loads(meta_file.read_text())
        meta["dir"] = meta_file.parent
        meta["scalar"] = meta_file.parent / ("dmc.s%03d.scalar.dat" % meta["production_series"])
        yield meta


def _queued_ids(attempts=4, wait=3.0):
    """Job ids currently in the Slurm queue for this user, or None if squeue keeps failing.

    squeue on a busy cluster occasionally times out (non-zero exit); a few retries avoid misreporting a transient
    failure as 'queue unknown'."""
    import time
    for attempt in range(attempts):
        try:
            done = subprocess.run(["squeue", "-h", "-o", "%i", "-u", getpass.getuser()], stdout=subprocess.PIPE,
                                  stderr=subprocess.PIPE, universal_newlines=True)
        except OSError:
            return None
        if done.returncode == 0:
            return set(done.stdout.split())
        if attempt + 1 < attempts:
            time.sleep(wait)
    print(LOG + "squeue failed %d times: %s" % (attempts, done.stderr.strip()[:120]))
    return None


def _jobid(rundir):
    marker = rundir / ".jobid"
    return marker.read_text().strip() if marker.exists() else None


def _has_logs(rundir):
    return (rundir / "dmc.log").exists() or (rundir / "opt.log").exists() or bool(list(rundir.glob("slurm-*.out")))


def _dmc_state(meta, queue):
    """(state, jobid, blocks) of one DMC run: finished / running / queued / STOPPED / FAILED / LOST."""
    jobid = _jobid(meta["dir"])
    nblocks = _blocks_in(meta["scalar"]) if meta["scalar"].exists() else 0
    if nblocks and _run_finished(meta, nblocks):
        return "finished", jobid, nblocks
    if queue is None:
        return ("unfinished?" if nblocks else "no output (queue unknown)"), jobid, nblocks
    if jobid in queue:
        return ("running" if nblocks else "queued"), jobid, nblocks
    if nblocks:
        return "STOPPED", jobid, nblocks               # left the queue before the last block
    if jobid is None and not _has_logs(meta["dir"]):
        return "not submitted", jobid, nblocks         # generated but never sent to Slurm: `submit` will send it
    return ("FAILED" if _has_logs(meta["dir"]) else "LOST"), jobid, nblocks


def _opt_state(optdir, queue):
    from .runs import opt_finished
    jobid = _jobid(optdir)
    if opt_finished(optdir):
        return "finished", jobid
    if queue is None:
        return "unfinished?", jobid
    if jobid in queue:
        return "running/queued", jobid
    if jobid is None and not _has_logs(optdir):
        return "not submitted", jobid
    return ("FAILED" if _has_logs(optdir) else "LOST"), jobid


def status(cfg):
    """Optimisations, then one line per DMC run.  States: finished, running, queued, STOPPED (left the queue with a
    partial result), FAILED (has logs but no output), LOST (never produced anything and is no longer in the queue)."""
    queue = _queued_ids()
    if queue is None:
        print(LOG + "squeue not available: cannot tell queued from lost runs")
    counts = {}
    for optdir in sorted((cfg.run_dir / "opt").glob("*")):
        state, jobid = _opt_state(optdir, queue)
        counts["opt " + state] = counts.get("opt " + state, 0) + 1
        print("opt  %-30s %-14s job %s" % (optdir.name, state, jobid or "-"))
    for meta in _dmc_runs(cfg):
        state, jobid, nblocks = _dmc_state(meta, queue)
        counts[state] = counts.get(state, 0) + 1
        print("dmc  %-34s %-12s %5d / %-5d blocks  job %s" % (meta["dir"].name, state, nblocks, meta["blocks"], jobid or "-"))
    print("\nsummary: " + ", ".join("%s %d" % (k, v) for k, v in sorted(counts.items())))


def lost_runs(cfg):
    """Runs that left the queue without finishing.  Returns (needing_rerun, stopped_partial); both are lists of
    (kind, directory, state, jobid, blocks).  needing_rerun = FAILED/LOST (no output at all)."""
    queue = _queued_ids()
    if queue is None:
        raise RuntimeError("squeue is not available here; run this on the cluster login node")
    rerun, partial = [], []
    for optdir in sorted((cfg.run_dir / "opt").glob("*")):
        state, jobid = _opt_state(optdir, queue)
        if state in ("FAILED", "LOST"):
            rerun.append(("opt", optdir, state, jobid, 0))
    for meta in _dmc_runs(cfg):
        state, jobid, nblocks = _dmc_state(meta, queue)
        if state in ("FAILED", "LOST"):
            rerun.append(("dmc", meta["dir"], state, jobid, 0))
        elif state == "STOPPED":
            partial.append(("dmc", meta["dir"], state, jobid, nblocks))
    return rerun, partial


def lost_by_node(rerun):
    """Group the failed jobs by (state, exit code, node) using sacct; this finds a broken node at a glance."""
    ids = [jobid for _, _, _, jobid, _ in rerun if jobid]
    if not ids:
        return {}
    done = subprocess.run(["sacct", "-j", ",".join(ids), "-X", "-n", "-P", "--format=JobID,State,ExitCode,NodeList"],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if done.returncode != 0:
        raise RuntimeError("sacct failed: " + done.stderr.strip()[:120])
    groups = {}
    for line in done.stdout.splitlines():
        parts = line.split("|")
        if len(parts) == 4:
            key = (parts[1].split()[0], parts[2], parts[3])
            groups[key] = groups.get(key, 0) + 1
    return groups


def report_lost(cfg, nodes=False):
    rerun, partial = lost_runs(cfg)
    if nodes:
        groups = lost_by_node(rerun)
        print("%d run(s) with no output; sacct says (count, state, exit code, node):" % len(rerun))
        for (state, code, node), count in sorted(groups.items(), key=lambda kv: -kv[1]):
            print("   %4d  %-10s %-6s %s" % (count, state, code, node))
        print("A node that dominates the list is broken: report it and exclude it (--exclude=<node> in extra_sbatch).\n"
              "Exit 127 = a program was not found on PATH; exit 1 with no files = the node could not even write the log.")
        return rerun, partial
    print("%d run(s) left the queue WITHOUT any output (FAILED = logs exist, LOST = nothing was ever written):" % len(rerun))
    for kind, path, state, jobid, _ in rerun:
        print("   %-6s %-40s job %s   -> sacct -j %s --format=JobID,State,ExitCode,Elapsed,NodeList" % (state, path.name, jobid, jobid))
    print("%d run(s) STOPPED with a partial result (killed or timed out; `collect --partial` can use them):" % len(partial))
    for kind, path, state, jobid, nblocks in partial:
        print("   %-40s job %s, %d blocks" % (path.name, jobid, nblocks))
    if rerun:
        print("\nFind the cause first (sacct above; `df -h` / `quota`; the slurm-*.out file in a failed directory), then:\n"
              "   python3 -m qmcflow submit --cluster <profile> --retry-lost")
    return rerun, partial


def clear_lost(cfg):
    """Prepare FAILED/LOST runs (no output) for resubmission: leftover files are moved to failed-<jobid>/ (kept as
    evidence) and the .jobid marker is removed, so generate/submit treat the directory as new.  Returns the count."""
    import shutil
    rerun, _ = lost_runs(cfg)
    keep = set(["job.sh", "dmc.xml.in", "opt.xml", "meta.json", ".jobid"])
    for kind, path, state, jobid, _ in rerun:
        dest = path / ("failed-%s" % (jobid or "unknown"))
        for entry in sorted(path.iterdir()):
            if entry.name in keep or entry.is_symlink() or entry.is_dir() or entry.name.startswith("failed-"):
                continue
            dest.mkdir(exist_ok=True)
            shutil.move(str(entry), str(dest / entry.name))
        marker = path / ".jobid"
        if marker.exists():
            marker.unlink()
    return len(rerun)


def _run_finished(meta, nblocks):
    """A run is finished if QMCPACK reported success or all requested production blocks are there."""
    try:
        with open(str(meta["dir"] / "dmc.log"), errors="replace") as handle:
            if "QMCPACK execution completed successfully" in handle.read():
                return True
    except IOError:
        pass
    return nblocks >= meta["blocks"]


def collect(cfg, csv_name="results.csv", include_partial=False):
    """Run qmca on every production file and write results.csv (system, scheme, tau, energy, ...).

    Only FINISHED runs are used unless include_partial is set (progress snapshots).  A run whose qmca analysis fails is
    skipped with a warning instead of aborting the whole collection (e.g. a file being written at that moment)."""
    limit = cfg.s("optimization", "max_variance_ratio", float)
    rows = []
    n_partial = n_failed = 0
    for meta in _dmc_runs(cfg):
        if not meta["scalar"].exists():
            continue
        nblocks = _blocks_in(meta["scalar"])
        if nblocks <= meta["equil_blocks"] + 20:
            print(LOG + "skip %s: only %d blocks" % (meta["dir"].name, nblocks))
            continue
        finished = _run_finished(meta, nblocks)
        if not finished and not include_partial:
            n_partial += 1
            continue
        try:
            res = run_qmca(cfg, [meta["scalar"]], meta["equil_blocks"])[0]
        except Exception as exc:
            n_failed += 1
            print(LOG + "WARNING skip %s: qmca failed (%s)" % (meta["dir"].name, str(exc).strip().splitlines()[-1][:100]))
            continue
        flag = "  <-- variance/|E| high" if res["ratio"] > limit else ""
        if not finished:
            flag += "  [PARTIAL: %d of %d blocks]" % (nblocks, meta["blocks"])
        print("%-38s E = %.6f +/- %.6f   ratio %.4f   (%d blocks)%s"
              % (meta["dir"].name, res["e"], res["de"], res["ratio"], nblocks, flag))
        wall = _wall_seconds(meta["dir"] / "dmc.log")
        rows.append([meta["system"], meta["scheme"], meta["tau_label"], "%.10f" % res["e"],
                     "%.10f" % res["de"], "%.6f" % res["v"], "%.5f" % res["ratio"], nblocks,
                     meta.get("replica", 1), "" if wall is None else "%.1f" % wall, meta.get("nodes", 1)])
    if n_partial:
        print(LOG + "%d unfinished run(s) not included (use `collect --partial` for a progress snapshot)" % n_partial)
    if n_failed:
        print(LOG + "%d run(s) skipped because qmca failed on them" % n_failed)
    out = cfg.root / csv_name
    with open(str(out), "w") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["system", "scheme", "tau", "energy", "error", "variance", "ratio", "blocks", "replica", "wall_s", "nodes"])
        writer.writerows(rows)
    print(LOG + "wrote %s (%d runs)" % (out, len(rows)))
    return out


def _spike_stats(scalar):
    """Block-energy spike statistics of one scalar.dat: robust sigma, spike blocks (> 8 robust sigmas), bias they cause."""
    import statistics
    with open(str(scalar)) as handle:
        header = handle.readline().split()[1:]
        column = header.index("LocalEnergy")
        rows = [line.split() for line in handle if line.strip() and not line.startswith("#")]
    energies = [float(r[column]) for r in rows]
    med = statistics.median(energies)
    mad = statistics.median([abs(e - med) for e in energies]) * 1.4826 or 1e-12
    dev = sorted(((abs(e - med) / mad, i, e) for i, e in enumerate(energies)), reverse=True)
    spikes = [d for d in dev if d[0] > 8]
    # shift of the run mean caused by the spike blocks (relative to the median): what removing them would change
    bias = sum(e - med for _, _, e in spikes) / float(len(energies))
    return {"scalar": scalar, "n": len(energies), "median": med, "mad": mad, "dev": dev, "spikes": spikes, "bias": bias}


def inspect(rundir, nshow=6):
    """Look for spikes in a run's block energies (e.g. the locality approximation is known to be unstable at times)."""
    path = Path(rundir)
    scalar = next(iter(sorted(path.glob("dmc.s*.scalar.dat"))[-1:]), None)
    if scalar is None:
        raise FileNotFoundError("no dmc.s*.scalar.dat in %s" % path)
    st = _spike_stats(scalar)
    print("%s: %d blocks, median E = %.6f Ha, robust sigma of block energies = %.2e Ha" % (scalar.name, st["n"], st["median"], st["mad"]))
    print("largest deviations (block index, energy, deviation in robust sigmas):")
    for score, i, e in st["dev"][:nshow]:
        print("   block %5d   E = %.6f   %6.1f sigma" % (i, e, score))
    n_bad = len(st["spikes"])
    print("blocks beyond 8 robust sigmas: %d of %d%s" % (n_bad, st["n"],
          "   -> spikes: biases the run mean by %+.2e Ha; re-run this point with another seed (replica)" % st["bias"] if n_bad else ""))
    if n_bad:
        idx = sorted(i for _, i, _ in st["spikes"])
        print("spike blocks: %s%s" % (", ".join(str(i) for i in idx[:20]), " ..." if len(idx) > 20 else ""))
        print("(consecutive spike blocks = an excursion of the whole population, typical of the locality approximation's instability)")


def inspect_all(cfg):
    """One line per DMC run that has spike blocks; the mean shift they cause is what to compare with the error bar."""
    found = 0
    print("%-36s %7s %7s %14s" % ("run", "blocks", "spikes", "mean shift [Ha]"))
    for meta in _dmc_runs(cfg):
        if not meta["scalar"].exists():
            continue
        st = _spike_stats(meta["scalar"])
        if st["spikes"]:
            found += 1
            print("%-36s %7d %7d %14.2e" % (meta["dir"].name, st["n"], len(st["spikes"]), st["bias"]))
    print("%d run(s) with spike blocks.  Re-run those points with another seed (replica); do not delete blocks." % found)
