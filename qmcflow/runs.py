"""Create run directories and Slurm scripts, and submit them.

Directory layout produced under [paths] run_dir:

    opt/<system>_dla-<yes|no>/            opt.xml, job.sh, (outputs)      one per system and DLA setting
    dmc/<system>_<scheme>_tau<tau>/       dmc.xml.in, meta.json, job.sh   one per (system, scheme, tau)

Every run directory gets symbolic links to everything in common_dir (orbitals, wavefunction XML,
pseudopotentials), so the XML files can refer to them by bare file name.
"""
import json
import math
import subprocess
from pathlib import Path

from .render import render, render_file
from . import wavefunction
from .schemes import scheme_settings

LOG_PREFIX = "[qmcflow] "


def _link_common(cfg, rundir):
    if not cfg.common_dir.is_dir():
        raise FileNotFoundError("common directory %s does not exist" % cfg.common_dir)
    for item in sorted(cfg.common_dir.iterdir()):
        dest = rundir / item.name
        if not (dest.exists() or dest.is_symlink()):
            dest.symlink_to(item.resolve())


def _job_script(cfg, name, nodes, walltime, rundir, body):
    extra = []
    if cfg.c("partition"):
        extra.append("--partition=" + cfg.c("partition"))
    extra += cfg.c_lines("extra_sbatch")
    values = {
        "JOBNAME": name,
        "NODES": nodes,
        "RANKS": cfg.c("ranks_per_node", int),
        "THREADS": cfg.c("threads_per_rank", int),
        "WALLTIME": walltime,
        "SBATCH_EXTRA": "\n".join("#SBATCH " + e for e in extra),
        "MODULES": "\n".join("module add " + m for m in cfg.c_lines("modules")),
        # shell lines run at the start of every job, e.g. "source /home/me/qmc/activate.sh": jobs must not depend on the
        # environment of the shell that submitted them
        "SETUP": "\n".join(cfg.c_lines("setup")),
        "RUNDIR": rundir,
        "BODY": body,
    }
    return render_file(cfg.root / "templates" / "job.sh.tpl", values)


def _write(path, text, executable=False):
    path.write_text(text)
    if executable:
        path.chmod(0o755)


def _preflight(cfg, need_qmca=False):
    """Shell lines that stop a job at once, with a readable message, if a required program is missing."""
    import shlex
    lines = []
    for key, needed in (("qmcpack", True), ("qmca", need_qmca)):
        if needed:
            first = shlex.split(cfg.s("paths", key))[0]
            lines.append('command -v %s >/dev/null || { echo "[qmcflow] %s not found on PATH: $PATH" >&2; exit 127; }'
                         % (shlex.quote(first) if hasattr(shlex, "quote") else first, key))
    return "\n".join(lines)


def _run_line(cfg, xml, log):
    launcher = cfg.c("launcher") or "srun"
    return "%s %s %s > %s 2>&1" % (launcher, cfg.s("paths", "qmcpack"), xml, log)


def _pseudo(cfg, system):
    """<pseudo> lines for the elements that are actually in `system` (QMCPACK aborts on an unused element)."""
    structure = cfg.common_dir / (system + ".structure.xml")
    if not structure.exists():
        raise FileNotFoundError("%s missing: run prepare_orbitals.py first" % structure)
    return cfg.pseudo_block(elements=wavefunction.ion_species(structure))


def _walltime_seconds(text):
    """Slurm time 'MM:SS', 'HH:MM:SS' or 'D-HH:MM:SS' -> seconds."""
    days = 0
    if "-" in text:
        d, text = text.split("-", 1)
        days = int(d)
    parts = [int(x) for x in text.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0)
    return days * 86400 + parts[0] * 3600 + parts[1] * 60 + parts[2]


def opt_finished(rundir):
    """True if the optimisation in `rundir` ended cleanly (QMCPACK prints this line only on success)."""
    log = rundir / "opt.log"
    if not log.exists():
        return False
    with open(str(log), errors="replace") as handle:
        return "QMCPACK execution completed successfully" in handle.read()


def _opt_loops(cfg, values, subset):
    """The optimisation loops: stage A (J1+J2 via variational_subset), stage B (all parameters)."""
    template = cfg.root / "templates" / "opt_loop.xml.tpl"
    o = lambda key, cast=str: cfg.s("optimization", key, cast)
    subset_line = '\n      <parameter name="variational_subset"> %s </parameter>' % subset
    stages = [("stage A, early iterations: J1+J2 only", o("stageA_init_iterations", int), o("stageA_init_minwalkers"), subset_line),
              ("stage A: J1+J2 only", o("stageA_iterations", int), o("minwalkers"), subset_line)]
    if cfg.s("jastrow", "three_body") == "yes":
        stages += [("stage B, early iterations: all parameters (J3 starts at zero)", o("stageB_init_iterations", int),
                    o("stageB_init_minwalkers"), ""),
                   ("stage B: all parameters", o("stageB_iterations", int), o("minwalkers"), "")]
    blocks = []
    for label, iterations, minwalkers, subset_param in stages:
        if iterations > 0:
            vals = dict(values, LABEL=label, ITER=iterations, MINW=minwalkers, SUBSET_LINE=subset_param)
            blocks.append(render_file(template, vals))
    return "\n".join(blocks)


def make_opt_run(cfg, system, dla):
    """One Jastrow optimisation directory.  Returns the directory."""
    wf_file = cfg.common_dir / (system + ".wf.xml")
    if not wf_file.exists():
        raise FileNotFoundError("%s missing: run `python3 -m qmcflow prepwf` first" % wf_file)
    subset = wavefunction.j12_subset(wf_file)
    rundir = cfg.run_dir / "opt" / ("%s_dla-%s" % (system, dla))
    rundir.mkdir(parents=True, exist_ok=True)
    _link_common(cfg, rundir)
    nodes = cfg.c("nodes_opt", int)
    walkers = cfg.total_cores(nodes) * cfg.s("optimization", "walkers_per_core", int)
    samples = cfg.s("optimization", "samples", int)
    blocks = int(math.ceil(float(samples) / walkers))          # steps = 1  ->  samples <= walkers*blocks
    values = {
        "SYS": system, "DLA": dla, "PSEUDO": _pseudo(cfg, system), "J12_IDS": subset,
        "OPT_WALKERS": walkers, "OPT_BLOCKS": blocks, "OPT_SAMPLES": samples,
        "OPT_SUBSTEPS": cfg.s("optimization", "substeps", int),
        "OPT_TIMESTEP": cfg.s("optimization", "timestep", float),
        "OPT_WARMUP": cfg.s("optimization", "warmupsteps", int),
    }
    values["OPT_LOOPS"] = _opt_loops(cfg, values, subset)
    _write(rundir / "opt.xml", render_file(cfg.root / "templates" / "opt.xml.tpl", values))
    body = _preflight(cfg) + "\n" + _run_line(cfg, "opt.xml", "opt.log")
    _write(rundir / "job.sh",
           _job_script(cfg, "opt_%s_%s" % (system, dla), nodes, cfg.c("walltime_opt"), rundir, body), True)
    return rundir


def make_dmc_run(cfg, system, scheme, tau, replica=0, replicas=1):
    """One DMC directory (input is completed at run time, once the optimised wavefunction exists)."""
    variant = cfg.s("study", "tmove_variant")
    sw = scheme_settings(scheme, variant)
    suffix = "" if replicas == 1 else "_r%02d" % (replica + 1)
    rundir = cfg.run_dir / "dmc" / ("%s_%s_tau%s%s" % (system, scheme, tau, suffix))
    rundir.mkdir(parents=True, exist_ok=True)
    _link_common(cfg, rundir)

    nodes = cfg.c("nodes_dmc", int)
    # Seeds: QMCPACK gives every thread of every rank one prime, starting at index (seed mod 1024) of a prime list.
    # Replicas must use disjoint windows, otherwise threads of different replicas get IDENTICAL random streams.
    window = nodes * cfg.c("ranks_per_node", int) * (cfg.c("threads_per_rank", int) + 2)
    if replicas * window > 1024:
        raise ValueError("%d replicas x %d primes per run exceed QMCPACK's 1024 seed offsets; use at most %d replicas "
                         "(or fewer threads per run)" % (replicas, window, 1024 // window))
    seed = replica * window
    walltime = cfg.c("walltime_dmc")
    margin = cfg.s("dmc", "stop_margin", int, fallback="900")
    max_seconds = max(60, _walltime_seconds(walltime) - margin)
    walkers = cfg.total_cores(nodes) * cfg.s("dmc", "walkers_per_core", int)
    block_time = cfg.s("dmc", "block_time", float)
    pre_tau = max(cfg.s("dmc", "pre_tau", float), float(tau))   # never go *below* the production tau
    steps = max(1, int(round(block_time / float(tau))))
    pre_steps = max(1, int(round(block_time / pre_tau)))
    values = {
        "SYS": system, "SCHEME": scheme, "DLA": sw["dla"], "TMOVE": sw["tmove"], "TAU": tau,
        "PSEUDO": _pseudo(cfg, system), "WALKERS": walkers, "SEED": seed, "MAX_SECONDS": max_seconds,
        "VMC_WARMUP": cfg.s("dmc", "vmc_warmup", int),
        "BRANCHING": cfg.s("dmc", "branching"),
        "PRE_TAU": pre_tau, "PRE_STEPS": pre_steps, "PRE_BLOCKS": cfg.s("dmc", "pre_blocks", int),
        "STEPS": steps, "BLOCKS": cfg.s("dmc", "blocks", int),
        "EQUIL_BLOCKS": cfg.s("dmc", "equil_blocks", int),
    }
    text = render_file(cfg.root / "templates" / "dmc.xml.tpl", values, keep=("WFN",))
    _write(rundir / "dmc.xml.in", text)
    meta = {"system": system, "scheme": scheme, "tau": float(tau), "tau_label": tau,
            "dla": sw["dla"], "tmove": sw["tmove"], "production_series": 2,
            "equil_blocks": values["EQUIL_BLOCKS"], "blocks": values["BLOCKS"], "steps": steps,
            "walkers": walkers, "opt_dir": "opt/%s_dla-%s" % (system, sw["dla"]),
            "replica": replica + 1, "seed": seed, "nodes": nodes, "max_seconds": max_seconds,
            "pre_blocks": values["PRE_BLOCKS"], "pre_steps": pre_steps, "block_time": block_time}
    _write(rundir / "meta.json", json.dumps(meta, indent=2) + "\n")

    optdir = cfg.run_dir / "opt" / ("%s_dla-%s" % (system, sw["dla"]))
    body = "\n".join([
        _preflight(cfg, need_qmca=True),
        # choose the best optimised wavefunction and complete dmc.xml (see analysis.pickwf)
        "PYTHONPATH=%s python3 -m qmcflow --root %s --config %s pickwf --optdir %s --template dmc.xml.in --out dmc.xml"
        % (cfg.root, cfg.root, cfg.study_file, optdir),
        _run_line(cfg, "dmc.xml", "dmc.log"),
    ])
    _write(rundir / "job.sh",
           _job_script(cfg, "dmc_%s_%s_%s%s" % (system, scheme, tau, suffix), nodes, walltime,
                       rundir, body), True)
    return rundir


def _sbatch(rundir, extra_args=()):
    """Submit job.sh in `rundir`; remember the job id in .jobid.  Returns the id."""
    done = subprocess.run(["sbatch", "--parsable"] + list(extra_args) + ["job.sh"], cwd=str(rundir),
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if done.returncode != 0:
        raise RuntimeError("sbatch failed in %s: %s" % (rundir, done.stderr.strip()))
    jobid = done.stdout.strip().split(";")[0]
    (rundir / ".jobid").write_text(jobid + "\n")
    return jobid


def _existing_jobid(rundir):
    marker = rundir / ".jobid"
    return marker.read_text().strip() if marker.exists() else None


def generate(cfg, submit=False, dependencies=True):
    """Create every run directory; optionally submit (optimisations first, DMC afterok)."""
    systems = cfg.s("study", "systems", "list")
    schemes = cfg.s("study", "schemes", "list")
    taus = cfg.s("study", "taus", "list")
    variant = cfg.s("study", "tmove_variant")
    dla_values = sorted({scheme_settings(s, variant)["dla"] for s in schemes})

    opt_ids = {}
    replicas = cfg.s("dmc", "replicas", int, fallback="1")
    n_opt = n_dmc = skipped = frozen = 0
    for system in systems:
        for dla in dla_values:
            rundir = cfg.run_dir / "opt" / ("%s_dla-%s" % (system, dla))
            if _existing_jobid(rundir) or opt_finished(rundir):
                frozen += 1                                  # already submitted/finished: never rewritten
            else:
                rundir = make_opt_run(cfg, system, dla)
            n_opt += 1
            if opt_finished(rundir):
                opt_ids[(system, dla)] = None          # nothing to submit, nothing to wait for
                skipped += 1
            elif submit:
                opt_ids[(system, dla)] = _existing_jobid(rundir) or _sbatch(rundir)
    for system in systems:
        for scheme in schemes:
            dla = scheme_settings(scheme, variant)["dla"]
            for tau in taus:
                for replica in range(replicas):
                    # A first-pass run (no suffix, seed 0) counts as replica 1 when more replicas are requested.
                    first_pass = cfg.run_dir / "dmc" / ("%s_%s_tau%s" % (system, scheme, tau))
                    if replicas > 1 and replica == 0 and _existing_jobid(first_pass):
                        n_dmc += 1
                        continue
                    suffix = "" if replicas == 1 else "_r%02d" % (replica + 1)
                    rundir = cfg.run_dir / "dmc" / ("%s_%s_tau%s%s" % (system, scheme, tau, suffix))
                    if _existing_jobid(rundir):
                        frozen += 1
                        n_dmc += 1
                        continue                                 # submitted before: never rewritten
                    rundir = make_dmc_run(cfg, system, scheme, tau, replica, replicas)
                    n_dmc += 1
                    if submit:
                        args = []
                        if dependencies and opt_ids.get((system, dla)):
                            args.append("--dependency=afterok:" + opt_ids[(system, dla)])
                        _sbatch(rundir, args)
    if skipped:
        print(LOG_PREFIX + "%d optimisation(s) already finished: not resubmitted, DMC jobs do not wait for them" % skipped)
    if frozen:
        print(LOG_PREFIX + "%d run directories were already submitted and were left untouched "
              "(delete their .jobid file to regenerate/resubmit one)" % frozen)
    print(LOG_PREFIX + "%d optimisation and %d DMC directories under %s (%s)"
          % (n_opt, n_dmc, cfg.run_dir, "submitted" if submit else "dry run: nothing submitted"))
    return n_opt, n_dmc
