"""`python3 -m qmcflow doctor`: check software and inputs before anything is submitted.

[ OK ] fine   [WARN] works but something is missing for a later step   [FAIL] will stop the workflow
Also verifies MANIFEST.sha256 (checksums of the geometries and pseudopotential files shipped with the project).
"""
import hashlib
import importlib
import shlex
import shutil
import sys

LEVELS = {"ok": "[ OK ]", "warn": "[WARN]", "fail": "[FAIL]"}


def _first_token(command):
    parts = shlex.split(command)
    return shutil.which(parts[0]) if parts else None


def _sha256(path):
    digest = hashlib.sha256()
    with open(str(path), "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run(cfg):
    results = []

    def add(level, text):
        results.append(level)
        print("%s %s" % (LEVELS[level], text))

    # --- Python and modules ---------------------------------------------------------------
    ver = "%d.%d.%d" % sys.version_info[:3]
    add("ok" if sys.version_info >= (3, 5) else "fail", "Python %s (qmcflow needs >= 3.5)" % ver)
    for module, need in (("numpy", "`fit`"), ("pyscf", "prepare_orbitals.py"), ("h5py", "prepare_orbitals.py")):
        try:
            mod = importlib.import_module(module)
            add("ok", "%s %s" % (module, getattr(mod, "__version__", "")))
        except Exception:
            add("warn", "%s not importable here (needed for %s)" % (module, need))

    # --- programs ----------------------------------------------------------------------------
    for key, default, level, need in (("qmcpack", "qmcpack", "fail", "running the calculations"),
                                      ("qmca", "qmca", "fail", "wavefunction selection and results"),
                                      ("convert4qmc", "convert4qmc", "warn", "prepare_orbitals.py")):
        command = cfg.s("paths", key, fallback=default)
        found = _first_token(command)
        add("ok" if found else level, "%s: %s" % (key, found if found else "'%s' not found (needed for %s)" % (command, need)))
    add("ok" if shutil.which("sbatch") else "warn", "Slurm sbatch " + ("found" if shutil.which("sbatch") else "not found (fine for the 'local' profile)"))

    # --- inputs ------------------------------------------------------------------------------
    systems = cfg.s("study", "systems", "list")
    geomdir = cfg.root / "geometries"
    for system in systems:
        ok = (geomdir / (system + ".xyz")).exists()
        add("ok" if ok else "fail", "geometry geometries/%s.xyz" % system)
    for element, filename in cfg.study.items("pseudopotentials"):
        if element == "nrule":
            continue
        ok = (cfg.common_dir / filename.strip()).exists()
        add("ok" if ok else "fail", "pseudopotential common/%s" % filename.strip())
    for system in systems:
        for suffix, hint in ((".structure.xml", "prepare_orbitals.py"), (".wfj.xml", "prepare_orbitals.py"),
                             (".wf.xml", "python3 -m qmcflow prepwf")):
            exists = (cfg.common_dir / (system + suffix)).exists()
            add("ok" if exists else "warn", "common/%s%s%s" % (system, suffix, "" if exists else "  -> run " + hint))

    # --- every element of every system needs a configured pseudopotential ------------------------
    from .wavefunction import ion_species
    configured = set(e for e, _ in cfg.study.items("pseudopotentials") if e != "nrule")
    for system in systems:
        structure = cfg.common_dir / (system + ".structure.xml")
        if structure.exists():
            try:
                missing = sorted(set(x.lower() for x in ion_species(structure)) - configured)
            except Exception as exc:
                add("warn", "could not read species of %s: %s" % (structure.name, exc))
                continue
            add("fail" if missing else "ok", "pseudopotentials cover all elements of %s%s"
                % (system, " -- MISSING: " + ", ".join(missing) if missing else ""))

    # --- checksums ---------------------------------------------------------------------------
    manifest = cfg.root / "MANIFEST.sha256"
    if manifest.exists():
        bad, checked = [], 0
        for line in manifest.read_text().splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            digest, name = line.split(None, 1)
            target = cfg.root / name.strip()
            if target.exists():
                checked += 1
                if _sha256(target) != digest:
                    bad.append(name.strip())
        add("fail" if bad else "ok", "MANIFEST.sha256: %d files checked%s" % (checked, ", MISMATCH: " + ", ".join(bad) if bad else ""))
    else:
        add("warn", "MANIFEST.sha256 missing")

    nfail = results.count("fail")
    print("\n%d problem(s) that will stop the workflow, %d warning(s)." % (nfail, results.count("warn")))
    return 1 if nfail else 0
