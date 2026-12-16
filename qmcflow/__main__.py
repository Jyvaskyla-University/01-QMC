"""Command line:  python3 -m qmcflow <command> [options]   (run from the project directory)

    doctor                            check software, inputs and checksums (run this first, and after any change)
    prepwf                            common/<system>.wfj.xml (+ .structure.xml) -> common/<system>.wf.xml with J1/J2/J3
    generate --cluster oberon|ariel   create all run directories and job scripts (nothing submitted)
    submit   --cluster oberon|ariel   same, then sbatch (optimisations first, DMC runs afterok)
    status                            state of every run: finished / running / queued / STOPPED / FAILED / LOST
    lost                              runs that left the queue without finishing, with the sacct command for each
    submit ... --retry-lost           first reset FAILED/LOST runs (no output) so that they are submitted again
    collect [--partial]               run qmca on all FINISHED runs -> results.csv (--partial: also unfinished, for progress checks) (results_<tag>.csv for config.<tag>.ini)
    fit [--deg 2] [--taumax X] [--totals]   tau -> 0 extrapolation, compared with the paper (replicas are combined)
    plan --eint-mev 2                 sampling needed for a target error on the FINAL tau->0 interaction energy (recommended)
    plan [--target 5e-5]              runs needed for a target error on each total energy (finer-grained, per tau)
    inspect <run directory> | --all   look for energy spikes in one DMC run, or list every run that has some
    pickwf ...                        internal: used inside the DMC job scripts

Global option --config config.smoke.ini selects a different study file (e.g. the tiny smoke test).
"""
import argparse
import sys
from pathlib import Path

from . import analysis, doctor, fitting, planning, runs, wavefunction
from .config import Config


def prepwf(cfg):
    """Write common/<system>.wf.xml (determinant from the converter + Jastrow factors from config.ini)."""
    for system in cfg.s("study", "systems", "list"):
        wfj, struct = cfg.common_dir / (system + ".wfj.xml"), cfg.common_dir / (system + ".structure.xml")
        out = cfg.common_dir / (system + ".wf.xml")
        j = lambda key, cast: cfg.s("jastrow", key, cast)
        wavefunction.build_wavefunction(
            wfj, struct, out,
            j1=(j("j1_size", int), j("j1_rcut", float)), j2=(j("j2_size", int), j("j2_rcut", float)),
            j3=(j("j3_isize", int), j("j3_esize", int), j("j3_rcut", float)),
            with_j3=cfg.s("jastrow", "three_body") == "yes")
        print("wrote %s  (stage-A subset: %s)" % (out.name, wavefunction.j12_subset(out)))


def main(argv=None):
    parser = argparse.ArgumentParser(prog="qmcflow", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", default=str(Path(__file__).resolve().parent.parent),
                        help="project directory (contains config.ini)")
    parser.add_argument("--config", default="config.ini",
                        help="study file inside the project directory (default config.ini; try config.smoke.ini)")
    sub = parser.add_subparsers(dest="command")
    sub.required = True
    for name in ("generate", "submit"):
        p = sub.add_parser(name)
        p.add_argument("--cluster", required=True, help="profile in clusters/<name>.ini")
        if name == "submit":
            p.add_argument("--no-dependency", action="store_true",
                           help="do not make DMC jobs wait for the optimisation job")
            p.add_argument("--retry-lost", action="store_true",
                           help="reset runs that left the queue with no output (FAILED/LOST) and submit them again")
    sub.add_parser("doctor")
    sub.add_parser("prepwf")
    sub.add_parser("status")
    p = sub.add_parser("lost")
    p.add_argument("--nodes", action="store_true", help="summarise the failures by exit code and node (needs sacct)")
    p = sub.add_parser("collect")
    p.add_argument("--partial", action="store_true", help="also include unfinished runs (progress snapshot)")
    p = sub.add_parser("fit")
    p.add_argument("--csv", default=None, help="default: results.csv, or results_<tag>.csv for config.<tag>.ini")
    p.add_argument("--deg", type=int, default=2)
    p.add_argument("--taumax", type=float)
    p.add_argument("--totals", action="store_true")
    p = sub.add_parser("plan")
    p.add_argument("--csv", default=None)
    p.add_argument("--target", type=float, default=5e-5, help="target error on each total energy in Ha (default 5e-5)")
    p.add_argument("--budget", type=float, default=None, help="available node-hours, to compare with the estimate")
    p.add_argument("--eint-mev", type=float, default=None, help="target error (meV) on the extrapolated interaction energy")
    p.add_argument("--deg", type=int, default=2)
    p.add_argument("--taumax", type=float, default=None)
    p.add_argument("--schemes", nargs="+", default=None)
    p.add_argument("--max-hours", type=float, default=20.0, help="longest single DMC job you want (hours)")
    p = sub.add_parser("inspect")
    p.add_argument("rundir", nargs="?")
    p.add_argument("--all", action="store_true", help="scan every DMC run")
    p = sub.add_parser("pickwf")
    p.add_argument("--optdir", required=True)
    p.add_argument("--template", required=True)
    p.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    if args.command in ("generate", "submit"):
        cfg = Config(args.root, args.cluster, args.config)
        if getattr(args, "retry_lost", False):
            print("reset %d lost/failed run(s) for resubmission" % analysis.clear_lost(cfg))
        runs.generate(cfg, submit=(args.command == "submit"),
                      dependencies=not getattr(args, "no_dependency", False))
    else:
        cfg = Config(args.root, None, args.config)
        if args.command == "doctor":
            return doctor.run(cfg)
        elif args.command == "prepwf":
            prepwf(cfg)
        elif args.command == "status":
            analysis.status(cfg)
        elif args.command == "lost":
            analysis.report_lost(cfg, args.nodes)
        elif args.command == "collect":
            analysis.collect(cfg, cfg.results_csv, args.partial)
        elif args.command == "fit":
            path = Path(args.csv or cfg.results_csv)
            fitting.report(path if path.is_absolute() else cfg.root / path, args.deg, args.taumax, args.totals)
        elif args.command == "plan":
            path = Path(args.csv or cfg.results_csv)
            path = path if path.is_absolute() else cfg.root / path
            if args.eint_mev:
                planning.eint_design(cfg, path, args.eint_mev, args.deg, args.taumax, args.schemes, args.max_hours)
            else:
                planning.report(path, args.target, args.budget)
        elif args.command == "inspect":
            if args.all:
                analysis.inspect_all(cfg)
            elif args.rundir:
                analysis.inspect(args.rundir)
            else:
                parser.error("inspect needs a run directory or --all")
        elif args.command == "pickwf":
            analysis.pickwf(cfg, args.optdir, args.template, args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
