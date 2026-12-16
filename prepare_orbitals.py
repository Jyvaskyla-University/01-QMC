#!/usr/bin/env python3
"""Step 0 -- single-determinant orbitals for QMCPACK (run once, on the login node or a short job).

Setup requested by the paper (Della Pia et al., J. Chem. Phys. 163, 104110): ccECP pseudopotentials,
ccECP-cc-pVTZ basis, DFT with the Perdew-Zunger LDA, one closed-shell determinant.  The authors' QMCPACK runs
(Nexus script in their repository) used PySCF RKS with density fitting (df_fitting=True), hence --density-fit is
the default here; use --no-density-fit for exact integrals.

Inputs   geometries/<system>.xyz   (Angstrom; the paper's own files are already in geometries/)
         geometries/<other>.xyz optional extra systems, e.g. dimer_far.xyz for the size-consistency test
Derived  geometries/water.xyz, methane.xyz   cut out of the dimer with the SAME coordinates
         (each H goes to its nearest O/C atom)
Outputs  common/<system>.h5, .structure.xml, .wfj.xml ...   (PySCF export + convert4qmc)

Examples
    python3 prepare_orbitals.py --qmcpack-src ~/qmcpack --convert4qmc ~/qmcpack/build/bin/convert4qmc
    python3 prepare_orbitals.py --systems water        # one system only

Verified against PySCF 2.15: basis='ccecp-ccpvtz', ecp='ccecp', xc='lda,pz' (= libxc LDA_X + LDA_C_PZ);
QMCPACK's PyscfToQmcpack.savetoqmcpack(mol, mf, title) writes <title>.h5 and prints the follow-up command
`convert4qmc -orbitals <title>.h5` (the manual's older '-pyscf' spelling is no longer listed in its usage).
"""
import argparse
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FRAGMENT_OF_HEAVY_ATOM = {"O": "water", "C": "methane"}


def read_xyz(path):
    lines = [l.split() for l in Path(path).read_text().splitlines() if l.strip()]
    natoms = int(lines[0][0])
    atoms = [(l[0].capitalize(), float(l[1]), float(l[2]), float(l[3])) for l in lines[2:2 + natoms]]
    if len(atoms) != natoms:
        raise ValueError("%s: expected %d atoms, found %d" % (path, natoms, len(atoms)))
    return atoms


def write_xyz(path, atoms, comment):
    with open(str(path), "w") as handle:
        handle.write("%d\n%s\n" % (len(atoms), comment))
        for sym, x, y, z in atoms:
            handle.write("%-2s %16.10f %16.10f %16.10f\n" % (sym, x, y, z))


def _dist(a, b):
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a[1:], b[1:])))


def split_dimer(atoms):
    """{'water': [...], 'methane': [...]}: every H belongs to the nearest heavy atom."""
    heavy = [i for i, a in enumerate(atoms) if a[0] != "H"]
    for i in heavy:
        if atoms[i][0] not in FRAGMENT_OF_HEAVY_ATOM:
            raise ValueError("unexpected heavy atom %s (only O and C are handled)" % atoms[i][0])
    groups = {i: [i] for i in heavy}
    for j, a in enumerate(atoms):
        if a[0] == "H":
            nearest = min(heavy, key=lambda i: _dist(a, atoms[i]))
            groups[nearest].append(j)
    return {FRAGMENT_OF_HEAVY_ATOM[atoms[i][0]]: [atoms[k] for k in sorted(idx)] for i, idx in groups.items()}


def ensure_geometries(systems, geomdir):
    dimer = geomdir / "dimer.xyz"
    for name in systems:
        target = geomdir / (name + ".xyz")
        if target.exists():
            continue
        if name in FRAGMENT_OF_HEAVY_ATOM.values() and dimer.exists():
            frag = split_dimer(read_xyz(dimer))
            write_xyz(target, frag[name], "%s cut out of dimer.xyz (same coordinates)" % name)
            print("derived %s from dimer.xyz (%d atoms)" % (target.name, len(frag[name])))
        else:
            raise FileNotFoundError("missing %s" % target)


def run_pyscf(name, xyz, outdir, basis, ecp, density_fit=True):
    from pyscf import gto, dft
    from PyscfToQmcpack import savetoqmcpack            # from <qmcpack>/src/QMCTools
    atoms = read_xyz(xyz)
    mol = gto.M(atom=[[a[0], a[1:]] for a in atoms], unit="Angstrom", basis=basis, ecp=ecp,
                spin=0, symmetry=False, verbose=3)       # symmetry off: PySCF must not re-orient the molecule
    mf = dft.RKS(mol)
    if density_fit:
        mf = mf.density_fit()
    mf.xc = "lda,pz"
    mf.conv_tol = 1e-10
    mf.kernel()
    if not mf.converged:
        raise RuntimeError("SCF did not converge for %s" % name)
    cwd = os.getcwd()
    os.chdir(str(outdir))
    try:
        savetoqmcpack(mol, mf, name)
    finally:
        os.chdir(cwd)
    print("%-8s valence electrons %d, E(LDA-PZ%s) = %.8f Ha"
          % (name, mol.nelectron, ", DF" if density_fit else "", mf.e_tot))


def run_convert(name, outdir, convert4qmc):
    cmd = [convert4qmc, "-orbitals", name + ".h5", "-prefix", name]
    print("running:", " ".join(cmd), "(in %s)" % outdir)
    subprocess.check_call(cmd, cwd=str(outdir))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--systems", nargs="+", default=["dimer", "methane", "water"])
    parser.add_argument("--qmcpack-src", help="QMCPACK source tree (for src/QMCTools/PyscfToQmcpack.py)")
    parser.add_argument("--convert4qmc", default=shutil.which("convert4qmc"),
                        help="path to convert4qmc; if absent the conversion step is skipped")
    parser.add_argument("--no-density-fit", dest="density_fit", action="store_false",
                        help="exact integrals instead of density fitting (the authors' QMCPACK runs used DF)")
    parser.add_argument("--basis", default="ccecp-ccpvtz")
    parser.add_argument("--ecp", default="ccecp")
    parser.add_argument("--geometries", default=str(ROOT / "geometries"))
    parser.add_argument("--outdir", default=str(ROOT / "common"))
    args = parser.parse_args()

    if args.qmcpack_src:
        sys.path.append(str(Path(args.qmcpack_src) / "src" / "QMCTools"))
    geomdir, outdir = Path(args.geometries), Path(args.outdir)
    outdir.mkdir(exist_ok=True)
    ensure_geometries(args.systems, geomdir)
    for name in args.systems:
        run_pyscf(name, geomdir / (name + ".xyz"), outdir, args.basis, args.ecp, args.density_fit)
        if args.convert4qmc:
            run_convert(name, outdir, args.convert4qmc)
        else:
            print("convert4qmc not found: run  convert4qmc -orbitals %s.h5 -prefix %s  in %s" % (name, name, outdir))
    print("\nNext: python3 -m qmcflow prepwf   (adds the Jastrow factors; needs <system>.wfj.xml and .structure.xml)")


if __name__ == "__main__":
    main()
