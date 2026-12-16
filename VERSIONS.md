# Versions

| component | version | how it is pinned |
|---|---|---|
| QMCPACK | v4.4.0, commit `2601d62e353934f1526cab1f67f30b6672b7c76f` | `scripts/bootstrap.sh` checks the commit |
| Python 3.12.16, numpy 2.5.5, scipy 1.18.1, h5py 3.16.0, matplotlib 3.10.9, pytest 9.2.0, **PySCF 2.15.1** | conda-forge builds valid for glibc 2.17 | `conda-linux-64.lock` |
| GCC 15.3.0, CMake, HDF5 2.2.0, Boost 1.92, libxml2, FFTW, OpenBLAS | exact builds | `conda-linux-64.lock` (glibc-2.17 sysroot) |
| Nexus 2.4.0 (`qmca`) | pip, `--no-deps` | `requirements-nexus.txt` |
| (pip-only alternative: numpy 2.5.4, h5py 3.16.0, PySCF 2.15.0) | modern glibc only | `requirements.txt` |
| micromamba | latest release (not pinned; it only installs the lock) | – |

Verification environment (all executed): Ubuntu 24.04, GCC 13.3 (apt) for the full QMCPACK build and runs; the conda
toolchain above for configure + `convert4qmc` build (binary needs at most glibc 2.16, output identical to the apt build).

Source of the physics settings: github.com/zenandrea/DMC-reproducibility (geometries, ccECP files, Nexus scripts).
Data in this project: `MANIFEST.sha256` (checked by `python3 -m qmcflow doctor`).

PySCF 2.15.0 (pip, used in most verification runs) and 2.15.1 (conda, the locked one) give identical LDA-PZ energies on the
authors' water and methane geometries (-17.14675940 and -7.99899736 Ha, density fitting).
