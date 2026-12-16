<p align="center">
  <img src="docs/assets/msspec-gmres-ped_banner.svg" alt="MSSPEC GMRES PED" width="100%"/>
</p>

<p align="center">
[![Documentation](https://img.shields.io/badge/Docs-MkDocs_Material-indigo?logo=materialformkdocs)](https://medmo13.github.io/msspec-gmres-ped/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24024587.svg)](https://doi.org/10.5281/zenodo.24024587)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![Fortran + Python](https://img.shields.io/badge/Stack-Fortran%20%7C%20OpenMP%20%7C%20Python-teal)](docs/installation.md)
</p>

<p align="center"><strong>[Documentation Site](https://medmo13.github.io/msspec-gmres-ped/) · [GitHub Wiki](https://github.com/medmo13/msspec-gmres-ped/wiki) · [Installation](#installation) · [Quickstart](#quickstart) · [Verification](#verification) · [Citation](#citation)</strong></p>

---

## Overview

`msspec-gmres-ped` provides the spanning-tree preconditioned GMRES multiple-scattering solver (`algorithm='gmres'`) inside `MsSpec` together with the full reproducible benchmark suite across 100 test clusters (`p100`), Ag(001) size scaling up to `1,053` atoms (`b1`), `EDAC` comparisons, and experimental $\mathrm{Sb\,4d}$/Ag(111) site determination (`sbag`).

By pairing matrix-free GMRES Krylov iterations with an exact physics-informed spanning-tree preconditioner (`phd_gm_noso_nosp_nosym/axb_mat_ms_la.f`), the solver attains matrix-inversion accuracy while removing the $O(N^2 (\ell_{\max}+1)^4)$ memory ceiling and converging cases where perturbative series diverge.

## Key Capabilities

| Directory / Module | Role |
|---|---|
| `code/msspec_gmres/` | `MsSpec` integration exposing `algorithm='gmres'` and spanning-tree preconditioner |
| `platform/` | 100-cluster selection (`materials_100.csv`, `materials_v2.csv`, `materials_big.csv`), spectral-radius probe (`rho_probe.py`), and `Ag(001)`/`EDAC`/`Sb-Ag` drivers |
| `runs/` | Structured per-set CSV summaries (`rows.csv`) and wave-amplitude / cross-section archives (`result.npz`) |
| `analysis/` | Error metrics (`evaluate.py`), statistical summaries, size-convergence analysis, and plotting scripts |
| `PROTOCOL.md`, `DEVIATIONS.md`, `GRMES_MODULES.md` | Full study protocol, change log, and Fortran module documentation |

## Installation

```bash
cd code
python3 -m venv _venv && source _venv/bin/activate
pip install numpy scipy ase
./rebuild.sh
```

## Quickstart

Run the minimal Copper example (`code/examples/gmres_ped_cu.py`) or regression test:

```bash
PYTHONPATH=code/msspec_gmres/src python code/tests/test_tree_gmres.py
PYTHONPATH=code/msspec_gmres/src python code/examples/gmres_ped_cu.py
```

## Verification & Macro/Figure Reproduction

```bash
# Verify solver regression check (expects PASS)
PYTHONPATH=code/msspec_gmres/src python code/tests/test_tree_gmres.py

# Reproduce derived tables and figures from archived runs
python analysis/make_numbers_cpc.py
python analysis/plot_compact.py
python analysis/plot_b1.py
python analysis/plot_edac.py
python analysis/size_convergence.py
python analysis/equal_cost.py
python analysis/plot_sbag.py
```

## Documentation

- **[Documentation Site](https://medmo13.github.io/msspec-gmres-ped/)** — Run sets, tree preconditioner overview, and reproduction commands
- **[GitHub Wiki](https://github.com/medmo13/msspec-gmres-ped/wiki)** — Quick-reference topic index
- **[Zenodo Archive](https://doi.org/10.5281/zenodo.24024587)** — Permanent code and dataset archive

## Citation

```bibtex
@software{benaissa2026msspec_gmres_ped,
  author  = {Benaissa, Mohammed and Hatada, Keisuke and S{\'e}billeau, Didier},
  title   = {Data and code for: Converged multiple-scattering photoelectron diffraction beyond the memory limit of matrix inversion},
  doi     = {10.5281/zenodo.24024587},
  url     = {https://github.com/medmo13/msspec-gmres-ped},
  license = {GPL-3.0-or-later}
}
```

## License

Distributed under the **GNU General Public License v3.0 or later** (`GPL-3.0-or-later`). See [LICENSE](LICENSE) and [LICENSE_MsSpec.txt](LICENSE_MsSpec.txt).
