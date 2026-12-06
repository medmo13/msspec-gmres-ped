# Data and code for "Converged multiple-scattering photoelectron diffraction beyond the memory limit of matrix inversion"

Authors: Mohammed Benaissa, Keisuke Hatada, Didier Sébilleau.
Archived release: https://doi.org/10.5281/zenodo.24024587 (all versions). Paper: <to be filled after acceptance>.

This record holds the solver, the run scripts, the raw results of every run in the paper and the scripts that turn
them into the numbers, tables and figures. It does not contain the paper text.

## Contents

| Folder or file | What it is |
|---|---|
| `code/msspec_gmres/` | Modified copy of MsSpec. The GMRES solver and the spanning-tree preconditioner are in `src/msspec/spec/fortran/phd_gm_noso_nosp_nosym/axb_mat_ms_la.f` (built with `-fno-finite-math-only -fopenmp` in `phd_gm_noso_nosp_nosym.mk`, D44/D48); the Python switch is `algorithm='gmres'` in `src/msspec/calculator.py`. |
| `code/runners/` | `run_set.py` runs one set of cases and writes one folder per run; `worker.py` is the single-run process. |
| `code/tests/` | Regression test (`test_tree_gmres.py`), a check on Ag, Ni and Cu against dense LU (`material_check.py`) and the build manifest writer. |
| `code/examples/gmres_ped_cu.py` | Smallest complete example of a GMRES calculation (Listing S4 of the paper). |
| `code/BUILD.md`, `code/rebuild.sh`, `code/BUILD_MANIFEST.json` | How to build the Fortran extensions, and the source and binary hashes, compiler and BLAS link of the build that made the results. |
| `platform/` | Case selection and benchmark drivers: the 100 test cases (`materials_100.csv`, `materials_v2.csv`, `e17_cases.csv`, `materials_big.csv`), the spectral-radius probe (`rho_probe.py`), size-scaling / EDAC / Sb-Ag drivers (`b1_driver.py`, `edac_driver.py`, `edac_run.py`, `sbag_run.py`, `size_*.py`), and validation checks (`check_rho_dense.py`, `check_nofastmath.py`). |
| `data/inputs/` | Benchmark input tables, including digitized $\mathrm{Sb\,4d}$/Ag(111) experimental data (`sbag111_sb4d_azimuthal_cruguel1997.txt`). |
| `runs/<set>/rows.csv` | One row per run (for runner-based sets): accuracy-relevant settings, steps, wall time, peak memory, status, load average, source hash. |
| `runs/<set>/<case>/<method>_<rep>/` | `row.json` (the same row) and `result.npz` (arrays `theta`, `phi`, `cross_section`, `direct_signal`); dedicated sweeps (`b1`, `b1_ref`, `b1_diag`, `edac`, `sbag`, `sbag_dw`) store `.npz`, `.log`/`.json`, and summary CSVs directly per set. |
| `analysis/` | `evaluate.py` (error metrics), `stats.py`, `make_numbers_cpc.py`, `make_results_numbers.py`, `size_convergence.py`, `equal_cost.py`, `plot_*.py`. `analysis/out/` holds the derived tables. |
| `figures/` | The figures of the paper (PDF and PNG). |
| `manuscript/` | Generated LaTeX macros and tables (`numbers_cpc.tex`, `tables_cpc.tex`, `numbers_results.tex`, `numbers_p100.tex`, `numbers.tex`) built from the CSV outputs; contains no paper prose. |
| `PROTOCOL.md`, `DEVIATIONS.md`, `GRMES_MODULES.md` | Protocol of the study, dated changes to it, and a walk-through of the solver modules. |

Run sets used in the paper: `p100` (main 100-cluster test set: dense LU, GMRES at tolerance 1e-2, series orders 1 to 3), `p100_tol3`,
`p100_tol6` (tolerances 1e-3 and 1e-6) and their cap-67 and cap-100 reruns, `p100_steps` and `nopre_steps` (GMRES stopped after fixed steps with and without spanning-tree preconditioning),
`p100_e3` and `p100_e3_dump` (residual against error), `nopre_*` (no-preconditioner comparisons including `big_nopre` and `maps_nopre`), `series4`, `big*` (262--288 atom clusters including `B05` and `B06`),
`e16_*` and `maps_e16*` (stereographic maps across six emitters including `H01`, `L14`, `L22`), `e17_*` (energy scans and timing),
`b1`, `b1_ref`, and `b1_diag` (Ag(001) size scaling from 54 to 1053 atoms, high-accuracy references, and `-fopenmp` OpenMP threading verification), `edac` (EDAC inversion, recursion, Jacobi, and Gauss--Seidel comparison on Ag(001)), and `sbag` / `sbag_dw` (experimental $\mathrm{Sb\,4d}$/Ag(111) site-determination benchmark without and with Debye--Waller damping).

## Reproduce

1. Build (needs Python, gfortran, LAPACK/BLAS; versions are in `code/BUILD.md`):
   ```
   cd code
   python3 -m venv _venv && source _venv/bin/activate && pip install numpy scipy ase
   ./rebuild.sh
   PYTHONPATH=msspec_gmres/src python tests/test_tree_gmres.py     # expects PASS
   ```
2. Re-make the CPC macros, tables, and figures from the saved results (no solver run needed), from the top folder:
   ```
   python analysis/make_numbers_cpc.py
   python analysis/plot_compact.py
   python analysis/plot_b1.py
   python analysis/plot_edac.py
   python analysis/size_convergence.py
   python analysis/equal_cost.py
   python analysis/plot_sbag.py
   ```
   The output matches `manuscript/numbers_cpc.tex` and `manuscript/tables_cpc.tex` exactly. The remaining `analysis/plot_*.py` scripts reproduce the supplementary figures directly from the saved run sets and `analysis/out/` CSVs.
3. Re-run a set of cases (hours; one process at a time, 8 threads; see `PROTOCOL.md` section 1 for the machine):
   ```
   cd code
   python runners/run_set.py --set <name> --mat-ids <ids> --methods gmres --scan theta:-90:89:180 --tol 1e-2 --cap 67
   ```
   Cases are listed in `platform/materials_*.csv`. Wall times depend on the machine; the numbers of steps and the errors
   do not.

## Not included

- The run logs (`log.txt`) and the MsSpec working folders (`calc/`) of every run, because of their size (several GB); the
  solver status lines that the paper uses are stored in `rows.csv`.
- Runs that are small tests only (`*_test*`) and the pilot; none of them is cited as a result.
- The compiled `.so` files and the virtual environment: build them with `rebuild.sh`.
- MsSpec itself is the work of its authors (Sébilleau et al., Comput. Phys. Commun. 182, 2567, 2011). Only the changes of this study
  are new; the unchanged parts keep their original licence.

## Licence

Everything in this repository is released under the GNU General Public License, version 3 or later (`LICENSE`). The
MsSpec copy keeps its own GPL notice (`LICENSE_MsSpec.txt`).

## Citation

Cite the paper and the archived release (DOI 10.5281/zenodo.24024587). `CITATION.cff` has the details.

