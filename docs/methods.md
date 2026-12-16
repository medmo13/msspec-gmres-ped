# Spanning-Tree Preconditioned GMRES

Implemented in `code/msspec_gmres/src/msspec/spec/fortran/phd_gm_noso_nosp_nosym/axb_mat_ms_la.f` (compiled with `-fno-finite-math-only -fopenmp`) and exposed via `algorithm='gmres'` in `calculator.py`.

## Included Benchmark Sets

- `p100`, `p100_tol3`, `p100_tol6`: 100-cluster validation comparing dense LU, GMRES (`1e-2`, `1e-3`, `1e-6`), and finite series orders `1..4`.
- `b1`, `b1_ref`, `b1_diag`: `Ag(001)` cluster size scaling from `54` to `1,053` atoms and OpenMP threading verification.
- `edac`, `sbag`, `sbag_dw`: `EDAC` solver comparison and experimental $\mathrm{Sb\,4d}$/Ag(111) azimuthal validation (`data/inputs/sbag111_sb4d_azimuthal_cruguel1997.txt`).
