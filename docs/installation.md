# Build & Setup

Requires Python 3 (`numpy`, `scipy`, `ase`), `gfortran`, and BLAS/LAPACK (exact toolchain versions are documented in `code/BUILD.md` and `code/BUILD_MANIFEST.json`):

```bash
cd code
python3 -m venv _venv && source _venv/bin/activate
pip install numpy scipy ase
./rebuild.sh
```
