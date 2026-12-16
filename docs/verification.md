# Verification & Analysis Scripts

```bash
PYTHONPATH=code/msspec_gmres/src python code/tests/test_tree_gmres.py
PYTHONPATH=code/msspec_gmres/src python code/tests/material_check.py
python analysis/make_numbers_cpc.py
python analysis/plot_compact.py
python analysis/plot_b1.py
python analysis/plot_edac.py
python analysis/size_convergence.py
python analysis/equal_cost.py
python analysis/plot_sbag.py
```
