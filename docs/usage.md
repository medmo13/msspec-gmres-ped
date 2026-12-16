# Running & Reproducing Studies

## Minimal Example & Regression Test

```bash
PYTHONPATH=code/msspec_gmres/src python code/tests/test_tree_gmres.py
PYTHONPATH=code/msspec_gmres/src python code/examples/gmres_ped_cu.py
```

## Running Custom Material Sets

```bash
cd code
python runners/run_set.py --set <name> --mat-ids <ids> --methods gmres --scan theta:-90:89:180 --tol 1e-2 --cap 67
```
