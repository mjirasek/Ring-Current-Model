# Ring-Current-Model

`run_this_script.m` now includes an optional sign convention setting:

```matlab
sign_convention = 'interior_positive'; % 'raw' or 'interior_positive'
```

`interior_positive` flips the reported RCGFs when the scalar field at the RCM
path centre is negative. Use `raw` to keep the sign defined by the directed
connectivity file.

Run tests with:

```matlab
results = runtests('tests'); assertSuccess(results)
```
