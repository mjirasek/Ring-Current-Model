# Ring-Current-Model

`run_this_script.m` now includes an optional sign convention setting:

```matlab
sign_convention = 'raw'; % 'raw' or 'interior_positive'
```

`raw` keeps the sign defined by the directed connectivity file. Use
`interior_positive` to flip the reported RCGFs when the scalar field at the RCM
path centre is negative. The default is unchanged: `raw`.

Run tests with:

```matlab
results = runtests('tests'); assertSuccess(results)
```
