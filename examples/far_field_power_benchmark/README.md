# Far-field power benchmark

A center-fed PEC sheet dipole in vacuum provides a lossless power reference.
The benchmark integrates both far-field polarizations over the sphere and
compares radiated power against the power accepted by the driven 50-ohm port.
It uses six Gauss–Legendre polar nodes and eight uniform azimuth samples at
5, 6 and 7 GHz, and repeats the test using the first 80% of the time record.

Use a solver with the longitudinal-only basic-port current normalization.
Build the standard or SPICE-enabled executable from main_fdtd with exact
far-field sampling at every Yee step. From this
directory, with Python and NumPy installed, run:

```sh
for axis in x y z; do
  python3 benchmark.py ./FDTD ./far-power-$axis \
    --axis "$axis" --require-closure 0.02
done
python3 benchmark.py ./FDTD ./far-power-larger \
  --cells 72 --require-closure 0.02
```

Use `--spice` and a SPICE-enabled build for the independent Thevenin-source
check. Omit `--require-closure` when collecting before-and-after results.
Each scratch directory retains inputs, raw traces, and the solver log.
The benchmark uses a fully open domain with no image-plane symmetry.
