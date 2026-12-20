# Resuming a SPICE-loaded FDTD run

This example builds a grounded strip on a dielectric with a 50 Ω source and a series 24 Ω, 2.2 nH, 1.3 pF load. Two z-directed SPICE basic ports connect the grid to the circuit. The pulse excites the strip and leaves energy in the RLC branch so the restart tests circuit history as well as the fields.

Build a standard SPICE-enabled solver using the [compile instructions](../../compile_scripts). Run this check from the AlpineEM checkout with Python 3 and a fresh output directory.

```sh
OMP_NUM_THREADS=2 python3 examples/resumable_spice_run/check.py ./FDTD-SPICE ./restart-check
```

For OpenACC, allow for floating-point summation order in the atomic far-field accumulators.

```sh
python3 examples/resumable_spice_run/check.py ./FDTD-SPICE-ACC ./restart-check-gpu --tolerance 1e-5
```

The script compares an uninterrupted 850-step run and three separate processes that stop at steps 72 and 295 before reaching step 850. A second uninterrupted run measures ordinary trace variation. The checks cover both port voltages, the load current, the capacitor voltage, elapsed circuit time, both polarizations at two angles, and derived complex S11 and realized gain at 2, 3 and 5 GHz. It also compares the final version-1 circuit histories byte for byte and checks that six invalid requests fail. On deterministic builds the default zero tolerance also requires byte-identical final checkpoints. Logs, the generated deck, and `checks.json` are retained in the output directory.

See the [solver reference](../../main_fdtd/README.md#saving-and-restarting-a-run) for the command-line options and supported checkpoint configurations.
