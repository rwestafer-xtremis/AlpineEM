"""Compare an uninterrupted AlpineEM run with two fresh-process RLC restarts."""
import argparse
import cmath
import json
import math
import subprocess
from pathlib import Path

HORIZON = 850
DRIVE_SPLIT = 72
RINGDOWN_SPLIT = 295
DT = .98e-3 / (299792458 * math.sqrt(3))
PROBES = ("src", "elapsed", "iload", "vcload")


def write_case(path):
    path.mkdir()
    # 51 x 83 x 43 grid at 1 mm. Two z-directed differential ports
    # connect the top strip and the ground sheet through the laminate.
    rows = [
        "51,83,43", ".001,.001,.001", HORIZON, 1, "8e9", 1,
        "0,0,0,0,0,0", "none", "antenna", "0.001,0", 0,
        2, "26,42,22", "45,90", "75,210", "no", "no", "data.dat",
        2, "volume", "simple", 1, "2.8,2.8,2.8", "0,0,0",
        "sheet", 4, 0, "no", 1,
        "block", "1", "15,14,21", "23,56,3",
        2, "z", 4, 21, "15,14", "23,56",
        "z", 4, 24, "24,21", "5,42",
        0, 2, "rlc.cir",
        "basic", "z", "24,22,21", "4,1,3", 0, "p1", "ih1", "cp1",
        "basic", "z", "24,60,21", "4,1,3", 0, "p2", "ih2", "cp2",
        len(PROBES), *PROBES,
    ]
    (path / "inputs.txt").write_text("\n".join(map(str, rows)) + "\n")
    (path / "rlc.cir").write_text(f"""Grounded strip with a two-port SPICE source and series RLC load
ih1 0 p1 PWL(0 0)
ih2 0 p2 PWL(0 0)
cp1 p1 0 1
cp2 p2 0 1
bdrive src 0 V = 0.001 * exp(-0.5*((time-130p)/32p)^2)
rsource src p1 50
vsense p2 sense 0
rload sense series 24
lload series vcload 2.2n
cload vcload 0 1.3p
hload iload 0 vsense 1
bclock elapsed 0 V = 1e12*time
.options reltol=1e-5 abstol=1e-13
.tran {DT/4:.12g} {DT*(HORIZON+80):.12g} 0 {DT/2:.12g}
.end
""")


def run(solver, path, label, *options, reject=None):
    result = subprocess.run(
        [str(solver), "inputs.txt", *map(str, options)], cwd=path,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    (path / f"{label}.log").write_text(result.stdout)
    if reject is not None:
        if result.returncode == 0 or reject not in result.stdout:
            raise RuntimeError(f"{label} did not reject {reject!r}")
    elif result.returncode or "Finished post processing" not in result.stdout:
        raise RuntimeError(f"{label} failed. See {path / (label + '.log')}")
    return result.stdout


def read_outputs(file, steps):
    lines = file.read_text().splitlines()
    signals = {}
    far_fields = []
    phases = []
    for index, line in enumerate(lines):
        if "far field rE" in line:
            far_fields.append(line.split()[3] + " at " + lines[index + 1].strip())
            signals[far_fields[-1]] = [float(v) for v in lines[index + 2:index + 2 + steps]]
        elif "recieved voltage at spice port" in line:
            key = ("p1", "p2", *PROBES)[int(line.split()[5]) - 1]
            signals[key] = [float(v) for v in lines[index + 2:index + 2 + steps]]
        elif "far field phase correction" in line:
            phases = [float(v) for v in lines[index + 1:index + 3]]
    if len(signals) != 10 or len(phases) != 2 or any(len(v) != steps for v in signals.values()):
        raise RuntimeError(f"Incomplete output from {file}")
    if not all(math.isfinite(v) for trace in signals.values() for v in trace):
        raise RuntimeError(f"Invalid numeric output from {file}")
    return signals, far_fields, phases


def spectrum(values, frequency):
    return sum(v * cmath.exp(-2j * math.pi * frequency * DT * i) for i, v in enumerate(values))


def observables(signals, far_fields):
    # Incident generator wave uses the Thevenin source's open-circuit voltage.
    def at_frequency(frequency):
        inc = spectrum(signals["src"], frequency) / 2
        reflected = spectrum(signals["p1"], frequency) - inc
        return {
            "s11": reflected / inc,
            "realized_gain_linear": 50 * 4 * math.pi / 376.730313668
            * sum(abs(spectrum(signals[key], frequency) / inc) ** 2 for key in far_fields[:2]),
        }
    return {str(frequency): at_frequency(frequency) for frequency in (2e9, 3e9, 5e9)}


def compare(expected, actual, tolerance):
    a, far_fields, phases = expected
    b, other_far_fields, other_phases = actual
    if far_fields != other_far_fields or phases != other_phases or a["elapsed"] != b["elapsed"]:
        raise RuntimeError("Far-field delays or ngspice clock changed at restart")
    maxima = {}
    edges = {}
    for key, trace in a.items():
        peak = max(max(map(abs, trace)), 1e-20)
        errors = [abs(x-y) / peak for x, y in zip(trace, b[key])]
        maxima[key] = max(errors)
        edges[key] = [errors[DRIVE_SPLIT], errors[RINGDOWN_SPLIT]]
        if maxima[key] > tolerance:
            raise RuntimeError(f"{key} changed by {maxima[key]:.3g} of peak")
    before, after = observables(a, far_fields), observables(b, far_fields)
    spectrum_errors = {
        f: {name: abs(before[f][name] - after[f][name]) for name in before[f]}
        for f in before
    }
    return {"max_trace_error_over_peak": maxima, "first_resumed_step_errors_over_peak": edges,
            "spectrum_absolute_errors": spectrum_errors, "far_field_delay_s": phases}


def compare_checkpoints(work):
    resumed = (work / "tail.ckpt").read_bytes()
    continuous = (work / "continuous.ckpt").read_bytes()
    # The version-1 stream ends with single-precision port/probe voltages,
    # two current drives and one clock per step, then an eight-byte trailer.
    circuit_bytes = 4 * HORIZON * (2 + len(PROBES) + 2 + 1) + 8
    if len(resumed) != len(continuous) or resumed[-circuit_bytes:] != continuous[-circuit_bytes:]:
        raise RuntimeError("Final checkpoint circuit histories differ")
    return {"final_checkpoint_bytes_equal": resumed == continuous,
            "final_checkpoint_circuit_history_equal": True}


def validate(solver, work, tolerance):
    write_case(work)
    run(solver, work, "continuous")
    run(solver, work, "drive", "--until-step", DRIVE_SPLIT, "--save-state", "drive.ckpt",
        "--output", "drive.dat")
    drive = read_outputs(work / "drive.dat", DRIVE_SPLIT)[0]
    ringdown = run(solver, work, "ringdown", "--restart", "drive.ckpt", "--until-step", RINGDOWN_SPLIT,
                  "--save-state", "ringdown.ckpt", "--output", "ringdown.dat")
    tail = run(solver, work, "tail", "--restart", "ringdown.ckpt", "--until-step", HORIZON,
               "--save-state", "tail.ckpt", "--output", "resumed.dat")
    if any(f"Restored completed Yee step {n}" not in log
           for n, log in ((DRIVE_SPLIT, ringdown), (RINGDOWN_SPLIT, tail))):
        raise RuntimeError("Missing evidence of restart at both steps")
    reference = read_outputs(work / "data.dat", HORIZON)
    port_voltage = reference[0]["vcload"]
    actual = read_outputs(work / "resumed.dat", HORIZON)
    if (max(map(abs, reference[0]["iload"])) < 1e-8
            or abs(port_voltage[RINGDOWN_SPLIT - 1]) < 1e-7
            or max(abs(v) for key in reference[1] for v in reference[0][key]) < 1e-9
            or drive["src"][-1] < .0009):
        raise RuntimeError("The load, ongoing excitation, or far-field signal was not exercised")
    result = compare(reference, actual, tolerance)
    # A fully advanced checkpoint should also preserve the unobserved Yee and CPML arrays.
    run(solver, work, "continuous_state", "--save-state", "continuous.ckpt", "--output", "state.dat")
    repeated = read_outputs(work / "state.dat", HORIZON)
    result["repeat_control_max_trace_error_over_peak"] = compare(
        reference, repeated, tolerance
    )["max_trace_error_over_peak"]
    result["trace_tolerance_over_peak"] = tolerance
    result.update(compare_checkpoints(work))
    if tolerance == 0 and not result["final_checkpoint_bytes_equal"]:
        raise RuntimeError("Final Yee, CPML, or circuit state differs")
    run(solver, work, "invalid_target", "--restart", "drive.ckpt", "--until-step", DRIVE_SPLIT,
        "--output", "reject.dat", reject="Restart target must exceed saved step")
    run(solver, work, "invalid_horizon", "--restart", "drive.ckpt", "--until-step", HORIZON + 1,
        "--output", "reject.dat", reject="Target exceeds reserved deck horizon")
    run(solver, work, "occupied_state", "--save-state", "drive.ckpt", "--output", "reject.dat",
        reject="Checkpoint destination already exists")
    run(solver, work, "occupied_output", "--restart", "drive.ckpt", "--until-step", HORIZON,
        "--output", "resumed.dat", reject="Checkpoint run requires a new output filename")
    capture = (work / "drive.ckpt").read_bytes()
    (work / "truncated.ckpt").write_bytes(capture[:-64])
    run(solver, work, "invalid_checkpoint", "--restart", "truncated.ckpt", "--until-step", HORIZON,
        "--output", "reject.dat", reject="Invalid checkpoint trailer")
    netlist = work / "rlc.cir"
    original = netlist.read_text()
    try:
        netlist.write_text(original.replace("sense series 24", "sense series 25"))
        run(solver, work, "changed_netlist", "--restart", "drive.ckpt", "--until-step", HORIZON,
            "--output", "reject2.dat", reject="Incompatible checkpoint or changed simulation input")
    finally:
        netlist.write_text(original)
    result.update(steps=HORIZON, split_steps=[DRIVE_SPLIT, RINGDOWN_SPLIT],
                  checkpoint_size_bytes=(work / "tail.ckpt").stat().st_size,
                  peak_load_current_a=max(map(abs, reference[0]["iload"])),
                  capacitor_v_at_ringdown_split=port_voltage[RINGDOWN_SPLIT-1],
                  rejection_cases=6)
    report = json.dumps(result, indent=2) + "\n"
    (work / "checks.json").write_text(report)
    print(report, end="")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("solver", type=Path)
    cli.add_argument("work", type=Path)
    cli.add_argument("--tolerance", type=float, default=0, help="Max allowed trace error relative to its peak")
    args = cli.parse_args()
    validate(args.solver.resolve(), args.work.resolve(), args.tolerance)
