# Scientific Computing: Layered-Earth Magnetotelluric Inversion

This repository contains a scientific computing task and a C++17 reference solution. Given instrument ticks, station calibration data, and noisy impedance observations, the program recovers the instrument clock and station electronics, fits a dispersive layered-earth model, and predicts earth-frame impedances for query ticks.

The full task specification, including the equations and required file formats, is in [instruction.md](instruction.md).

## Repository layout

| Path | Contents |
| --- | --- |
| `instruction.md` | Problem statement and output requirements |
| `environment/task_file/input_data/public/` | Public input bundle and manifest |
| `environment/task_file/scripts/baseline.cpp` | Starter program used by the task environment |
| `solution/solve.cpp` | C++17 reference solver |
| `solution/solve.sh` | Script that copies and compiles the reference solver in `/app` |
| `tests/` | Verifier, public and holdout fixtures, and reference outputs |
| `environment/Dockerfile` | GCC 13 task environment |

## Run the reference solution

You need a C++17 compiler with `std::filesystem` support (the supplied environment uses GCC 13). From the repository root, compile the solver:

```bash
g++ -std=c++17 -O2 -pipe solution/solve.cpp -o solve
```

Run it from a writable directory. The argument is a path to the input bundle's `manifest.txt`; the solver writes its results to the **current working directory**. For example, from the repository root:

```bash
./solve environment/task_file/input_data/public/manifest.txt
```

On Windows, run `solve.exe` instead of `./solve` after compiling with `-o solve.exe`. Older MinGW releases may lack the required C++17 standard-library support; use a current toolchain or the Docker environment below.

The solver creates:

| Output | Contents |
| --- | --- |
| `state/clock.tsv` | Recovered clock polynomial coefficients |
| `state/gains.tsv` | Station gains, pole and zero time constants, and calibration RMS |
| `state/model.tsv` | Fitted earth-model parameters and objective value |
| `state/predictions.tsv` | Predictions and residuals for observations |
| `answers.tsv` | Predicted log amplitude and phase for queries |

These files are tab-separated and have no header. Their row order and column formats are specified in [instruction.md](instruction.md). Running the example above creates `state/` and `answers.tsv` in the repository root; choose another working directory if you want to keep generated files separate.

## Input format

The manifest names seven files: `constants`, `model`, `clock`, `stations`, `calibration`, `observations`, and `queries`. Its paths are relative to the manifest itself. The public bundle is an example of the expected format; the verifier also uses other bundles with different clock, station, electronics, and earth parameters.

The main calculation has four stages:

1. Fit the polynomial mapping log frequency to instrument tick from clock beacons, then invert ticks on the positive-slope branch.
2. Estimate each station's complex gain and frequency-dependent pole/zero response from its calibration sweep.
3. Undo station electronics and orientation, then fit a three-layer Cole–Cole earth model to the observations with a Huber loss.
4. Write intermediate state and predict log amplitude and phase for the query ticks.

## Run the verifier with Docker

The verifier uses Python and pytest in the supplied GCC 13 image. From the repository root, in a shell with Docker available:

```bash
docker build -t scientific-computing -f environment/Dockerfile environment
docker run --rm \
  -v "$(pwd)/solution/solve.cpp:/app/solve.cpp:ro" \
  -v "$(pwd)/tests:/tests:ro" \
  scientific-computing bash /tests/test.sh
```

The tests compile `/app/solve.cpp`, run it against the public bundle and additional fixtures, and check both intermediate state and final answers. The verifier reports success through its pytest output; its reward file is written inside the container at `/logs/verifier/reward.txt`.

## Task constraints

The submitted program must be a complete C++17 source file at `/app/solve.cpp`. It is invoked as `/app/solve <path-to-manifest>` in a writable working directory. It must use the supplied input files and constants, preserve observation and query IDs and input order, and produce every required state file. The task environment does not allow Python or network access for the solver.
