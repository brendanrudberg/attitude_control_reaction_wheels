# CubeSat Reaction-Wheel ADCS: Simulation and PDR

Attitude determination and control simulation for a 1U Earth-observation CubeSat
with four pyramid reaction wheels, magnetorquers, a 3-axis gyro, a sun sensor,
and a magnetometer. This repository is a fork of the baseline
[brunopinto900/attitude_control_reaction_wheels](https://github.com/brunopinto900/attitude_control_reaction_wheels)
(the original code is tagged `baseline`), extended with a gain-scheduled LQR controller, an MEKF
attitude estimator, fault detection, and magnetorquer momentum dumping. The
accompanying PDR report is `adcs_pdr_report.tex`.

## What the simulation does

`run_sim(params)` (in `sim.py`) integrates the rigid-body-plus-wheels dynamics in
closed loop and returns a history dict. It has no GUI or animation. `plotting.py`
and `results.py` turn histories into PDF figures and LaTeX tables under `figures/`.

Quaternions are scalar-first Hamilton, matching `math_functions.py`.
`quat_to_dcm(q)` is the body-to-inertial rotation.

## Configuration flags (`config.py`)

The simulation is driven entirely by a flat `params` dict built by
`build_params()`. The top-level flags select the configuration. With every flag at
its baseline value the original plant and controller are used; set
`failure_enabled=True` as well to include the original's temporary wheel failure.

| Flag         | Values                     | Meaning |
|--------------|----------------------------|---------|
| `CONTROLLER` | `baseline` \| `lqr`        | cascaded P controller vs two-mode gain-scheduled LQR |
| `ESTIMATOR`  | `truth` \| `mekf`          | perfect attitude vs 6-state MEKF in the loop |
| `WHEELS`     | `baseline` \| `cw0017`     | oversized baseline wheels vs realistic CubeSpace CW0017 (1U) |
| `DESAT`      | `False` \| `True`          | magnetorquer reaction-wheel desaturation |
| `INERTIA`    | `uniform` \| `nonuniform`  | scalar-identity vs distinct principal inertia |

Per-run overrides used by the results driver: `fdir` (fault detection on/off),
`torque_margin` (wheel derate), `inertia_scale` (perturbs the true plant inertia
only, for the +/-20% robustness case), `failure_enabled`/`t_failure`, `w_rw0`.

Source notes for every physical parameter are inline in `config.py`. No wheel or
magnetorquer datasheet is present in `documents/`, so the CW0017 and magnetorquer
numbers are marked `[FINDINGS]`/`[ASSUMED]`.

## Dependencies

- Python 3.9+
- `numpy`, `scipy`, `matplotlib`

```
pip install numpy scipy matplotlib
```

## Regenerate every figure and table in the report

One command regenerates all PDFs, tables and quoted numbers into `figures/`. It
takes about five minutes.

```
python results.py
```

To run a single configuration and view its summary and figures, set the flags in
`config.py` and run:

```
python main.py
```

## Build the report

Requires a LaTeX distribution (TeX Live or MiKTeX) with `pdflatex` and `bibtex`:

```
python results.py
pdflatex adcs_pdr_report.tex
bibtex   adcs_pdr_report
pdflatex adcs_pdr_report.tex
pdflatex adcs_pdr_report.tex
```

## Module map

| File                 | Role |
|----------------------|------|
| `config.py`          | all parameters, flags, `build_params()` |
| `sim.py`             | `run_sim(params)` closed-loop integrator, momentum logging, FDIR |
| `dynamics.py`        | rigid-body + wheel-momentum dynamics, RK4 |
| `controller.py`      | baseline cascaded controller |
| `lqr_controller.py`  | two-mode gain-scheduled LQR (slew/fine, integral, anti-windup) |
| `sensors.py`         | gyro, sun sensor, magnetometer models |
| `mekf.py`            | 6-state multiplicative EKF (attitude + gyro bias) |
| `magnetics.py`       | dipole field model and cross-product desaturation |
| `reaction_wheels.py` | wheel speed update, alignment errors |
| `plotting.py`        | history -> PDF figures |
| `results.py`         | runs all scenarios, writes figures and `tab_*.tex` |
| `main.py`            | single-run entry point |

## Reproducing the headline results

`python results.py` writes these to `figures/numbers.json` (1U CW0017 wheels, 97 deg slew,
both controllers on the corrected plant):

- Nominal: proposed settles in 5.8 s, baseline in 6.0 s.
- Over 20 noise seeds: mean pointing error 0.075 deg, 99.7th percentile 0.28 deg,
  mean body rate 0.034 deg/s.
- Single-wheel failure: detected in 0.4 s, slew settles in 8.9 s on three wheels.
- Inertia +20% / -20%: settles in 7.7 s / 4.5 s.
- Desaturation: net wheel momentum down 99% over 3 orbits (true-state feedback).
