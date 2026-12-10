# CubeSat Reaction-Wheel ADCS Simulation

Attitude determination and control simulation for a 1U CubeSat with four reaction
wheels in a pyramid, magnetorquers, a 3-axis gyro, a sun sensor, and a
magnetometer. This is the code for an AE103a final project. The written report is
submitted separately and is not in this repository.

This repository is a fork of
[brunopinto900/attitude_control_reaction_wheels](https://github.com/brunopinto900/attitude_control_reaction_wheels).
The original code is tagged `baseline`. This version adds a two-mode LQR
controller, an MEKF attitude estimator, wheel-fault detection, and magnetorquer
desaturation.

## Run

Requires Python 3.9+.

```
pip install numpy scipy matplotlib
python results.py
```

This runs every simulation in the report in under two minutes. It creates the
`figures/` folder and writes:

- four plots (PDF)
- four results tables (`tab_*.tex`)
- `numbers.json`, the simulated numbers quoted in the report

It prints nothing when it succeeds.

## Files

| File                 | Contents |
|----------------------|------|
| `config.py`          | all parameters and their sources |
| `sim.py`             | closed-loop simulation, torque allocation, fault detection |
| `dynamics.py`        | rigid-body and wheel-momentum dynamics, RK4 |
| `controller.py`      | baseline cascaded controller |
| `lqr_controller.py`  | two-mode LQR |
| `sensors.py`         | gyro, sun sensor, magnetometer |
| `mekf.py`            | attitude and gyro-bias estimator |
| `magnetics.py`       | magnetic field and desaturation law |
| `reaction_wheels.py` | wheel speed update, original wheel misalignment |
| `math_functions.py`  | quaternion functions |
| `plotting.py`        | report figures |
| `results.py`         | runs every case in the report |

Quaternions are scalar-first Hamilton and rotate body vectors to the inertial frame.
