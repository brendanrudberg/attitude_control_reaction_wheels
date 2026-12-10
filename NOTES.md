# Engineering notes

Non-obvious assumptions, decisions, parameter choices, and known issues from the
rebuild. These are things a reader would not infer from the code comments or the
PDR report. Written for the author, to defend or revisit before submission.

## Sources and citations

- The reference folder is `documents/`, not `sources/` as the original brief
  said. It contains papers and one textbook (Paluszek, *ADCS*, Elsevier 2023),
  but **no reaction-wheel, magnetorquer, IMU, sun-sensor, or magnetometer
  datasheet**. Every hardware spec is therefore either from the project findings
  or an engineering estimate, marked `[FINDINGS]`/`[ASSUMED]` in `config.py` and
  `\todo{}` in the report. Nothing cites a datasheet number that is not in the
  repo.
- Citation metadata in `references.bib` was read off the first page of each PDF
  (title, authors, year, publisher). Babcock is listed as 2011 because the paper
  is from the "25th Annual AIAA/USU Conference on Small Satellites" (2011); the
  PDF does not print the year directly. Bayard: the filename said 2021 but the
  document states "Copyright (c) 2010 John Wiley & Sons" (Encyclopedia of
  Aerospace Engineering); corrected to 2010 in references.bib (Pass 3).

## Hardware parameter choices

- **CW0017 wheel**: torque 0.23 mN·m, rated momentum 1.77 mN·m·s, 60 g, all from
  the findings. Max speed was **assumed 6000 rpm** (no datasheet), and rotor
  inertia is then *derived* as `J_RW = H_rated / w_max = 2.82e-6 kg·m^2` so that
  torque and momentum are mutually consistent. If the real max speed differs,
  `J_RW` scales inversely and peak wheel-speed numbers move.
- **Realistic bus**: 1U, 1.3 kg wet, inertia computed as a uniform cube with
  wheel-offset contributions -> `I ≈ 1.27e-3 kg·m^2` (scalar). The non-uniform
  option uses `diag(1.15, 1.0, 0.85)·I` to exercise the gyroscopic term that the
  baseline (scalar inertia) could never trigger.
- **Baseline** values (2.6 kg, 7 mN·m wheels, 8000 rpm) are left exactly as the
  original repo. They are kept only so the baseline reproduces byte-for-byte; the
  7 mN·m wheel is ~30x a 1U-class wheel and is not a real design.
- **Magnetorquer**: 0.2 A·m^2 dipole limit (assumed), desat gain `k = 5e-4`
  chosen empirically to dump most wheel momentum in ~3 orbits without fighting
  the attitude loop. `k` has units of 1/s (time constant ~1/k on the dumpable
  component). Field magnitude 3.12e-5 T surface, scaled by `(Re/r)^3`.
- **Sensor noise**: gyro ARW 0.15 deg/sqrt(hr) is the STIM300 value in Paluszek
  Table 11.2. RRW, initial bias [0.5,-0.4,0.3] deg/s, sun 0.1 deg and mag 1 deg are
  assumed. All are in `config.py`.

## Requirements

- R1-R4 thresholds are engineering targets, not from a requirements document.
- R1, R2 and R4 are NOT met with the assumed sensors (20 seeds: 99.7th percentile
  pointing 0.28 deg, knowledge 0.27 deg, mean body rate 0.034 deg/s). The main cause
  is the 1 deg magnetometer, not gyro ARW. An earlier version reported 0.009 deg
  because pointing error was measured against the estimate.
- A rate prefilter does not fix R2. 0.1-0.2 s raises the jitter and 0.5 s
  destabilizes the fine mode. What works in simulation: mag and gyro noise / 3 and
  `rho_fine = 100`.
- The 2.0 kg 1U mass limit is the standard CubeSat Design Specification value but
  that document is not in `documents/`, so it is a `\todo`.

## Dynamics and plant bookkeeping

- The baseline does **not** conserve momentum. Root cause: it applies the wheel
  torque to the body with the same sign as the wheel-momentum rate
  (`+RW_AXES^T·tau` to the body while wheels also get `+tau`), so internal
  torques act as external torques. Diagnostic: `|tau_sum|` peaks at 2.7e-2 N·m
  and `|H|` drifts to a 6.1e-3 N·m·s excursion. The corrected ("fixed") plant
  applies the reaction `-RW_AXES^T·tau` and includes `h_w` in the gyroscopic
  term, giving `|tau_sum| = 0` identically.
- `plant` is tied to the controller by default: `baseline` controller -> baseline
  plant (faithful to the original), `lqr` -> fixed plant. This is a convention,
  not a hard constraint; `plant` and `align_err` can be overridden per run.
- On the corrected plant `|H|` peaks at 1.5e-5 N·m·s with the original wheels, from
  holding `h_w` constant over each RK4 step.
- Baseline wheel **alignment errors** are a 10 deg random tilt (seeded). That is
  unrealistically large; it is kept on only for the baseline to match the
  original. The report comparison uses `plant="fixed", align_err=False` for both
  controllers.

## Controller

- The LQR state is `[attitude-error vector, body rate]` with `a ≈ 2·vec(q_err)`.
  The gain is applied to the **full** quaternion-error vector (`2·q_err[1:3]`),
  not the linearized small angle, so large slews stay bounded (vec part saturates
  near 1 at 90 deg half-angle).
- **Slew tuning** `rho_slew = 0.1, theta_slew = 1.2` was chosen by a small sweep,
  not derived. At `rho = 1.0` the slew is gentler but slower (7.9 s); at `rho`
  below ~0.03 it gets *slower again* (overshoot pumps wheel speed). `rho = 0.1`
  is the sweet spot: 5.8 s and peak wheel speed below the baseline. This is a
  tuned operating point; it is not uniquely optimal.
- Predicted vs simulated: slew pole gives Ts = 5.2 s, simulated 5.8 s. The agreement is
  partly luck: the simulated slew is large-angle, saturated and switches gains.
- Fine-mode "predicted Ts ≈ 10 s" is dominated by the slow integral pole (-0.4).
  Attitude itself converges with the fast 4.6 rad/s pole pair; the integral only
  trims the residual. Do not quote 10 s as the pointing response time.
- **Integral anti-windup** (freeze integration when the feedback command is
  saturated) was added specifically because the single-wheel-failure case
  otherwise wound up and threw a ~29 deg excursion around t = 40 s. With
  anti-windup that excursion drops to ~3 deg and the case settles.
- Mode-switch thresholds (enter fine at 5 deg and 0.02 rad/s, exit at 15 deg) are
  chosen for hysteresis margin, not derived.

## Estimator (MEKF)

- Convention: **local/body multiplicative error** `q_true = q_hat ⊗ dq`. This is
  the choice that makes the vector-measurement sensitivity the clean
  `H = [skew(b_pred), 0]`. The global-error convention gives a messier `H`; both
  work, but the code and report assume local.
- The attitude-error signal logged for the 3-sigma plot must be the **same**
  local error as `P` (`dq = conj(q_hat) ⊗ q_true`). An earlier version logged the
  global error and the 3-sigma consistency looked broken; that was a logging
  frame mismatch, not a filter bug.
- The filter is propagated with the mean of the gyro samples at both ends of the step.
  Using only the end sample gave errors outside 3-sigma during the slew. Now 99.6% of
  per-axis errors over 20 seeds are inside 3-sigma.
- The filter starts at the true attitude, so initial attitude convergence is not tested.
- Reference vectors are fixed inertial directions: sun = [1,0,0], mag = [0,0,1].
  They are deliberately non-parallel so two vectors give full 3-axis
  observability. `results.py` runs a 40 s sun-sensor loss and a 35 min one.

## Fault detection (added this session)

- Detector: a wheel commanded to accelerate (`|expected dw| > thresh`) whose
  measured speed does not move (`|actual dw| < 0.3·|expected|`) for 5 consecutive
  steps is flagged failed. Guarded against false triggers when a wheel is near
  its speed limit (0.95·w_max). Detection latency in the failure case is 0.4 s.
- On a fault the LQR torque is reallocated onto the healthy wheels via their
  pseudoinverse. **Any three pyramid wheels still span 3-axis control**; two
  wheels give only 2-axis control, so the design tolerates one failure, not two.
  The user's phrasing "run 2 wheels instead of 4" is not achievable for full
  3-axis control on a pyramid; the report says 3.
- The "run all wheels at half torque initially" idea is implemented as
  `torque_margin` but **turned off** in the flight config. Reason: with FDIR
  reallocation active it gives no failover benefit, and a 0.5 derate doubled the
  nominal slew time (5.8 -> 10.4 s). Kept as an option, not a recommendation.
- The controller does not know which wheel failed a priori; detection is
  closed-loop from wheel tachometer behavior. This is realistic but means a brief
  (0.4 s) degraded transient before reconfiguration.

## Results comparison

- Both controllers fly the corrected plant with aligned CW0017 wheels. The baseline
  gets the true state; the proposed design runs on the MEKF estimate.
- The +/-20% inertia cases perturb the true plant only.
- The baseline settles faster with a failed wheel (7.9 vs 8.9 s), +20% inertia (7.1 vs
  7.7 s) and -20% (3.8 vs 4.5 s). Nominal settling is a tie within step-size error.
  The proposed design's advantages are peak wheel momentum, estimation, fault
  detection and unloading.
- Desat run uses dt = 0.25 s over 3 orbits with wheels pre-loaded to
  [200,150,-180,120] rad/s and attitude commanded to hold identity. The
  pre-load is a stand-in for momentum accumulated from disturbances, which are
  not modeled.

## Not modeled

- No environmental disturbance torques (gravity gradient, aero, solar pressure).
  These set the true desaturation cadence and the real fine-pointing floor, so
  the results here are optimistic.
- Orbit/field model is a simplified non-tilted dipole along a polar orbit, not
  IGRF. Fine for showing the desat mechanism, not for quantitative field values.
- No actuator dynamics/latency, no quantization, no discretized control at a
  realistic flight rate (control runs at the 0.1 s / 0.25 s sim step).

## Environment / build

- No LaTeX was installed on the machine; MiKTeX was installed via winget this
  session to compile. `pdflatex`/`bibtex` are on the PowerShell PATH after a
  registry refresh.
- `documents/` is gitignored (40 MB+ copyrighted textbook; do not push to a
  public fork). LaTeX aux files are gitignored; the compiled PDF is committed.
