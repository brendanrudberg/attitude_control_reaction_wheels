"""
Configuration for the CubeSat ADCS simulation.

All tunable parameters live here. The simulation itself consumes a flat
``params`` dict built by ``build_params()`` from the flags below, so the
baseline behaviour is reproduced exactly when every flag is left at its
baseline value.

Flags
-----
CONTROLLER : "baseline" | "lqr"
ESTIMATOR  : "truth"    | "mekf"
WHEELS     : "baseline" | "cw0017"
DESAT      : False       | True
INERTIA    : "uniform"  | "nonuniform"

Source notes
------------
No reaction-wheel or magnetorquer datasheet is present in documents/, so the
CW0017 and magnetorquer numbers come from the project findings and are marked
[FINDINGS] / [ASSUMED]. Sensor-noise magnitudes are typical CubeSat-class
values [ASSUMED]; the ADCS textbook in documents/ is the general reference for
model structure. Nothing here cites a datasheet number that is not in the repo.
"""
import numpy as np

# =========================================================
# Top-level flags
# =========================================================
CONTROLLER = "baseline"   # "baseline" | "lqr"
ESTIMATOR  = "truth"      # "truth"    | "mekf"
WHEELS     = "baseline"   # "baseline" | "cw0017"
DESAT      = False        # False      | True
INERTIA    = "uniform"    # "uniform"  | "nonuniform"

# =========================================================
# Baseline spacecraft (original repo values, do not change)
# =========================================================
M_TOTAL = 2.6           # total CubeSat mass [kg]
M_RW    = 0.13          # reaction wheel mass [kg]
SIDE    = 0.1           # CubeSat side length [m]
RW_OFFSET = 0.04        # distance of wheel mass from COM [m]
WHEEL_RADIUS = 0.01     # reaction wheel radius [m]
WHEEL_THICKNESS = 0.005 # reaction wheel thickness [m]

I_BUS = (1/12) * (M_TOTAL - 4*M_RW) * SIDE**2 * np.eye(3)
J_RW_BASELINE = 0.5 * M_RW * (0.02**2)   # NOTE baseline uses 0.02 m, not WHEEL_RADIUS
I_RW_OFFSET = M_RW * RW_OFFSET**2 * np.eye(3)
I = I_BUS + 4 * I_RW_OFFSET
I_INV = np.linalg.inv(I)

TAU_MAX_BASELINE = 0.007          # max torque per wheel [N.m]  (baseline)
RPM_MAX_BASELINE = 8000.0         # max wheel speed [RPM]       (baseline)

# =========================================================
# Realistic 1U case: CubeSpace CW0017 reaction wheel
# [FINDINGS] no datasheet in documents/; values from project findings
# =========================================================
M_RW_CW0017   = 0.060             # wheel mass [kg]                 [FINDINGS]
TAU_MAX_CW0017 = 0.00023          # max torque per wheel [N.m]      [FINDINGS]
H_RATED_CW0017 = 0.00177          # rated angular momentum [N.m.s]  [FINDINGS]
RPM_MAX_CW0017 = 6000.0           # max wheel speed [RPM]           [ASSUMED]
# Rotor spin inertia consistent with rated momentum at max speed:
J_RW_CW0017 = H_RATED_CW0017 / (RPM_MAX_CW0017 * 2*np.pi/60)   # [kg.m^2]

M_TOTAL_1U = 1.3                  # realistic 1U wet mass [kg]  (<2.0 kg limit) [FINDINGS]

# =========================================================
# Reaction wheel pyramid configuration
# =========================================================
RW_AXES = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]], dtype=float)
RW_AXES = np.array([v/np.linalg.norm(v) for v in RW_AXES])

# =========================================================
# Controller (baseline cascaded)
# =========================================================
T_SETTLE = 6.0
ZETA     = 0.707

# =========================================================
# Sensors (all noise params in one place) [ASSUMED, CubeSat-class]
# =========================================================
GYRO_ARW   = np.deg2rad(0.15)/60.0   # angle random walk [rad/s/sqrt(Hz)]  (0.15 deg/sqrt(hr))
GYRO_RRW   = np.deg2rad(0.3)/3600.0  # rate random walk (bias instab.) [rad/s^2/sqrt(Hz)]
GYRO_BIAS0 = np.deg2rad(np.array([0.5,-0.4,0.3]))  # initial gyro bias [rad/s]
SUN_NOISE  = np.deg2rad(0.1)         # sun-sensor measurement noise [rad]
MAG_NOISE  = np.deg2rad(1.0)         # magnetometer measurement noise [rad]
SUN_RATE   = 50.0                    # sun-sensor / mag update rate [Hz]
ECLIPSE_FRAC = 0.35                  # fraction of orbit in eclipse (sun sensor dark)

# =========================================================
# Magnetorquer (bonus desaturation) [ASSUMED / FINDINGS]
# =========================================================
MTQ_DIPOLE_MAX = 0.2                 # max magnetic dipole per axis [A.m^2]  [ASSUMED]
DESAT_GAIN     = 5.0e-4              # cross-product control gain k [1/s] [ASSUMED]
B_FIELD_MAG    = 3.0e-5             # geomagnetic field magnitude in LEO [T] [ASSUMED]

# =========================================================
# Orbit (for magnetic field model, bonus)
# =========================================================
ORBIT_ALT   = 500e3                  # circular LEO altitude [m]   [ASSUMED]
R_EARTH     = 6.371e6                # Earth radius [m]
MU_EARTH    = 3.986e14               # Earth gravitational parameter [m^3/s^2]

# =========================================================
# Simulation
# =========================================================
DT        = 0.1
T_TOTAL   = 10
T_COMMAND = 1.0
T_FAILURE = 2.0
FAILURE_DURATION = 4.0

ROLL_DESIRED  = np.deg2rad(20)
PITCH_DESIRED = np.deg2rad(90)
YAW_DESIRED   = np.deg2rad(60)

# Visualization (legacy, used only by old animation path)
FIGURE_SIZE = (100, 100)
ANIMATION_INTERVAL = 1
AXIS_LIMIT = 0.15
AXIS_LENGTH = 0.12


def _inertia(mode, I_uniform):
    """Return spacecraft bus inertia matrix for the chosen mode."""
    if mode == "uniform":
        return I_uniform.copy()
    # Non-uniform: distinct principal moments around the uniform scalar.
    s = I_uniform[0, 0]
    return np.diag([1.15*s, 1.0*s, 0.85*s])


def build_params(controller=None, estimator=None, wheels=None, desat=None,
                 inertia=None, **overrides):
    """
    Build a flat params dict from the flags. Any flag can be overridden per
    call (used by the results driver to sweep scenarios) and any extra keyword
    overrides a resulting entry (e.g. inertia_scale for the +/-20% case).
    """
    controller = CONTROLLER if controller is None else controller
    estimator  = ESTIMATOR  if estimator  is None else estimator
    wheels     = WHEELS     if wheels     is None else wheels
    desat      = DESAT      if desat      is None else desat
    inertia    = INERTIA    if inertia    is None else inertia

    if wheels == "cw0017":
        m_total = M_TOTAL_1U
        m_rw    = M_RW_CW0017
        tau_max = TAU_MAX_CW0017
        rpm_max = RPM_MAX_CW0017
        j_rw    = J_RW_CW0017
    else:
        m_total = M_TOTAL
        m_rw    = M_RW
        tau_max = TAU_MAX_BASELINE
        rpm_max = RPM_MAX_BASELINE
        j_rw    = J_RW_BASELINE

    # Bus inertia for this mass (uniform cube + wheel offsets), then mode.
    i_bus = (1/12) * (m_total - 4*m_rw) * SIDE**2 * np.eye(3)
    i_off = m_rw * RW_OFFSET**2 * np.eye(3)
    I_uniform = i_bus + 4*i_off
    I_mat = _inertia(inertia, I_uniform)

    w_rw_max = rpm_max * 2*np.pi/60.0

    # Realistic CW0017 wheels have ~30x less torque, so slews take much longer.
    t_total = T_TOTAL if wheels == "baseline" else 60.0
    t_failure = T_FAILURE if wheels == "baseline" else 10.0
    failure_duration = FAILURE_DURATION if wheels == "baseline" else 20.0

    p = dict(
        controller=controller, estimator=estimator, wheels=wheels,
        desat=desat, inertia=inertia,
        I=I_mat, I_inv=np.linalg.inv(I_mat),
        I_true=I_mat.copy(), I_true_inv=np.linalg.inv(I_mat),
        J_RW=j_rw, TAU_MAX=tau_max, W_RW_MAX=w_rw_max,
        RW_AXES=RW_AXES,
        dt=DT, t_total=t_total, t_command=T_COMMAND,
        t_failure=t_failure, failure_duration=failure_duration,
        roll=ROLL_DESIRED, pitch=PITCH_DESIRED, yaw=YAW_DESIRED,
        T_settle=T_SETTLE, zeta=ZETA,
        # LQR tuning knobs (Bryson normalizers / control weights)
        rho_slew=0.1, theta_slew=1.2, rho_fine=1.0, theta_fine=0.02, theta_int=0.05,
        # sensors
        gyro_arw=GYRO_ARW, gyro_rrw=GYRO_RRW, gyro_bias0=GYRO_BIAS0,
        sun_noise=SUN_NOISE, mag_noise=MAG_NOISE, sun_rate=SUN_RATE,
        eclipse_frac=ECLIPSE_FRAC,
        # magnetorquer / orbit
        mtq_dipole_max=MTQ_DIPOLE_MAX, desat_gain=DESAT_GAIN,
        b_field_mag=B_FIELD_MAG, orbit_alt=ORBIT_ALT,
        failure_enabled=False, seed=0,
        # fault tolerance: FDIR reallocates onto healthy wheels; torque_margin
        # derates wheels while all four are healthy to keep failover headroom
        fdir=(controller == "lqr"), torque_margin=1.0,
        # plant bookkeeping: baseline reproduces the original repo exactly
        plant=("baseline" if controller == "baseline" else "fixed"),
        align_err=(controller == "baseline"),
    )
    p.update(overrides)
    # +/-20% inertia robustness: perturb the TRUE plant inertia only; the
    # controller keeps its nominal model, so this is a real model mismatch.
    if "inertia_scale" in overrides:
        s = overrides["inertia_scale"]
        p["I_true"] = I_mat * s
        p["I_true_inv"] = np.linalg.inv(p["I_true"])
    return p
