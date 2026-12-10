"""Parameters for the CubeSat ADCS simulation. SI units unless noted.

Values marked [FINDINGS] come from the project notes and values marked [ASSUMED]
are estimates. Neither has a datasheet in documents/.
"""
import numpy as np

# Wheel spin axes in the body frame, one per row
RW_AXES = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float)
RW_AXES = np.array([v/np.linalg.norm(v) for v in RW_AXES])

SIDE = 0.1              # CubeSat side length [m]
RW_OFFSET = 0.04        # distance of each wheel from the centre of mass [m]

# Original repo spacecraft and wheels
M_TOTAL_ORIGINAL = 2.6                              # [kg]
M_RW_ORIGINAL = 0.13                                # [kg]
J_RW_ORIGINAL = 0.5 * M_RW_ORIGINAL * (0.02**2)     # 0.02 m rotor radius [kg.m^2]
TAU_MAX_ORIGINAL = 0.007                            # [N.m]
RPM_MAX_ORIGINAL = 8000.0

# 1U spacecraft with CubeSpace CW0017 wheels
M_TOTAL_1U = 1.3                # [kg]                          [FINDINGS]
M_RW_CW0017 = 0.060             # [kg]                          [FINDINGS]
TAU_MAX_CW0017 = 0.00023        # [N.m]                         [FINDINGS]
H_RATED_CW0017 = 0.00177        # rated momentum [N.m.s]        [FINDINGS]
RPM_MAX_CW0017 = 6000.0         #                               [ASSUMED]
J_RW_CW0017 = H_RATED_CW0017 / (RPM_MAX_CW0017 * 2*np.pi/60)    # [kg.m^2]

# Baseline cascaded controller
T_SETTLE = 6.0          # [s]
ZETA = 0.707
OMEGA_MAX = 2.0         # rate-command limit [rad/s]

# LQR weights: largest acceptable values
THETA_SLEW = 1.2        # attitude error, slew mode [rad]
RHO_SLEW = 0.1          # control weight, slew mode
THETA_FINE = 0.02       # attitude error, fine mode [rad]
RHO_FINE = 1.0          # control weight, fine mode
THETA_INT = 0.05        # integral of attitude error, fine mode [rad.s]

# LQR mode switching
ENTER_FINE_ANGLE = np.deg2rad(5.0)      # [rad]
ENTER_FINE_RATE = 0.02                  # [rad/s]
EXIT_FINE_ANGLE = np.deg2rad(15.0)      # [rad]

# Sensors
GYRO_ARW = np.deg2rad(0.15)/60.0        # angle random walk [rad/s/sqrt(Hz)], Paluszek Table 11.2
GYRO_RRW = np.deg2rad(0.3)/3600.0       # bias drift [rad/s^2/sqrt(Hz)]         [ASSUMED]
GYRO_BIAS0 = np.deg2rad(np.array([0.5, -0.4, 0.3]))     # initial bias [rad/s]  [ASSUMED]
SUN_NOISE = np.deg2rad(0.1)             # noise per axis [rad]                  [ASSUMED]
MAG_NOISE = np.deg2rad(1.0)             # noise per axis [rad]                  [ASSUMED]

# Magnetorquers and orbit
MTQ_DIPOLE_MAX = 0.2    # per axis [A.m^2]                          [ASSUMED]
DESAT_GAIN = 5.0e-4     # [1/s]
B_FIELD_MAG = 3.12e-5   # field at the equator on the surface [T]   [ASSUMED]
ORBIT_ALT = 500e3       # circular orbit altitude [m]               [ASSUMED]
R_EARTH = 6.371e6       # [m]
MU_EARTH = 3.986e14     # [m^3/s^2]


def build_params(**settings):
    """Return the parameters of one run. Keyword arguments replace the defaults."""
    p = dict(
        controller="lqr",       # "baseline" or "lqr"
        estimator="mekf",       # "truth" or "mekf"
        wheels="cw0017",        # "original" or "cw0017"
        plant="corrected",      # "original" or "corrected"
        fault_detection=True,   # used by the LQR design only
        desat=False,
        dt=0.1,                 # [s]
        t_total=60.0,           # [s]
        t_command=1.0,          # time of the slew command [s]
        t_failure=None,         # time wheel 1 fails for good [s]
        roll=np.deg2rad(20), pitch=np.deg2rad(90), yaw=np.deg2rad(60),
        w_rw0=np.zeros(4),      # initial wheel speeds [rad/s]
        inertia_scale=1.0,      # true inertia / controller inertia
        gyro_arw=GYRO_ARW,
        mag_noise=MAG_NOISE,
        rho_fine=RHO_FINE,
        seed=0,
    )
    p.update(settings)

    if p["wheels"] == "cw0017":
        m_total, m_rw = M_TOTAL_1U, M_RW_CW0017
        p["TAU_MAX"] = TAU_MAX_CW0017
        p["J_RW"] = J_RW_CW0017
        p["W_RW_MAX"] = RPM_MAX_CW0017 * 2*np.pi/60.0
    else:
        m_total, m_rw = M_TOTAL_ORIGINAL, M_RW_ORIGINAL
        p["TAU_MAX"] = TAU_MAX_ORIGINAL
        p["J_RW"] = J_RW_ORIGINAL
        p["W_RW_MAX"] = RPM_MAX_ORIGINAL * 2*np.pi/60.0

    # uniform cube plus four offset wheels
    I_cube = (1/12) * (m_total - 4*m_rw) * SIDE**2 * np.eye(3)
    I_wheel = m_rw * RW_OFFSET**2 * np.eye(3)
    p["I"] = I_cube + 4*I_wheel                     # controller model
    p["I_true"] = p["I"] * p["inertia_scale"]       # plant
    return p
