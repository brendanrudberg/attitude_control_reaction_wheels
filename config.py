"""Parameters for the CubeSat ADCS simulation. SI units unless noted.

Component values cite a datasheet in documents/ where one covers them. Values
marked [ASSUMED] have no datasheet source.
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

# 1U spacecraft with CubeSpace CW0017 wheels.
# Wheel source: CubeSpace Gen 2 Actuators brochure (2023), p. 2
M_TOTAL_1U = 1.3                # [kg] [ASSUMED]; 1U typical maximum is 2.00 kg, CDS Rev 14.1, p. 12
M_RW_CW0017 = 0.060             # [kg]
TAU_MAX_CW0017 = 0.00023        # saturation torque [N.m]
H_RATED_CW0017 = 0.00177        # momentum at 6000 rpm [N.m.s]
RPM_MAX_CW0017 = 6000.0         # rated-momentum speed; the hardware maximum is 8000 rpm
J_RW_CW0017 = H_RATED_CW0017 / (RPM_MAX_CW0017 * 2*np.pi/60)    # [kg.m^2]

# Baseline cascaded controller
T_SETTLE = 6.0          # [s]
ZETA = 0.707
OMEGA_MAX = 2.0         # rate-command limit [rad/s]

# LQR weights: largest acceptable values
THETA_SLEW = np.pi      # attitude error, slew mode [rad]
RHO_SLEW = 0.02         # control weight, slew mode
THETA_FINE = 0.02       # attitude error, fine mode [rad]
RHO_FINE = 1.0          # control weight, fine mode
THETA_INT = 0.05        # integral of attitude error, fine mode [rad.s]

# LQR mode switching
ENTER_FINE_ANGLE = np.deg2rad(5.0)      # [rad]
ENTER_FINE_RATE = 0.02                  # [rad/s]
EXIT_FINE_ANGLE = np.deg2rad(15.0)      # [rad]

# Sensors
# The Epson M-G370PDS0 gyro is specified at 0.03 deg/sqrt(h) (brief sheet, p. 1-2).
# The simulation keeps a higher value: 0.15 deg/sqrt(h), Paluszek Table 11.2.
GYRO_ARW = np.deg2rad(0.15)/60.0        # angle random walk [rad/s/sqrt(Hz)]
GYRO_RRW = np.deg2rad(0.3)/3600.0       # bias drift [rad/s^2/sqrt(Hz)]         [ASSUMED]
GYRO_BIAS0 = np.deg2rad(np.array([0.5, -0.4, 0.3]))     # initial bias [rad/s]  [ASSUMED]
SUN_NOISE = np.deg2rad(0.1)             # per axis [rad], NewSpace NFSS-411 datasheet, p. 1
# Effective error: sensor noise, field-model error and spacecraft magnetic fields.
# Raw noise of the CubeMag Compact is only 120 nT (3-sigma), product page, p. 2.
MAG_NOISE = np.deg2rad(1.0)             # per axis [rad]                        [ASSUMED]

# Magnetorquers and orbit
MTQ_DIPOLE_MAX = 0.2    # per axis [A.m^2], CubeSpace CR0002, Gen 2 Actuators brochure, p. 2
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
