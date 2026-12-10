"""Wheel desaturation with magnetorquers (cross-product law)."""
import numpy as np
from config import B_FIELD_MAG, DESAT_GAIN, MTQ_DIPOLE_MAX, MU_EARTH, ORBIT_ALT, R_EARTH
from math_functions import quat_to_dcm


def orbit_period():
    """Circular orbit period [s]."""
    return 2.0 * np.pi * np.sqrt((ORBIT_ALT + R_EARTH)**3 / MU_EARTH)


def field_inertial(t):
    """Dipole field on a circular polar orbit in the x-z plane, inertial frame [T]."""
    u = 2.0 * np.pi * t / orbit_period()    # argument of latitude [rad]
    scale = B_FIELD_MAG * (R_EARTH / (ORBIT_ALT + R_EARTH))**3
    r_hat = np.array([np.cos(u), 0.0, np.sin(u)])
    dipole = np.array([0.0, 0.0, -1.0])     # Earth's dipole points south
    return scale * (3.0 * (dipole @ r_hat) * r_hat - dipole)


def desat_torque(q_true, h_w, t):
    """Return the body torque [N.m] and dipole [A.m^2] for wheel momentum h_w (body frame)."""
    B = quat_to_dcm(q_true).T @ field_inertial(t)
    m = (DESAT_GAIN / (B @ B)) * np.cross(h_w, B)
    m = np.clip(m, -MTQ_DIPOLE_MAX, MTQ_DIPOLE_MAX)
    return np.cross(m, B), m
