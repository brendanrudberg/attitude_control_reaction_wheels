"""
Magnetorquer reaction-wheel desaturation (bonus).

Cross-product control law:
    m       = (k / |B|^2) * (h_wheels x B)
    tau_mag = m x B  =  -k * (component of h_wheels perpendicular to B)
so only wheel momentum perpendicular to the local field B can be removed at any
instant; over an orbit B rotates and all components become dumpable. The dipole
m is clipped to the magnetorquer limit. B comes from a non-tilted dipole Earth
field along a circular polar LEO orbit, rotated into the body frame with the true
attitude.
"""
import numpy as np
from config import MU_EARTH, R_EARTH
from math_functions import quat_to_dcm


def orbit_period(p):
    """Circular orbit period [s]."""
    return 2.0 * np.pi * np.sqrt((p["orbit_alt"] + R_EARTH)**3 / MU_EARTH)


def dipole_field_inertial(t, p):
    """Non-tilted dipole along a circular polar orbit in the x-z plane, inertial frame [T]."""
    r = p["orbit_alt"] + R_EARTH
    u = 2.0 * np.pi * t / orbit_period(p)  # argument of latitude [rad]
    scale = p["b_field_mag"] * (R_EARTH / r)**3
    r_hat = np.array([np.cos(u), 0.0, np.sin(u)])
    dipole = np.array([0.0, 0.0, -1.0])    # Earth's dipole points south
    return scale * (3.0 * (dipole @ r_hat) * r_hat - dipole)


class Desaturator:
    def __init__(self, p):
        self.p = p
        self.RW_axis = p["RW_AXES"].T
        self.J_RW = p["J_RW"]
        self.k = p["desat_gain"]
        self.m_max = p["mtq_dipole_max"]

    def torque(self, q_true, w_rw, t):
        B_in = dipole_field_inertial(t, self.p)
        C = quat_to_dcm(q_true)                 # body->inertial
        B_body = C.T @ B_in                     # inertial->body
        h_w = self.RW_axis @ (self.J_RW * w_rw)

        m = (self.k / (B_body @ B_body)) * np.cross(h_w, B_body)
        m = np.clip(m, -self.m_max, self.m_max)
        tau = np.cross(m, B_body)
        return tau, m
