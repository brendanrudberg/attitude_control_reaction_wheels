"""
Magnetorquer reaction-wheel desaturation (bonus).

Cross-product control law:
    m       = (k / |B|^2) * (h_wheels x B)
    tau_mag = m x B  =  -k * (component of h_wheels perpendicular to B)
so only wheel momentum perpendicular to the local field B can be removed at any
instant; over an orbit B rotates and all components become dumpable. The dipole
m is clipped to the magnetorquer limit. B comes from a tilted-dipole Earth field
along a circular LEO orbit, rotated into the body frame with the true attitude.
"""
import numpy as np
from math_functions import quat_to_dcm

B0 = 3.12e-5    # mean geomagnetic field strength at Earth's surface [T] [ASSUMED]


def dipole_field_inertial(t, p):
    """Simple non-tilted dipole along a circular polar orbit, inertial frame [T]."""
    r = p["orbit_alt"] + 6.371e6
    n = np.sqrt(3.986e14 / r**3)          # orbital rate [rad/s]
    u = n * t                              # argument of latitude
    scale = B0 * (6.371e6 / r)**3
    # Polar orbit dipole approximation (Wertz-style): radial/along-track swing.
    bx = -2.0 * np.sin(u)
    by = 0.0 * u
    bz = np.cos(u)
    return scale * np.array([bx, by, bz])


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

        b2 = B_body @ B_body
        if b2 < 1e-18:
            return np.zeros(3), B_body, np.zeros(3)
        m = (self.k / b2) * np.cross(h_w, B_body)
        m = np.clip(m, -self.m_max, self.m_max)
        tau = np.cross(m, B_body)
        return tau, B_body, m
