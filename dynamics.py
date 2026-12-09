"""
Rigid-body attitude dynamics and RK4 integration.

With ``h_w`` (wheel angular momentum in the body frame) left at zero this
reproduces the original baseline dynamics exactly. When ``h_w`` is supplied the
gyroscopic term becomes w x (I w + h_w), the correct form for a spacecraft
carrying spinning reaction wheels.
"""
import numpy as np
from math_functions import skew


def dynamics(x, torque, I_inv, I, h_w=None):
    q, w = x[:4], x[4:]
    if h_w is None:
        h_w = np.zeros(3)
    wdot = I_inv @ (torque - np.cross(w, I @ w + h_w))
    Omega = np.zeros((4, 4))
    Omega[0, 1:] = -w
    Omega[1:, 0] = w
    Omega[1:, 1:] = -skew(w)
    qdot = 0.5 * Omega @ q
    return np.hstack([qdot, wdot])


def rk4(x, torque, dt, I_inv, I, h_w=None):
    k1 = dynamics(x, torque, I_inv, I, h_w)
    k2 = dynamics(x + dt/2*k1, torque, I_inv, I, h_w)
    k3 = dynamics(x + dt/2*k2, torque, I_inv, I, h_w)
    k4 = dynamics(x + dt*k3, torque, I_inv, I, h_w)
    return x + dt/6*(k1 + 2*k2 + 2*k3 + k4)
