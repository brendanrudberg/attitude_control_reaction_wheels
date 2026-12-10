"""Wheel misalignment used by the original plant, and the wheel speed update."""
import numpy as np
from math_functions import skew


def misaligned_axes(rw_axes):
    """Tilt each wheel axis by 10 deg about a fixed random direction (original repo)."""
    theta = np.deg2rad(10.0)
    np.random.seed(0)
    tilt_axes = np.random.randn(4, 3)
    tilted = np.zeros_like(rw_axes)
    for i in range(4):
        n = tilt_axes[i] / np.linalg.norm(tilt_axes[i])
        R = np.cos(theta)*np.eye(3) + np.sin(theta)*skew(n) + (1 - np.cos(theta))*np.outer(n, n)
        tilted[i] = R @ rw_axes[i]
    return tilted


def update_reaction_wheels(w_rw, tau_cmd, p, wheel_1_failed):
    """Return the new wheel speeds [rad/s] and the torque each wheel delivered [N.m]."""
    w_max = p["W_RW_MAX"]
    tau = tau_cmd.copy()
    tau[np.abs(w_rw) >= w_max] = 0.0
    if wheel_1_failed:
        tau[0] = 0.0
    w_rw_new = np.clip(w_rw + tau / p["J_RW"] * p["dt"], -w_max, w_max)
    return w_rw_new, tau
