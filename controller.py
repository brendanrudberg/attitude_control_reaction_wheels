"""
Baseline cascaded attitude controller (from the original repo): an outer
quaternion-error to rate-command loop and an inner rate-error to torque loop.
"""
import numpy as np


def cascaded_attitude_controller(q_err_vec, omega, J, Ts=6.0, zeta=1/np.sqrt(2),
                                 omega_max=1.0):
    """Return (tau, omega_cmd): body torque [N.m] and commanded body rate [rad/s]."""
    omega_n = 4.0 / (zeta * Ts)

    # outer loop: quaternion error -> rate command, with rate saturation
    omega_cmd = -2.0 * omega_n * q_err_vec
    norm = np.linalg.norm(omega_cmd)
    if norm > omega_max:
        omega_cmd = omega_cmd / norm * omega_max

    # inner loop: rate error -> torque
    tau = -(J * 5.0 * omega_n) @ (omega - omega_cmd)
    return tau, omega_cmd
