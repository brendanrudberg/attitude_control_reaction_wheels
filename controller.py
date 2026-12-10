"""Baseline cascaded attitude controller from the original repo."""
import numpy as np
from config import T_SETTLE, ZETA, OMEGA_MAX


def cascaded_attitude_controller(q_err_vec, omega, I):
    """Return the commanded body torque [N.m]."""
    omega_n = 4.0 / (ZETA * T_SETTLE)

    # outer loop: quaternion error to rate command
    omega_cmd = -2.0 * omega_n * q_err_vec
    norm = np.linalg.norm(omega_cmd)
    if norm > OMEGA_MAX:
        omega_cmd = omega_cmd / norm * OMEGA_MAX

    # inner loop: rate error to torque
    return -(I * 5.0 * omega_n) @ (omega - omega_cmd)
