"""
Reaction wheel alignment errors and speed update.
"""
import numpy as np


def addAlignmentErrors(rw_axes_control):
    """Tilt each nominal wheel axis by 10 deg about a fixed random direction (seeded)."""
    theta_off = np.deg2rad(10.0)
    np.random.seed(0)                      # fixed so the baseline run is reproducible
    perturb = np.random.randn(4, 3)
    perturb = perturb / np.linalg.norm(perturb, axis=1)[:, None]

    rw_axes_dyn = np.zeros_like(rw_axes_control)
    for i in range(4):
        axis = perturb[i]
        cos_t, sin_t = np.cos(theta_off), np.sin(theta_off)
        cross = np.array([[0, -axis[2], axis[1]],
                          [axis[2], 0, -axis[0]],
                          [-axis[1], axis[0], 0]])
        R = cos_t*np.eye(3) + sin_t*cross + (1-cos_t)*np.outer(axis, axis)
        rw_axes_dyn[i] = R @ rw_axes_control[i]
        rw_axes_dyn[i] /= np.linalg.norm(rw_axes_dyn[i])
    return rw_axes_dyn


def update_reaction_wheels(w_rw, tau_rw_cmd, J_rw, w_rw_max, dt, failure=False):
    """Advance wheel speeds one step (explicit Euler). A saturated wheel takes no torque."""
    tau_rw_actual = tau_rw_cmd.copy()
    tau_rw_actual[np.abs(w_rw) >= w_rw_max] = 0.0   # saturated wheels: no torque
    if failure:
        tau_rw_actual[0] = 0.0                       # reaction wheel 1 failed
    w_rw_new = np.clip(w_rw + tau_rw_actual / J_rw * dt, -w_rw_max, w_rw_max)
    return w_rw_new, tau_rw_actual
