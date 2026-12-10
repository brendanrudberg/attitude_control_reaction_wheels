"""Closed-loop CubeSat attitude simulation."""
import numpy as np

from config import GYRO_BIAS0, GYRO_RRW, RW_AXES
from controller import cascaded_attitude_controller
from dynamics import rk4
from lqr_controller import TwoModeLQR
from magnetics import desat_torque
from math_functions import euler_to_quat, quat_conj, quat_mult, quat_norm
from mekf import MEKF
from reaction_wheels import misaligned_axes, update_reaction_wheels
from sensors import measure_gyro, measure_vectors


def quat_error(q_ref, q):
    """Rotation from q_ref to q, with a non-negative scalar part."""
    q_err = quat_mult(quat_conj(q_ref), q)
    if q_err[0] < 0:
        q_err = -q_err
    return q_err


def allocate_torque(tau_body, live, tau_max):
    """Share a body torque among the live wheels, scaling all of them at the limit."""
    live_index = np.where(live)[0]
    tau_rw = np.zeros(4)
    # the body feels the opposite of the wheel torque
    tau_rw[live_index] = -np.linalg.pinv(RW_AXES.T[:, live_index]) @ tau_body
    largest = np.max(np.abs(tau_rw))
    if largest > tau_max:
        tau_rw = tau_rw * (tau_max / largest)
    return tau_rw


def detect_faults(live, fault_count, tau_cmd, w_before, w_after, p):
    """Mark a wheel as failed after five steps in which its speed ignores the command."""
    dw_min = 0.1 * p["TAU_MAX"] / p["J_RW"] * p["dt"]   # smallest command that is checked
    for i in range(4):
        dw_expected = abs(tau_cmd[i] / p["J_RW"] * p["dt"])
        dw_actual = abs(w_after[i] - w_before[i])
        near_limit = abs(w_before[i]) > 0.95 * p["W_RW_MAX"]
        if live[i] and not near_limit and dw_expected > dw_min and dw_actual < 0.3 * dw_expected:
            fault_count[i] += 1
        else:
            fault_count[i] = 0
        if fault_count[i] >= 5:
            live[i] = False


def run_sim(p):
    """Run one simulation and return a dict of time histories."""
    dt = p["dt"]
    N = int(p["t_total"] / dt)
    t = np.arange(N) * dt

    I = p["I"]
    I_true = p["I_true"]
    I_true_inv = np.linalg.inv(I_true)
    J_RW, TAU_MAX = p["J_RW"], p["TAU_MAX"]
    axes = RW_AXES.T                        # wheel to body (3x4)
    axes_pinv = np.linalg.pinv(axes)
    original_plant = p["plant"] == "original"

    rng = np.random.default_rng(p["seed"])
    use_lqr = p["controller"] == "lqr"
    use_mekf = p["estimator"] == "mekf"
    lqr = TwoModeLQR(p)
    mekf = MEKF(p)

    state = np.array([1.0, 0, 0, 0, 0, 0, 0])   # quaternion, body rate
    w_rw = np.array(p["w_rw0"], dtype=float)
    gyro_bias = GYRO_BIAS0.copy()
    live = np.array([True, True, True, True])
    fault_count = np.zeros(4, dtype=int)
    mode = 0

    q_start = np.array([1.0, 0, 0, 0])
    q_target = quat_norm(euler_to_quat(p["roll"], p["pitch"], p["yaw"]))

    names = ["t", "rate", "w_rw", "H_mag", "Hw_mag", "err_angle", "mode",
             "bias_est", "att_err_est", "P_diag", "m_dipole", "n_live"]
    H = {name: [] for name in names}

    for k in range(N):
        if t[k] < p["t_command"]:
            q_ref = q_start
        else:
            q_ref = q_target
        q_true, w_true = state[:4], state[4:]

        # sensing and estimation
        if use_mekf:
            gyro = measure_gyro(w_true, gyro_bias, p, rng)
            vectors = measure_vectors(q_true, p, rng)
            if k > 0:
                # mean of the gyro samples at the two ends of the step
                mekf.propagate(0.5 * (gyro_prev + gyro), dt)
            gyro_prev = gyro
            mekf.update(vectors)
            q_hat = mekf.q
            w_hat = gyro - mekf.bias
        else:
            q_hat, w_hat = q_true, w_true

        # errors against the true attitude
        q_err_true = quat_error(q_ref, q_true)
        H["t"].append(t[k])
        H["err_angle"].append(2.0 * np.arctan2(np.linalg.norm(q_err_true[1:]), q_err_true[0]))
        H["att_err_est"].append(2.0 * quat_error(q_hat, q_true)[1:])
        H["bias_est"].append(mekf.bias)
        H["P_diag"].append(np.diag(mekf.P))

        # body torque command and wheel torque commands
        q_err = quat_error(q_ref, q_hat)
        if use_lqr:
            tau_cmd, mode = lqr.control(q_err, w_hat, axes @ (J_RW * w_rw), I, dt)
            tau_rw_cmd = allocate_torque(tau_cmd, live, TAU_MAX)
        else:
            tau_cmd = cascaded_attitude_controller(q_err[1:], w_hat, I)
            if original_plant:
                tau_rw_cmd = axes_pinv @ tau_cmd
            else:
                tau_rw_cmd = -axes_pinv @ tau_cmd
            tau_rw_cmd = np.clip(tau_rw_cmd, -TAU_MAX, TAU_MAX)

        # wheels
        wheel_1_failed = p["t_failure"] is not None and t[k] >= p["t_failure"]
        w_rw_prev = w_rw
        w_rw, tau_rw = update_reaction_wheels(w_rw, tau_rw_cmd, p, wheel_1_failed)
        if use_lqr and p["fault_detection"]:
            detect_faults(live, fault_count, tau_rw_cmd, w_rw_prev, w_rw, p)
        h_w = axes @ (J_RW * w_rw)

        # torque on the body
        if original_plant:
            # the original code uses the wrong sign and leaves out wheel momentum
            tau_body = misaligned_axes(RW_AXES).T @ tau_rw
            h_w_plant = np.zeros(3)
        else:
            tau_body = -axes @ tau_rw
            h_w_plant = h_w
        m_dipole = np.zeros(3)
        if p["desat"]:
            tau_mag, m_dipole = desat_torque(q_true, h_w, t[k])
            tau_body = tau_body + tau_mag

        state = rk4(state, tau_body, dt, I_true_inv, I_true, h_w_plant)
        state[:4] = quat_norm(state[:4])
        gyro_bias = gyro_bias + GYRO_RRW * np.sqrt(dt) * rng.standard_normal(3)

        H["mode"].append(mode)
        H["n_live"].append(int(live.sum()))
        H["m_dipole"].append(m_dipole)
        H["rate"].append(state[4:])
        H["w_rw"].append(w_rw)
        H["Hw_mag"].append(np.linalg.norm(h_w))
        H["H_mag"].append(np.linalg.norm(I_true @ state[4:] + h_w))

    for name in names:
        H[name] = np.array(H[name])
    return H
