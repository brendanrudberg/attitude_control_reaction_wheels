"""
Headless CubeSat ADCS simulation.

``run_sim(params)`` runs one closed-loop simulation and returns a history dict.
It contains no plotting and no backend selection; plotting lives in
``plotting.py``. With baseline flags it reproduces the original repo behaviour.
"""
import numpy as np

from math_functions import (
    euler_to_quat, quat_mult, quat_conj, quat_norm,
)
from dynamics import rk4
from reaction_wheels import addAlignmentErrors, update_reaction_wheels
from controller import cascaded_attitude_controller


def run_sim(p):
    dt = p["dt"]
    N = int(p["t_total"] / dt)
    t = np.arange(N) * dt

    I, I_inv = p["I"], p["I_inv"]                      # controller model (nominal)
    I_plant = p.get("I_true", I)                       # true plant inertia
    I_plant_inv = p.get("I_true_inv", I_inv)
    J_RW, TAU_MAX, W_RW_MAX = p["J_RW"], p["TAU_MAX"], p["W_RW_MAX"]
    RW_AXES = p["RW_AXES"]
    RW_axis = RW_AXES.T                      # 3x4 body<-wheel
    RW_axis_pinv = np.linalg.pinv(RW_axis)   # 4x3

    plant = p.get("plant", "baseline" if p["controller"] == "baseline" else "fixed")
    use_align = p.get("align_err", True)
    RW_axis_dyn = addAlignmentErrors(RW_AXES).T if use_align else RW_axis

    rng = np.random.default_rng(p.get("seed", 0))

    # Optional modules (lazy so baseline has no extra deps)
    lqr = None
    if p["controller"] == "lqr":
        from lqr_controller import TwoModeLQR
        lqr = TwoModeLQR(p)

    sensors = est = None
    if p["estimator"] == "mekf":
        from sensors import SensorSuite
        from mekf import MEKF
        sensors = SensorSuite(p, rng)
        est = MEKF(p)

    desat_fn = None
    if p.get("desat"):
        from magnetics import Desaturator
        desat_fn = Desaturator(p)

    state = np.zeros(7)
    state[0] = 1.0
    w_rw = np.array(p.get("w_rw0", np.zeros(4)), dtype=float)
    gyro_bias = np.array(p["gyro_bias0"], dtype=float)

    qd_cmd = quat_norm(euler_to_quat(p["roll"], p["pitch"], p["yaw"]))

    # Fault detection and torque-margin config (fixed plant only).
    fdir = p.get("fdir", False)
    margin = p.get("torque_margin", 1.0)      # derate each wheel while all 4 are healthy
    live = np.array([True, True, True, True])
    fault_count = np.zeros(4, dtype=int)
    dw_thresh = 0.1 * TAU_MAX / J_RW * dt      # "significant command" threshold on wheel accel

    H = {k: [] for k in (
        "t", "state", "qd", "w_rw", "tau_rw", "tau_body", "tau_sum",
        "H_total", "H_mag", "Hw_mag", "q_err", "mode", "tau_cmd",
        "q_est", "w_est", "bias_est", "att_err_est", "P_diag", "B_body",
        "m_dipole", "err_angle", "n_live",
    )}

    for k in range(N):
        t_now = t[k]
        qd = np.array([1.0, 0, 0, 0]) if t_now < p["t_command"] else qd_cmd

        q_true, w_true = state[:4], state[4:]

        # --- sensing / estimation ---
        if est is not None:
            meas = sensors.measure(q_true, w_true, gyro_bias, t_now)
            gyro = meas["gyro"]
            est.propagate(gyro, dt)
            if meas["vectors"]:
                est.update(meas["vectors"])
            q_hat = est.q
            w_hat = gyro - est.bias
            P_diag = np.diag(est.P).copy()
        else:
            q_hat, w_hat = q_true, w_true
            P_diag = np.zeros(6)

        q_err = quat_mult(quat_conj(qd), q_hat)
        if q_err[0] < 0:
            q_err = -q_err
        err_angle = 2.0 * np.arctan2(np.linalg.norm(q_err[1:]), q_err[0])

        # --- control ---
        h_w_body = RW_axis @ (J_RW * w_rw)
        if lqr is not None:
            tau_cmd, mode = lqr.control(q_err, w_hat, h_w_body, I, dt)
        else:
            tau_cmd, _ = cascaded_attitude_controller(
                q_err[1:], w_hat, I, Ts=p["T_settle"], zeta=p["zeta"],
                omega_max=2.0, torque_max=None,
            )
            mode = 0

        # --- map body torque command to wheel torques ---
        if plant == "baseline":
            tau_rw_cmd = np.clip(RW_axis_pinv @ tau_cmd, -TAU_MAX, TAU_MAX)
        else:
            # Allocate only over wheels believed healthy (3 pyramid wheels still
            # span 3-axis control); wheels react against the body (motor -pinv@u).
            Lidx = np.where(live)[0]
            pinv_L = np.linalg.pinv(RW_axis[:, Lidx])
            tau_rw_cmd = np.zeros(4)
            tau_rw_cmd[Lidx] = -pinv_L @ tau_cmd
            # Derate while all four are healthy to keep failover headroom; use
            # full torque on the survivors once a fault is isolated.
            lim = TAU_MAX * margin if live.all() else TAU_MAX
            m = np.max(np.abs(tau_rw_cmd))
            if m > lim:
                tau_rw_cmd = tau_rw_cmd * (lim / m)

        failure = (p.get("failure_enabled", False)
                   and p["t_failure"] <= t_now <= p["t_failure"] + p["failure_duration"])
        w_rw_prev = w_rw.copy()
        w_rw, tau_rw_actual = update_reaction_wheels(
            w_rw, tau_rw_cmd, J_RW, W_RW_MAX, dt, failure)

        # --- fault detection: wheel commanded to accelerate but speed did not move ---
        if fdir:
            expected_dw = tau_rw_cmd / J_RW * dt
            actual_dw = w_rw - w_rw_prev
            for i in range(4):
                saturated = abs(w_rw_prev[i]) > 0.95 * W_RW_MAX
                if live[i] and not saturated and abs(expected_dw[i]) > dw_thresh \
                        and abs(actual_dw[i]) < 0.3 * abs(expected_dw[i]):
                    fault_count[i] += 1
                else:
                    fault_count[i] = 0
                if fault_count[i] >= 5:
                    live[i] = False

        # --- body torque applied + external (desat) torque ---
        if plant == "baseline":
            tau_body = RW_axis_dyn @ tau_rw_actual
            h_w_gyro = None
        else:
            tau_body = -RW_axis_dyn @ tau_rw_actual     # reaction on body
            h_w_gyro = RW_axis @ (J_RW * w_rw)

        tau_mag = np.zeros(3)
        B_body = np.zeros(3)
        m_dipole = np.zeros(3)
        if desat_fn is not None:
            tau_mag, B_body, m_dipole = desat_fn.torque(q_true, w_rw, t_now)

        tau_total = tau_body + tau_mag
        state = rk4(state, tau_total, dt, I_plant_inv, I_plant, h_w_gyro)
        state[:4] = quat_norm(state[:4])

        # --- gyro bias random walk propagation (truth) ---
        gyro_bias = gyro_bias + p["gyro_rrw"] * np.sqrt(dt) * rng.standard_normal(3)

        # --- momentum bookkeeping ---
        H_tot = I_plant @ w_true + RW_axis @ (J_RW * w_rw)
        Hw = RW_axis @ (J_RW * w_rw)
        tau_sum = tau_body + RW_axis @ tau_rw_actual

        H["t"].append(t_now)
        H["state"].append(state.copy())
        H["qd"].append(qd.copy())
        H["w_rw"].append(w_rw.copy())
        H["tau_rw"].append(tau_rw_actual.copy())
        H["tau_body"].append(tau_body.copy())
        H["tau_cmd"].append(np.asarray(tau_cmd).copy())
        H["tau_sum"].append(tau_sum.copy())
        H["H_total"].append(H_tot.copy())
        H["H_mag"].append(np.linalg.norm(H_tot))
        H["Hw_mag"].append(np.linalg.norm(Hw))
        H["q_err"].append(q_err.copy())
        H["err_angle"].append(err_angle)
        H["mode"].append(mode)
        H["q_est"].append(np.asarray(q_hat).copy())
        H["w_est"].append(np.asarray(w_hat).copy())
        H["bias_est"].append((est.bias.copy() if est is not None else np.zeros(3)))
        # attitude estimate error angle vs truth
        if est is not None:
            # local error consistent with MEKF P: q_true = q_hat (x) dq
            dq = quat_mult(quat_conj(q_hat), q_true)
            if dq[0] < 0:
                dq = -dq
            H["att_err_est"].append(2.0 * dq[1:])   # small-angle error vector [rad]
        else:
            H["att_err_est"].append(np.zeros(3))
        H["P_diag"].append(P_diag)
        H["B_body"].append(B_body.copy())
        H["m_dipole"].append(m_dipole.copy())
        H["n_live"].append(int(live.sum()))

    for key in H:
        H[key] = np.array(H[key])
    H["params"] = p
    return H
