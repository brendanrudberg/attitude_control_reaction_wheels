"""
Multiplicative Extended Kalman Filter (MEKF) for attitude + gyro bias.

Error state (6): [attitude error da (3), gyro bias error db (3)], with a local
(body-frame) multiplicative error q_true = q_hat (x) dq, dq = [1, da/2]. This
convention gives the clean vector-measurement sensitivity H = [skew(b_pred), 0].
Scalar-first Hamilton quaternions, matching math_functions.py.

Steps per cycle: exact one-step quaternion propagation from the bias-corrected
gyro, covariance P = Phi P Phi^T + Qd, vector-measurement update, then reset of
the error state into the quaternion and bias.
"""
import numpy as np
from scipy.linalg import expm
from math_functions import skew, quat_mult, quat_norm
from sensors import A_of


class MEKF:
    def __init__(self, p):
        self.q = np.array([1.0, 0.0, 0.0, 0.0])
        self.bias = np.zeros(3)
        self.P = np.diag([np.deg2rad(10)**2]*3 + [np.deg2rad(1)**2]*3)
        self.sig_v = p["gyro_arw"]      # ARW [rad/s/sqrt(Hz)]
        self.sig_u = p["gyro_rrw"]      # RRW [rad/s^2/sqrt(Hz)]

    def propagate(self, gyro, dt):
        w = gyro - self.bias
        wn = np.linalg.norm(w)

        # exact one-step quaternion propagation (q_{k+1} = q_k (x) dq_step)
        if wn > 1e-12:
            th = wn * dt
            dq = np.hstack([np.cos(th/2), np.sin(th/2) * w/wn])
        else:
            dq = np.array([1.0, 0.0, 0.0, 0.0])
        self.q = quat_norm(quat_mult(self.q, dq))

        # error-state transition and discrete process noise
        F = np.zeros((6, 6))
        F[:3, :3] = -skew(w)
        F[:3, 3:] = -np.eye(3)
        Phi = expm(F * dt)

        Qd = np.zeros((6, 6))
        Qd[:3, :3] = (self.sig_v**2 * dt + self.sig_u**2 * dt**3 / 3) * np.eye(3)
        Qd[:3, 3:] = -(self.sig_u**2 * dt**2 / 2) * np.eye(3)
        Qd[3:, :3] = -(self.sig_u**2 * dt**2 / 2) * np.eye(3)
        Qd[3:, 3:] = (self.sig_u**2 * dt) * np.eye(3)

        self.P = Phi @ self.P @ Phi.T + Qd

    def update(self, vectors):
        A = A_of(self.q)
        rows_H, res, Rdiag = [], [], []
        for b_meas, r_inertial, sigma in vectors:
            b_pred = A @ r_inertial
            H = np.zeros((3, 6))
            H[:, :3] = skew(b_pred)
            rows_H.append(H)
            res.append(b_meas - b_pred)
            Rdiag.extend([sigma**2]*3)

        H = np.vstack(rows_H)
        y = np.hstack(res)
        R = np.diag(Rdiag)

        S = H @ self.P @ H.T + R
        K = self.P @ H.T @ np.linalg.inv(S)
        dx = K @ y
        self.P = (np.eye(6) - K @ H) @ self.P

        da, db = dx[:3], dx[3:]
        dq = quat_norm(np.hstack([1.0, da/2]))
        self.q = quat_norm(quat_mult(self.q, dq))   # reset error into quaternion
        self.bias = self.bias + db
