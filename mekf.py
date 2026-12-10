"""
Multiplicative extended Kalman filter for attitude and gyro bias.

Error state: [attitude error (3), bias error (3)]. The attitude error is in the
body frame: q_true = q_hat (x) [1, dtheta/2].
"""
import numpy as np
from scipy.linalg import expm
from config import GYRO_RRW
from math_functions import skew, quat_mult, quat_norm, quat_to_dcm


class MEKF:
    def __init__(self, p):
        self.q = np.array([1.0, 0.0, 0.0, 0.0])
        self.bias = np.zeros(3)
        self.P = np.diag([np.deg2rad(10)**2]*3 + [np.deg2rad(1)**2]*3)
        self.sig_v = p["gyro_arw"]
        self.sig_u = GYRO_RRW

    def propagate(self, gyro, dt):
        w = gyro - self.bias
        rate = np.linalg.norm(w)
        if rate > 1e-12:
            angle = rate * dt
            dq = np.hstack([np.cos(angle/2), np.sin(angle/2) * w/rate])
            self.q = quat_norm(quat_mult(self.q, dq))

        F = np.zeros((6, 6))
        F[:3, :3] = -skew(w)
        F[:3, 3:] = -np.eye(3)
        Phi = expm(F * dt)

        # process noise integrated over one step
        Qd = np.zeros((6, 6))
        Qd[:3, :3] = (self.sig_v**2 * dt + self.sig_u**2 * dt**3 / 3) * np.eye(3)
        Qd[:3, 3:] = -(self.sig_u**2 * dt**2 / 2) * np.eye(3)
        Qd[3:, :3] = -(self.sig_u**2 * dt**2 / 2) * np.eye(3)
        Qd[3:, 3:] = (self.sig_u**2 * dt) * np.eye(3)

        self.P = Phi @ self.P @ Phi.T + Qd

    def update(self, vectors):
        """vectors: list of (measured body vector, inertial reference, noise [rad])."""
        C_transpose = quat_to_dcm(self.q).T
        n = 3 * len(vectors)
        H = np.zeros((n, 6))
        residual = np.zeros(n)
        variance = np.zeros(n)
        for i, (b_meas, reference, sigma) in enumerate(vectors):
            b_pred = C_transpose @ reference
            H[3*i:3*i+3, :3] = skew(b_pred)
            residual[3*i:3*i+3] = b_meas - b_pred
            variance[3*i:3*i+3] = sigma**2

        S = H @ self.P @ H.T + np.diag(variance)
        K = self.P @ H.T @ np.linalg.inv(S)
        dx = K @ residual
        self.P = (np.eye(6) - K @ H) @ self.P

        dq = quat_norm(np.hstack([1.0, dx[:3]/2]))
        self.q = quat_norm(quat_mult(self.q, dq))
        self.bias = self.bias + dx[3:]
