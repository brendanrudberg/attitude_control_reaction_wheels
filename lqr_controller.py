"""
Two-mode LQR attitude controller.

Slew mode: x = [a, omega], with a = 2*vec(q_err) the attitude error [rad].
Fine mode: x = [a, omega, integral of a].
"""
import numpy as np
from scipy.linalg import solve_continuous_are
import config


def lqr_gain(A, B, Q, R):
    P = solve_continuous_are(A, B, Q, R)
    return np.linalg.solve(R, B.T @ P)


class TwoModeLQR:
    def __init__(self, p):
        # largest body torque [N.m] and body rate [rad/s] the wheels can give about
        # the x axis; the pyramid gives the same values about y and z
        wheel_share = np.max(np.abs(np.linalg.pinv(config.RW_AXES.T)[:, 0]))
        self.u_max = p["TAU_MAX"] / wheel_share
        h_max = p["J_RW"] * p["W_RW_MAX"] / wheel_share
        self.omega_max = h_max / p["I"][0, 0]

        # each weight is the inverse square of the largest acceptable value
        q_omega = 1 / self.omega_max**2
        O = np.zeros((3, 3))
        E = np.eye(3)
        I_inv = np.linalg.inv(p["I"])

        self.A_slew = np.block([[O, E], [O, O]])
        self.B_slew = np.vstack([O, I_inv])
        Q = np.diag([1/config.THETA_SLEW**2]*3 + [q_omega]*3)
        R = E / self.u_max**2 * config.RHO_SLEW
        self.K_slew = lqr_gain(self.A_slew, self.B_slew, Q, R)

        self.A_fine = np.block([[O, E, O], [O, O, O], [E, O, O]])
        self.B_fine = np.vstack([O, I_inv, O])
        Q = np.diag([1/config.THETA_FINE**2]*3 + [q_omega]*3 + [1/config.THETA_INT**2]*3)
        R = E / self.u_max**2 * p["rho_fine"]
        self.K_fine = lqr_gain(self.A_fine, self.B_fine, Q, R)

        self.mode = 0               # 0 = slew, 1 = fine
        self.z = np.zeros(3)        # integral of attitude error [rad.s]

    def poles(self):
        """Closed-loop poles of each mode [rad/s]."""
        slew = np.linalg.eigvals(self.A_slew - self.B_slew @ self.K_slew)
        fine = np.linalg.eigvals(self.A_fine - self.B_fine @ self.K_fine)
        return slew, fine

    def control(self, q_err, omega, h_w, I, dt):
        """Return the commanded body torque [N.m] and the mode."""
        a = 2.0 * q_err[1:]
        angle = 2.0 * np.arctan2(np.linalg.norm(q_err[1:]), q_err[0])
        rate = np.linalg.norm(omega)

        if self.mode == 0 and angle < config.ENTER_FINE_ANGLE and rate < config.ENTER_FINE_RATE:
            self.mode = 1
            self.z = np.zeros(3)
        elif self.mode == 1 and angle > config.EXIT_FINE_ANGLE:
            self.mode = 0

        if self.mode == 1:
            u = -self.K_fine @ np.hstack([a, omega, self.z])
            # integrate only while the command is below the torque limit
            if np.max(np.abs(u)) < self.u_max:
                self.z = self.z + a * dt
                u = -self.K_fine @ np.hstack([a, omega, self.z])
        else:
            u = -self.K_slew @ np.hstack([a, omega])

        # cancel the gyroscopic torque
        u = u + np.cross(omega, I @ omega + h_w)
        return u, self.mode
