"""
Two-mode gain-scheduled LQR attitude controller.

State for gain design: x = [attitude-error vector (3), body rate (3)], with the
small-angle identity a ~= dtheta ~= 2*vec(q_err), linearized about the target:

    a_dot     = omega
    omega_dot = I^-1 * u

giving A = [[0, I3],[0, 0]], B = [[0],[I^-1]]. Gains come from the continuous
ARE (scipy.linalg.solve_continuous_are). The fine mode adds an integral-of-
attitude-error state to remove steady-state error.

Two gain sets: slew (get there fast without hard saturation) and fine (stiffer,
higher-bandwidth hold). Switching uses hysteresis so it cannot chatter, and the
integrator resets on entry to fine mode.
"""
import numpy as np
from scipy.linalg import solve_continuous_are


def _lqr(A, B, Q, R):
    P = solve_continuous_are(A, B, Q, R)
    return np.linalg.solve(R, B.T @ P)


class TwoModeLQR:
    def __init__(self, p):
        self.I = p["I"]
        Iinv = p["I_inv"]
        RW_axis = p["RW_AXES"].T
        pinv = np.linalg.pinv(RW_axis)

        # Body-torque and body-momentum capacity about the weakest body axis.
        dirs = np.eye(3)
        self.u_max = min(p["TAU_MAX"] / np.max(np.abs(pinv @ d)) for d in dirs)
        h_cap = p["J_RW"] * p["W_RW_MAX"]
        h_body = min(h_cap / np.max(np.abs(pinv @ d)) for d in dirs)
        self.omega_cap = h_body / np.max(np.diag(self.I))

        A = np.block([[np.zeros((3, 3)), np.eye(3)],
                      [np.zeros((3, 3)), np.zeros((3, 3))]])
        B = np.vstack([np.zeros((3, 3)), Iinv])

        # Each weight is the inverse square of the largest acceptable value.
        om = self.omega_cap
        R_slew = np.eye(3) / self.u_max**2 * p["rho_slew"]
        R_fine = np.eye(3) / self.u_max**2 * p["rho_fine"]

        th_slew = p["theta_slew"]     # rad, large-error normalizer
        th_fine = p["theta_fine"]    # rad, ~1 deg, stiff hold
        Q_slew = np.diag([1/th_slew**2]*3 + [1/om**2]*3)

        self.K_slew = _lqr(A, B, Q_slew, R_slew)

        # Fine mode with integral state: x = [a, omega, integral(a)]
        Aa = np.block([
            [np.zeros((3, 3)), np.eye(3),        np.zeros((3, 3))],
            [np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))],
            [np.eye(3),        np.zeros((3, 3)), np.zeros((3, 3))],
        ])
        Ba = np.vstack([np.zeros((3, 3)), Iinv, np.zeros((3, 3))])
        ki = 1.0 / p["theta_int"]**2
        Q_fine = np.diag([1/th_fine**2]*3 + [1/om**2]*3 + [ki]*3)
        self.K_fine = _lqr(Aa, Ba, Q_fine, R_fine)

        # Switching thresholds (hysteresis).
        self.enter_fine_ang = np.deg2rad(p["enter_fine_deg"])
        self.enter_fine_rate = p["enter_fine_rate"]             # rad/s
        self.exit_fine_ang = np.deg2rad(p["exit_fine_deg"])

        self.mode = 0            # 0 = slew, 1 = fine
        self.z = np.zeros(3)     # integral of attitude error

        self._A, self._B = A, B
        self._Aa, self._Ba = Aa, Ba

    def closed_loop_summary(self):
        """Poles [rad/s] and 2% settling time [s] of each closed-loop design."""
        summary = {}
        closed_loop = {"slew": self._A - self._B @ self.K_slew,
                       "fine": self._Aa - self._Ba @ self.K_fine}
        for name, A_cl in closed_loop.items():
            poles = np.linalg.eigvals(A_cl)
            summary[name] = dict(
                poles=[f"{pole:.2f}" for pole in poles],
                min_damping=float(np.min(-poles.real / np.abs(poles))),
                settle_s=float(4.0 / np.min(-poles.real)),
            )
        summary["u_max_Nm"] = float(self.u_max)
        summary["omega_cap_rad_s"] = float(self.omega_cap)
        return summary

    def control(self, q_err, omega, h_w, I, dt):
        a = 2.0 * q_err[1:]                     # full vector part (bounded for large slews)
        ang = 2.0 * np.arctan2(np.linalg.norm(q_err[1:]), q_err[0])
        rate = np.linalg.norm(omega)

        if self.mode == 0 and ang < self.enter_fine_ang and rate < self.enter_fine_rate:
            self.mode = 1
            self.z = np.zeros(3)                # reset integrator on entry
        elif self.mode == 1 and ang > self.exit_fine_ang:
            self.mode = 0

        if self.mode == 1:
            # anti-windup: only integrate when the feedback command is unsaturated
            u_fb = -(self.K_fine[:, :3] @ a + self.K_fine[:, 3:6] @ omega
                     + self.K_fine[:, 6:] @ self.z)
            if np.max(np.abs(u_fb)) < self.u_max:
                self.z = self.z + a * dt
            x = np.hstack([a, omega, self.z])
            u = -self.K_fine @ x
        else:
            x = np.hstack([a, omega])
            u = -self.K_slew @ x

        u = u + np.cross(omega, I @ omega + h_w)   # gyroscopic feedforward
        return u, self.mode
