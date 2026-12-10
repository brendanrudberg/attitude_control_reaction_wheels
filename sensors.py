"""
Sensor models: 3-axis gyro, sun sensor, magnetometer.

Frames: quat_to_dcm(q) maps body->inertial (as used by the repo's plotting), so
A(q) = quat_to_dcm(q).T maps an inertial reference vector into the body frame.
A sun sensor measures one body-frame unit vector; in eclipse it is unavailable,
so the magnetometer (a second, non-parallel reference) is needed for full 3-axis
attitude. The two references are fixed inertial directions. All noise parameters
live in config.py.
"""
import numpy as np
from math_functions import quat_to_dcm

SUN_INERTIAL = np.array([1.0, 0.0, 0.0])
MAG_INERTIAL = np.array([0.0, 0.0, 1.0])


def A_of(q):
    return quat_to_dcm(q).T


class SensorSuite:
    def __init__(self, p, rng):
        self.p = p
        self.rng = rng
        self.gyro_sigma = p["gyro_arw"] / np.sqrt(p["dt"])   # discrete gyro white noise [rad/s]
        self.sun_sigma = p["sun_noise"]
        self.mag_sigma = p["mag_noise"]
        self.eclipse_window = p["eclipse_window"]

    def _in_eclipse(self, t):
        w = self.eclipse_window
        return w is not None and w[0] <= t <= w[1]

    def measure(self, q_true, w_true, bias_true, t):
        gyro = w_true + bias_true + self.gyro_sigma * self.rng.standard_normal(3)

        A = A_of(q_true)
        vectors = []
        if not self._in_eclipse(t):
            b = A @ SUN_INERTIAL + self.sun_sigma * self.rng.standard_normal(3)
            vectors.append((b / np.linalg.norm(b), SUN_INERTIAL, self.sun_sigma))
        bm = A @ MAG_INERTIAL + self.mag_sigma * self.rng.standard_normal(3)
        vectors.append((bm / np.linalg.norm(bm), MAG_INERTIAL, self.mag_sigma))

        return {"gyro": gyro, "vectors": vectors}
