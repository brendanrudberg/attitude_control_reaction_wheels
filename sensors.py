"""Sensor models: 3-axis gyro, sun sensor, magnetometer."""
import numpy as np
from config import SUN_NOISE
from math_functions import quat_to_dcm

# reference directions in the inertial frame, held fixed during a run
SUN_INERTIAL = np.array([1.0, 0.0, 0.0])
MAG_INERTIAL = np.array([0.0, 0.0, 1.0])


def measure_gyro(w_true, bias, p, rng):
    """Body rate plus bias and white noise [rad/s]."""
    sigma = p["gyro_arw"] / np.sqrt(p["dt"])
    return w_true + bias + sigma * rng.standard_normal(3)


def measure_direction(q_true, reference, sigma, rng):
    """Unit vector in the body frame with noise sigma [rad] on each axis."""
    b = quat_to_dcm(q_true).T @ reference + sigma * rng.standard_normal(3)
    return b / np.linalg.norm(b)


def measure_vectors(q_true, p, rng):
    """Return (measured body vector, inertial reference, noise) for each vector sensor."""
    sun = measure_direction(q_true, SUN_INERTIAL, SUN_NOISE, rng)
    mag = measure_direction(q_true, MAG_INERTIAL, p["mag_noise"], rng)
    return [(sun, SUN_INERTIAL, SUN_NOISE), (mag, MAG_INERTIAL, p["mag_noise"])]
