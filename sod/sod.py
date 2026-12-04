"""Exact ideal-gas solution for the standard Sod shock tube."""

from math import isfinite, sqrt


def sod_solution(gamma: float, time: float, x: float) -> tuple[float, float, float]:
    """Return density, pressure, and total energy per unit volume at x.

    The diaphragm starts at x = 0.5. The gas is initially at rest, with
    (density, pressure) = (1, 1) to the left and (0.125, 0.1) to the
    right. The solution assumes an unbounded tube.
    """
    if not isfinite(gamma) or gamma <= 1.0:
        raise ValueError("gamma must be finite and greater than 1")
    if not isfinite(time) or time < 0.0:
        raise ValueError("time must be finite and nonnegative")
    if not isfinite(x):
        raise ValueError("x must be finite")

    rho_left, p_left = 1.0, 1.0
    rho_right, p_right = 0.125, 0.1
    diaphragm = 0.5

    if time == 0.0:
        rho, pressure = (rho_left, p_left) if x <= diaphragm else (rho_right, p_right)
        return rho, pressure, pressure / (gamma - 1.0)

    a_left = sqrt(gamma * p_left / rho_left)
    a_right = sqrt(gamma * p_right / rho_right)
    exponent = (gamma - 1.0) / (2.0 * gamma)
    shock_ratio = (gamma - 1.0) / (gamma + 1.0)
    shock_a = 2.0 / ((gamma + 1.0) * rho_right)
    shock_b = shock_ratio * p_right

    # Match the velocity across the contact. The left rarefaction yields
    # a decreasing velocity in pressure and the right shock an increasing one.
    low, high = p_right, p_left
    for _ in range(60):
        pressure = 0.5 * (low + high)
        a_ratio = (pressure / p_left) ** exponent
        u_left_star = a_left * (1.0 - a_ratio) / (gamma * exponent)
        u_right_star = (pressure - p_right) * sqrt(shock_a / (pressure + shock_b))
        if u_left_star > u_right_star:
            low = pressure
        else:
            high = pressure

    p_star = 0.5 * (low + high)
    u_star = (p_star - p_right) * sqrt(shock_a / (p_star + shock_b))
    a_left_star = a_left * (p_star / p_left) ** exponent
    pressure_ratio = p_star / p_right
    shock_speed = a_right * sqrt(
        ((gamma + 1.0) * pressure_ratio + gamma - 1.0) / (2.0 * gamma)
    )
    similarity = (x - diaphragm) / time

    if similarity <= -a_left:
        rho, pressure, velocity = rho_left, p_left, 0.0
    elif similarity < u_star - a_left_star:
        velocity = 2.0 * (a_left + similarity) / (gamma + 1.0)
        a_ratio = 1.0 - (gamma - 1.0) * velocity / (2.0 * a_left)
        rho = rho_left * a_ratio ** (2.0 / (gamma - 1.0))
        pressure = p_left * a_ratio ** (1.0 / exponent)
    elif similarity <= u_star:
        rho = rho_left * (p_star / p_left) ** (1.0 / gamma)
        pressure, velocity = p_star, u_star
    elif similarity <= shock_speed:
        rho = rho_right * (pressure_ratio + shock_ratio) / (1.0 + shock_ratio * pressure_ratio)
        pressure, velocity = p_star, u_star
    else:
        rho, pressure, velocity = rho_right, p_right, 0.0

    energy = pressure / (gamma - 1.0) + 0.5 * rho * velocity**2
    return rho, pressure, energy
