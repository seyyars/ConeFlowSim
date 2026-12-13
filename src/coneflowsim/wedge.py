import math
from typing import Tuple

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq

GAMMA_DEFAULT: float = 1.4


def _validate_supersonic_inputs(M1: float, theta: float, gamma: float) -> None:
    if not math.isfinite(M1) or M1 <= 1.0:
        raise ValueError("M1 must be a finite Mach number greater than 1.")
    if not math.isfinite(gamma) or gamma <= 1.0:
        raise ValueError("gamma must be a finite value greater than 1.")
    if not math.isfinite(theta) or theta < 0.0:
        raise ValueError("theta must be a finite, non-negative angle in radians.")


def oblique_shock(
    M1: float,
    theta: float,
    gamma: float = GAMMA_DEFAULT,
) -> Tuple[float, float, float, float]:
    """
    Weak oblique shock for given upstream Mach M1 and deflection angle theta (rad).

    Parameters
    ----------
    M1 : float
        Upstream Mach number.
    theta : float
        Flow deflection angle (radians).
    gamma : float
        Heat-capacity ratio.

    Returns
    -------
    beta : float
        Shock angle (radians).
    p2_p1 : float
        Static pressure ratio across the shock.
    T2_T1 : float
        Static temperature ratio across the shock.
    M2 : float
        Downstream Mach number immediately behind the shock.
    """

    _validate_supersonic_inputs(M1, theta, gamma)

    if theta == 0.0:
        return math.asin(1.0 / M1), 1.0, 1.0, M1

    def f(beta: float) -> float:
        """Theta–beta–Mach relation: f(beta) = tan(theta) − RHS(beta)."""
        Mn1_sq = (M1 * math.sin(beta)) ** 2
        num = 2.0 * (Mn1_sq - 1.0)
        den = M1**2 * (gamma + math.cos(2.0 * beta)) + 2.0
        rhs = num / (den * math.tan(beta))
        return math.tan(theta) - rhs

    beta_min = theta + math.radians(0.05)
    beta_max = math.pi / 2.0 - math.radians(0.05)

    betas = np.linspace(beta_min, beta_max, 2000)
    bracket = None
    previous_beta = betas[0]
    previous_value = f(previous_beta)
    for beta_candidate in betas[1:]:
        candidate_value = f(beta_candidate)
        if previous_value == 0.0:
            bracket = (previous_beta, beta_candidate)
            break
        if previous_value * candidate_value < 0.0:
            bracket = (previous_beta, beta_candidate)
            break
        previous_beta = beta_candidate
        previous_value = candidate_value

    if bracket is None:
        raise ValueError(
            f"Could not bracket oblique-shock angle for "
            f"M1={M1}, theta={theta:.4f} rad, gamma={gamma}."
        )
    beta = brentq(f, bracket[0], bracket[1], xtol=1e-12, rtol=1e-12)

    # --- Normal-shock relations ---------------------------------------------
    Mn1 = M1 * math.sin(beta)
    Mn1_sq = Mn1**2

    p2_p1 = 1.0 + 2.0 * gamma / (gamma + 1.0) * (Mn1_sq - 1.0)
    rho2_rho1 = (gamma + 1.0) * Mn1_sq / ((gamma - 1.0) * Mn1_sq + 2.0)
    T2_T1 = p2_p1 / rho2_rho1

    Mn2_sq = (1.0 + 0.5 * (gamma - 1.0) * Mn1_sq) / (
        gamma * Mn1_sq - 0.5 * (gamma - 1.0)
    )
    Mn2 = math.sqrt(Mn2_sq)
    M2 = Mn2 / math.sin(beta - theta)

    return beta, p2_p1, T2_T1, M2


def wedge_field(
    M1: float,
    theta_deg: float,
    L: float = 1.0,
    nx: int = 200,
    ny: int = 200,
    gamma: float = GAMMA_DEFAULT,
):
    """
    Build a simple Mach/pressure field between cone surface and shock
    using oblique-shock (wedge) approximation.

    Returns
    -------
    X, Y : 2D ndarray
        Mesh in (x, r) coordinates (normalized).
    M, P : 2D ndarray
        Mach and p/p1 fields. Points outside the cone–shock region are NaN.
    beta : float
        Shock angle (rad).
    p2_p1 : float
        Pressure ratio across the shock.
    T2_T1 : float
        Temperature ratio across the shock.
    M2 : float
        Downstream Mach number immediately behind the shock.
    """
    if not math.isfinite(theta_deg):
        raise ValueError("theta_deg must be finite.")
    if not math.isfinite(L) or L <= 0.0:
        raise ValueError("L must be finite and greater than 0.")
    if not isinstance(nx, int) or nx < 2:
        raise ValueError("nx must be an integer greater than or equal to 2.")
    if not isinstance(ny, int) or ny < 2:
        raise ValueError("ny must be an integer greater than or equal to 2.")
    theta = math.radians(theta_deg)

    # Solve oblique shock (weak solution)
    beta, p2_p1, T2_T1, M2 = oblique_shock(M1, theta, gamma=gamma)

    # Grid in (x, r)
    x = np.linspace(0.0, L, nx)
    r_max = math.tan(beta) * L
    r = np.linspace(0.0, r_max, ny)
    X, Y = np.meshgrid(x, r, indexing="xy")  # (ny, nx)

    # Polar angle for each point
    with np.errstate(divide="ignore", invalid="ignore"):
        phi = np.arctan2(Y, X)

    # Initialize fields
    M = np.full_like(X, np.nan, dtype=float)
    P = np.full_like(X, np.nan, dtype=float)

    # Region between cone and shock
    inside = (X > 0.0) & (phi >= theta) & (phi <= beta)

    # Simple wedge model: uniform post-shock state between cone and shock
    M[inside] = M2
    P[inside] = p2_p1

    return X, Y, M, P, beta, p2_p1, T2_T1, M2


def wedge_plot(M1: float = 3.0, theta_deg: float = 10.0, L: float = 1.0):
    """
    Plot Mach and p/p1 fields for the wedge model.
    """
    X, Y, Mach, P, beta, p2_p1, T2_T1, M2 = wedge_field(M1, theta_deg, L=L)
    theta = math.radians(theta_deg)

    fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True)

    # Mach field
    im0 = axs[0].pcolormesh(X, Y, Mach, shading="nearest")
    axs[0].plot([0, L], [0, math.tan(theta) * L], "k-", label="cone")
    axs[0].plot([0, L], [0, math.tan(beta) * L], "r--", label="shock")
    axs[0].set_title("Mach (wedge model)")
    axs[0].set_xlabel("x (normalized)")
    axs[0].set_ylabel("r (normalized)")
    fig.colorbar(im0, ax=axs[0], label="Mach")
    axs[0].legend(loc="upper left")

    # Pressure field
    im1 = axs[1].pcolormesh(X, Y, P, shading="nearest")
    axs[1].plot([0, L], [0, math.tan(theta) * L], "k-", label="cone")
    axs[1].plot([0, L], [0, math.tan(beta) * L], "r--", label="shock")
    axs[1].set_title("p/p1 (wedge model)")
    axs[1].set_xlabel("x (normalized)")
    fig.colorbar(im1, ax=axs[1], label="p/p1")

    fig.suptitle(
        f"Supersonic flow over cone (wedge approximation)\n"
        f"M1 = {M1:.2f}, theta = {theta_deg:.1f}°"
    )
    fig.tight_layout(rect=[0, 0, 1, 0.90])

    return fig, axs

