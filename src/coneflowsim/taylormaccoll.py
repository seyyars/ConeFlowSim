import math

import numpy as np
from scipy.integrate import solve_ivp

from .wedge import GAMMA_DEFAULT, oblique_shock


def taylor_maccoll_rhs(theta: float,
                       y: np.ndarray,
                       gamma: float = GAMMA_DEFAULT) -> np.ndarray:
    """First-order Taylor-Maccoll equations for conical velocity components."""
    Vr, Vtheta = y
    q2 = Vr * Vr + Vtheta * Vtheta
    N = 0.5 * (gamma - 1.0) * (1.0 - q2)
    cot_theta = math.cos(theta) / math.sin(theta)
    denominator = N - Vtheta * Vtheta
    if abs(denominator) < 1e-10:
        raise ValueError("Taylor-Maccoll integration reached a singular point.")

    dVr_dtheta = Vtheta
    dVtheta_dtheta = (
        Vtheta * Vr
        - N * (2.0 * Vr + Vtheta * cot_theta)
    ) / denominator
    return np.array([dVr_dtheta, dVtheta_dtheta])


def solve_cone(M1: float,
               theta_deg: float,
               gamma: float = GAMMA_DEFAULT,
               n_theta: int = 400):
    """
    Solve the Taylor-Maccoll velocity equations in the shock layer.

    The profile is returned from the conical shock angle down to the
    cone surface.  Velocity components are normalized by the upstream
    free-stream velocity.
    """
    if not math.isfinite(M1) or M1 <= 1.0:
        raise ValueError("M1 must be a finite Mach number greater than 1.")
    if not math.isfinite(gamma) or gamma <= 1.0:
        raise ValueError("gamma must be a finite value greater than 1.")
    if not math.isfinite(theta_deg) or theta_deg <= 0.0:
        raise ValueError("theta_deg must be finite and greater than 0.")
    if not isinstance(n_theta, int) or n_theta < 20:
        raise ValueError("n_theta must be an integer greater than or equal to 20.")

    theta_c = math.radians(theta_deg)
    beta, p2_p1, T2_T1, M2 = oblique_shock(M1, theta_c, gamma)
    theta = np.linspace(beta, theta_c, n_theta)

    V2_V1 = math.sqrt(T2_T1 * M2 * M2 / (M1 * M1))
    y0 = np.array([
        V2_V1 * math.cos(theta_c),
        -V2_V1 * math.sin(theta_c),
    ])

    solution = solve_ivp(
        fun=lambda angle, state: taylor_maccoll_rhs(angle, state, gamma),
        t_span=(beta, theta_c),
        y0=y0,
        t_eval=theta,
        method="RK45",
        rtol=1e-8,
        atol=1e-10,
        max_step=(beta - theta_c) / (n_theta - 1),
    )
    if not solution.success:
        raise RuntimeError(f"Taylor-Maccoll integration failed: {solution.message}")

    F_vals = solution.y[0]
    G_vals = solution.y[1]
    q2 = np.maximum(F_vals * F_vals + G_vals * G_vals, 0.0)
    T_over_Tinf = 1.0 + 0.5 * (gamma - 1.0) * M1 * M1 * (1.0 - q2)
    T_over_Tinf = np.maximum(T_over_Tinf, 1e-12)
    M_vals = M1 * np.sqrt(q2 / T_over_Tinf)
    p_over_p1 = T_over_Tinf ** (gamma / (gamma - 1.0))

    return theta, F_vals, G_vals, M_vals, p_over_p1


def taylor_maccoll_solution(M1: float,
                            theta_deg: float,
                            gamma: float = GAMMA_DEFAULT,
                            n_theta: int = 400):
    """Compatibility alias for solve_cone."""
    return solve_cone(
        M1=M1,
        theta_deg=theta_deg,
        gamma=gamma,
        n_theta=n_theta,
    )


def cone_field_tm(M1: float,
                  theta_deg: float,
                  L: float = 1.0,
                  nx: int = 200,
                  ny: int = 200,
                  gamma: float = GAMMA_DEFAULT):
    """Build a two-dimensional Mach and pressure field in the conical shock layer."""
    if not math.isfinite(L) or L <= 0.0:
        raise ValueError("L must be finite and greater than 0.")
    if not isinstance(nx, int) or nx < 2:
        raise ValueError("nx must be an integer greater than or equal to 2.")
    if not isinstance(ny, int) or ny < 2:
        raise ValueError("ny must be an integer greater than or equal to 2.")

    theta_c = math.radians(theta_deg)
    beta, *_ = oblique_shock(M1, theta_c, gamma)
    theta_1d, _, _, M_1d, p_over_p1_1d = solve_cone(
        M1=M1,
        theta_deg=theta_deg,
        gamma=gamma,
        n_theta=600,
    )

    x = np.linspace(0.0, L, nx)
    r = np.linspace(0.0, L * math.tan(beta), ny)
    X, R = np.meshgrid(x, r)
    X_safe = np.where(X > 1e-8, X, 1e-8)
    TH = np.arctan2(R, X_safe)

    Mach = np.full_like(X, np.nan, dtype=float)
    P = np.full_like(X, np.nan, dtype=float)
    inside = (TH >= theta_c - 1e-8) & (TH <= beta + 1e-8)

    theta_min = theta_c
    theta_max = beta
    t_norm = (theta_max - TH[inside]) / (theta_max - theta_min)
    t_norm = np.clip(t_norm, 0.0, 1.0)

    idx_f = t_norm * (len(theta_1d) - 1)
    i0 = np.floor(idx_f).astype(int)
    i1 = np.clip(i0 + 1, 0, len(theta_1d) - 1)
    w1 = idx_f - i0
    w0 = 1.0 - w1

    Mach[inside] = w0 * M_1d[i0] + w1 * M_1d[i1]
    P[inside] = w0 * p_over_p1_1d[i0] + w1 * p_over_p1_1d[i1]
    return X, R, Mach, P
