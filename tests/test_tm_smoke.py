import pytest
import numpy as np
from coneflowsim.taylormaccoll import solve_cone, cone_field_tm
from coneflowsim import wedge_field


def test_solve_cone_runs():
    theta, F, G, M, p_over_p1 = solve_cone(M1=3.0, theta_deg=10.0)
    assert len(theta) > 20
    assert len(M) == len(theta)
    assert np.all(np.isfinite(M))
    assert np.all(np.isfinite(p_over_p1))
    assert M[-1] < M[0]
    assert theta[0] > theta[-1]


def test_cone_field_tm_shape_matches_wedge():
    M1 = 3.0
    theta_deg = 10.0

    Xw, Yw, Mw, Pw, *_ = wedge_field(M1, theta_deg, L=1.0, nx=50, ny=100)
    Xt, Yt, Mt, Pt = cone_field_tm(M1, theta_deg, L=1.0, nx=50, ny=100)

  
    assert Xt.shape == Xw.shape
    assert Yt.shape == Yw.shape
    assert Mt.shape == Mw.shape
    assert Pt.shape == Pw.shape


def test_invalid_mach_number_raises():
    with pytest.raises(ValueError, match="M1"):
        solve_cone(M1=0.8, theta_deg=10.0)
