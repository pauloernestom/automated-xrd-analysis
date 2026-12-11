import numpy as np
import pytest
from xrd_analysis import analyze, synthetic_pattern, pseudo_voigt, d_spacing, load_pattern


def test_recovery():
    x,y,truth = synthetic_pattern()
    rows = analyze(x,y)
    assert len(rows) == len(truth)
    for row,p in zip(rows,truth):
        assert abs(row['center']-p[0]) < .01
        assert abs(row['fwhm']-p[2]) < .02
        assert row['rmse'] < 4


def test_physics():
    assert d_spacing(60, 1.5) == pytest.approx(1.5)
    assert pseudo_voigt(np.array([-.1, .1]),0,10,.2,.4) == pytest.approx([5,5])
    with pytest.raises(ValueError):
        d_spacing(0)


def test_io(tmp_path):
    x,y,_ = synthetic_pattern()
    p = tmp_path/'data.csv'
    np.savetxt(p,np.c_[x,y],delimiter=',')
    a,b = load_pattern(p,delimiter=',')
    np.testing.assert_allclose(a,x)
    np.testing.assert_allclose(b,y)
    with pytest.raises(ValueError):
        analyze(x[::-1],y)
