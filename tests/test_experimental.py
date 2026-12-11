import numpy as np
import pytest
from xrd_analysis.experimental import read_pattern, read_area_ascii
from xrd_analysis.wh import williamson_hall
from xrd_analysis.lattice import cif_number

def test_wh():
    c=np.array([14,20,28,40,50])
    t=np.deg2rad(c/2)
    b=np.rad2deg((.94*1.5406/500+4*.001*np.sin(t))/np.cos(t))
    r=williamson_hall(c,b)
    assert r['size_nm']==pytest.approx(50)
    assert r['strain']==pytest.approx(.001)

def test_csv(tmp_path):
    p=tmp_path/'a.csv'
    p.write_text('[Measurement conditions]\n[Scan points]\nAngle, TimePerStep, Intensity, ESD\n'+'\n'.join(f'{i},97,{i*2},1' for i in range(5,10)))
    x,y=read_pattern(p)
    np.testing.assert_array_equal(y,2*x)

def test_cif():
    assert cif_number('6.1200(12)')==pytest.approx((6.12,.0012))
