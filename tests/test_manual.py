# -*- coding: utf-8 -*-
"""Manual tests for the routines the C-parser could not auto-generate.
All are tested WITHOUT modifying PyMsOfa 2.x."""
import numpy as np
import pytest
import PyMsOfa as sf


# ---- reset-type routines (v2: 0-arg constants) ----
def test_pymZp():
    assert np.allclose(sf.pymZp(), [0.0, 0.0, 0.0])

def test_pymZr():
    assert np.allclose(sf.pymZr(), np.zeros((3, 3)))

def test_pymIr():
    assert np.allclose(sf.pymIr(), np.eye(3))

def test_pymZpv():
    assert np.allclose(sf.pymZpv(), np.zeros((2, 3)))


# ---- error-path: invalid ellipsoid n=0 -> v2 raises ValueError ----
def test_pymEform_invalid():
    with pytest.raises(ValueError):
        sf.pymEform(0)

def test_pymGc2gd_invalid():
    with pytest.raises(ValueError):
        sf.pymGc2gd(0, [2e6, 3e6, 4e6])

def test_pymGd2gc_invalid():
    with pytest.raises(ValueError):
        sf.pymGd2gc(0, 2.0, 3.0, 4.0)


# ---- single-call routines the parser mis-handled ----
def test_pymS2c():
    c = sf.pymS2c(3.0123, -0.999)
    assert np.allclose(c, [-0.5366267667260523906, 0.0697711109765145365,
                           -0.8409302618566214041], atol=1e-12)

def test_pymP2pv():
    pv = sf.pymP2pv([0.25, 1.2, 3.0])
    assert np.allclose(pv[0], [0.25, 1.2, 3.0])
    assert np.allclose(pv[1], [0.0, 0.0, 0.0])

def test_pymJdcalf():
    assert list(sf.pymJdcalf(4, 2400000.5, 50123.9999)) == [1996, 2, 10, 9999]

def test_pymDat():
    assert np.allclose(sf.pymDat(2003, 6, 1, 0.0), 32.0)
    assert np.allclose(sf.pymDat(2008, 1, 17, 0.0), 33.0)

def test_pymEpb2jd():
    djm0, djm = sf.pymEpb2jd(1957.3)
    assert abs(djm0 - 2400000.5) <= 1e-9
    assert abs(djm - 35948.1915101513) <= 1e-9

def test_pymEpj2jd():
    djm0, djm = sf.pymEpj2jd(1996.8)
    assert abs(djm0 - 2400000.5) <= 1e-9
    assert abs(djm - 50375.7) <= 1e-9

def test_pymPvtob():
    pv = sf.pymPvtob(2.0, 0.5, 3000.0, 1e-6, -0.5e-6, 1e-8, 5.0)
    assert np.allclose(pv[0], [4225081.367071159207, 3681943.215856198144,
                               3041149.399241260785], atol=1e-5)
    assert np.allclose(pv[1], [-268.4915389365998787, 308.0977983288903123, 0.0], atol=1e-9)

def test_pymStarpv():
    pv = sf.pymStarpv(0.01686756, -1.093989828, -1.78323516e-5,
                      2.336024047e-6, 0.74723, -21.6)
    assert np.allclose(pv[0], [126668.5912743160601, 2136.792716839935195,
                               -245251.2339876830091], atol=1e-10)
    assert np.allclose(pv[1], [-0.4051854008955659551e-2, -0.6253919754414777970e-2,
                               0.1189353714588109341e-1], atol=1e-13)

def test_pymRxpv():
    r = [[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]]
    pv = [[0.2, 1.5, 0.1], [1.5, 0.2, 0.1]]
    rpv = sf.pymRxpv(r, pv)
    assert np.allclose(rpv[0], [5.1, 3.9, 7.1], atol=1e-12)
    assert np.allclose(rpv[1], [3.8, 5.2, 5.8], atol=1e-12)

def test_pymLd():
    bm = 0.00028574
    p = [-0.763276255, -0.608633767, -0.216735543]
    q = [-0.763276255, -0.608633767, -0.216735543]
    e = [0.76700421, 0.605629598, 0.211937094]
    p1 = sf.pymLd(bm, p, q, e, 8.91276983, 3e-10)
    assert np.allclose(p1, [-0.7632762548968159627, -0.6086337670823762701,
                            -0.2167355431320546947], atol=1e-12)

def test_pymGc2gde():
    e, p, h = sf.pymGc2gde(6378136.0, 0.0033528, [2e6, 3e6, 5.244e6])
    assert abs(e - 0.9827937232473290680) <= 1e-14
    assert abs(p - 0.9716018377570411532) <= 1e-14
    assert abs(h - 332.36862495764397) <= 1e-8

def test_pymGd2gce():
    xyz = sf.pymGd2gce(6378136.0, 0.0033528, 3.1, -0.5, 2500.0)
    assert np.allclose(xyz, [-5598999.6665116328, 233011.6351463057189,
                             -3040909.0517314132], atol=1e-7)


# =====================================================================
# ASTROM "q"/"z" targets (constructor + target) and remaining routines
# =====================================================================
def _bodies():
    b0 = sf.pymLDBODY(0.00028574, 3e-10,
                      [[-7.81014427, -5.60956681, -1.98079819],
                       [0.0030723249, -0.00406995477, -0.00181335842]])
    b1 = sf.pymLDBODY(0.00095435, 3e-9,
                      [[0.738098796, 4.63658692, 1.9693136],
                       [-0.00755816922, 0.00126913722, 0.000727999001]])
    b2 = sf.pymLDBODY(1.0, 6e-6,
                      [[-0.000712174377, -0.00230478303, -0.00105865966],
                       [6.29235213e-6, -3.30888387e-7, -2.96486623e-7]])
    return [b0, b1, b2]


def test_pymAtccq():
    a, _ = sf.pymApci13(2456165.5, 0.401182685)
    ra, da = sf.pymAtccq(2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0, a)
    assert abs(ra - 2.710126504531372384) <= 1e-12
    assert abs(da - 0.1740632537628350152) <= 1e-12

def test_pymAtciq():
    a, _ = sf.pymApci13(2456165.5, 0.401182685)
    ri, di = sf.pymAtciq(2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0, a)
    assert abs(ri - 2.710121572968696744) <= 1e-12
    assert abs(di - 0.1729371367219539137) <= 1e-12

def test_pymAticq():
    a, _ = sf.pymApci13(2456165.5, 0.401182685)
    rc, dc = sf.pymAticq(2.710121572969038991, 0.1729371367218230438, a)
    assert abs(rc - 2.710126504531716819) <= 1e-12
    assert abs(dc - 0.1740632537627034482) <= 1e-12

def test_pymAtciqz():
    a, _ = sf.pymApci13(2456165.5, 0.401182685)
    ri, di = sf.pymAtciqz(2.71, 0.174, a)
    assert abs(ri - 2.709994899247256984) <= 1e-12
    assert abs(di - 0.1728740720984931891) <= 1e-12

def test_pymAtciqn():
    a, _ = sf.pymApci13(2456165.5, 0.401182685)
    ri, di = sf.pymAtciqn(2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0, a, 3, _bodies())
    assert abs(ri - 2.710122008104983335) <= 1e-12
    assert abs(di - 0.1729371916492767821) <= 1e-12

def test_pymAticqn():
    a, _ = sf.pymApci13(2456165.5, 0.401182685)
    rc, dc = sf.pymAticqn(2.709994899247599271, 0.1728740720983623469, a, 3, _bodies())
    assert abs(rc - 2.709999575033027333) <= 1e-12
    assert abs(dc - 0.1739999656316469990) <= 1e-12

def test_pymAtioq():
    a = sf.pymApio13(2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856,
                     2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    r = sf.pymAtioq(2.710121572969038991, 0.1729371367218230438, a)
    assert np.allclose(r, [0.09233952224895122499, 1.407758704513549991,
                           -0.09247619879881698140, 0.1717653435756234676,
                           2.710085107988480746], atol=1e-12)

def test_pymAtoiq():
    a = sf.pymApio13(2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856,
                     2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    ri, di = sf.pymAtoiq("R", 2.710085107986886201, 0.1717653435758265198, a)
    assert abs(ri - 2.710121574447540810) <= 1e-12
    assert abs(di - 0.17293718391166087785) <= 1e-12

def test_pymAtoc13():
    rc, dc = sf.pymAtoc13("R", 2.710085107986886201, 0.1717653435758265198,
                          2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856,
                          2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    assert abs(rc - 2.709956744659136129) <= 1e-12
    assert abs(dc - 0.1741696500898471362) <= 1e-12

def test_pymAtoi13():
    ri, di = sf.pymAtoi13("R", 2.710085107986886201, 0.1717653435758265198,
                          2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856,
                          2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    assert abs(ri - 2.710121574447540810) <= 1e-12
    assert abs(di - 0.17293718391166087785) <= 1e-12

def test_pymBi00():
    dpsibi, depsbi, dra = sf.pymBi00()
    assert abs(dpsibi - (-0.2025309152835086613e-6)) <= 1e-12
    assert abs(depsbi - (-0.3306041454222147847e-7)) <= 1e-12
    assert abs(dra - (-0.7078279744199225506e-7)) <= 1e-12

def test_pymD2dtf():
    iy, im, id_, ihmsf = sf.pymD2dtf("UTC", 5, 2400000.5, 49533.99999)
    assert (iy, im, id_) == (1994, 6, 30)
    assert list(ihmsf) == [23, 59, 60, 13599]

def test_pymDtf2d():
    u1, u2 = sf.pymDtf2d("UTC", 1994, 6, 30, 23, 59, 60.13599)
    assert abs((u1 + u2) - 2449534.49999) <= 1e-6

def test_pymFk5hip():
    r5h, s5h = sf.pymFk5hip()
    assert abs(r5h[0][0] - 0.9999999999999928638) <= 1e-14
    assert abs(r5h[0][1] - 0.1110223351022919694e-6) <= 1e-17
    assert abs(r5h[0][2] - 0.4411803962536558154e-7) <= 1e-17
    assert len(s5h) == 3

def test_pymG2icrs():
    dr, dd = sf.pymG2icrs(5.5850536063818546461558105, -0.7853981633974483096156608)
    assert abs(dr - 5.9338074302227188048671) <= 1e-14
    assert abs(dd - (-1.1784870613579944551541)) <= 1e-14

def test_pymIcrs2g():
    dl, db = sf.pymIcrs2g(5.9338074302227188048671087, -1.1784870613579944551540570)
    assert abs(dl - 5.5850536063818546461558) <= 1e-14
    assert abs(db - (-0.7853981633974483096157)) <= 1e-14

def test_pymTporv():
    v = sf.pymS2c(1.3, 1.5)
    vz1, vz2 = sf.pymTporv(-0.03, 0.07, v)
    assert abs(vz1[0] - (-0.02206252822366888610)) <= 1e-15

def test_pymTpstv():
    vz = sf.pymS2c(2.3, 1.5)
    v = sf.pymTpstv(-0.03, 0.07, vz)
    assert abs(v[0] - 0.02170030454907376677) <= 1e-15

def test_pymTpxev():
    v = sf.pymS2c(1.3, 1.55)
    vz = sf.pymS2c(2.3, 1.5)
    xi, eta = sf.pymTpxev(v, vz)
    assert abs(xi - (-0.01753200983236980595)) <= 1e-15
    assert abs(eta - 0.05962940005778712891) <= 1e-15


# ---- planet94: invalid planet number -> ValueError; valid case -> pv ----
def test_pymPlan94_invalid():
    with pytest.raises(ValueError):
        sf.pymPlan94(2400000.5, 1e6, 0)
    with pytest.raises(ValueError):
        sf.pymPlan94(2400000.5, 1e6, 10)

def test_pymPlan94_valid():
    pv = sf.pymPlan94(2400000.5, -320000, 3)
    assert np.allclose(pv[0], [0.9308038666832975759, 0.3258319040261346000,
                               0.1422794544481140560], atol=1e-11)
    assert np.allclose(pv[1], [-0.6429458958255170006e-2, 0.1468570657704237764e-1,
                               0.6406996426270981189e-2], atol=1e-11)


# ---- light deflection: Sun ----
def test_pymLdsun():
    p = [-0.763276255, -0.608633767, -0.216735543]
    e = [-0.973644023, -0.20925523, -0.0907169552]
    p1 = sf.pymLdsun(p, e, 0.999809214)
    assert np.allclose(p1, [-0.7632762579693333866, -0.6086337636093002660,
                            -0.2167355420646328159], atol=1e-12)


# ---- light deflection: multiple bodies (LDBODY) ----
def test_pymLdn():
    b0 = sf.pymLDBODY(0.00028574, 3e-10,
                      [[-7.81014427, -5.60956681, -1.98079819],
                       [0.0030723249, -0.00406995477, -0.00181335842]])
    b1 = sf.pymLDBODY(0.00095435, 3e-9,
                      [[0.738098796, 4.63658692, 1.9693136],
                       [-0.00755816922, 0.00126913722, 0.000727999001]])
    b2 = sf.pymLDBODY(1.0, 6e-6,
                      [[-0.000712174377, -0.00230478303, -0.00105865966],
                       [6.29235213e-6, -3.30888387e-7, -2.96486623e-7]])
    ob = [-0.974170437, -0.2115201, -0.0917583114]
    sc = [-0.763276255, -0.608633767, -0.216735543]
    sn = sf.pymLdn(3, [b0, b1, b2], ob, sc)
    assert np.allclose(sn, [-0.7632762579693333866, -0.6086337636093002660,
                            -0.2167355420646328159], atol=1e-12)


# ---- ASTROM in-place modification (v2 mutates the pymASTROM object) ----
def test_pymAper():
    a = sf.pymASTROM()
    a.along = 1.234
    sf.pymAper(5.678, a)
    assert abs(a.eral - 6.912) <= 1e-12

def test_pymAper13():
    a = sf.pymASTROM()
    a.along = 1.234
    sf.pymAper13(2456165.5, 0.401182685, a)
    assert abs(a.eral - 3.316236661789694933) <= 1e-12

def test_pymApci13():
    astrom, eo = sf.pymApci13(2456165.5, 0.401182685)
    assert isinstance(astrom, sf.pymASTROM)
    assert abs(astrom.pmt - 12.65133794027378508) <= 1e-11
    assert np.isfinite(eo)

def test_pymApio13():
    a = sf.pymApio13(2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856,
                     2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    assert isinstance(a, sf.pymASTROM)
    assert abs(a.along + 0.5278008060295996) <= 1e-12

