# -*- coding: utf-8 -*-
"""Full regression: PyMsOfa 2.x vs the SOFA C reference (t_sofa_c.c)."""
import numpy as np
import pytest
import PyMsOfa as sf


def _flat(x):
    if isinstance(x, str):
        return [ord(x)]
    if isinstance(x, np.ndarray):
        x = x.tolist()
    if isinstance(x, (tuple, list)):
        out = []
        for e in x:
            out += _flat(e)
        return out
    try:
        return [float(x)]
    except (TypeError, ValueError):
        return []


def _astrom_fields(a):
    return (_flat(a.pmt) + _flat(a.eb) + _flat(a.eh) + _flat(a.em) +
            _flat(a.v) + _flat(a.bm1) + _flat(np.asarray(a.bpn).T) +
            _flat(a.along) + _flat(a.xpl) + _flat(a.ypl) + _flat(a.sphi) +
            _flat(a.cphi) + _flat(a.diurab) + _flat(a.eral) +
            _flat(a.refa) + _flat(a.refb))


def test_pymA2af():
    _r = sf.pymA2af(4, 2.345)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [43, 134, 21, 30, 9706]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymA2tf():
    _r = sf.pymA2tf(4, -3.01234)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [45, 11, 30, 22, 6484]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymAb():
    _r = sf.pymAb([-0.76321968546737951, -0.60869453983060384, -0.21676408580639883], [2.1044018893653786e-5, -8.9108923304429319e-5, -3.8633714797716569e-5], 0.99980921395708788, 0.99999999506209258)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.7631631094219556, -0.6087553082505591, -0.21679262693684712]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymAe2hd():
    _r = sf.pymAe2hd(5.5, 1.1, 0.7)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.593329111550731, 0.9613934761647818]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymAf2a():
    _r = sf.pymAf2a('-', 45, 13, 27.2)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.7893115794313644]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymApcg():
    _r = sf.pymApcg(2456165.5, 0.401182685, [[0.901310875, -0.417402664, -0.180982288], [0.00742727954, 0.0140507459, 0.00609045792]], [0.903358544, -0.415395237, -0.180084014])
    _a = _r[0] if isinstance(_r, tuple) else _r
    _v = _flat(_a.pmt) + _flat(_a.eb[0]) + _flat(_a.eb[1]) + _flat(_a.eb[2]) + _flat(_a.eh[0]) + _flat(_a.eh[1]) + _flat(_a.eh[2]) + _flat(_a.em) + _flat(_a.v[0]) + _flat(_a.v[1]) + _flat(_a.v[2]) + _flat(_a.bm1) + _flat(_a.bpn[0][0]) + _flat(_a.bpn[1][0]) + _flat(_a.bpn[2][0]) + _flat(_a.bpn[0][1]) + _flat(_a.bpn[1][1]) + _flat(_a.bpn[2][1]) + _flat(_a.bpn[0][2]) + _flat(_a.bpn[1][2]) + _flat(_a.bpn[2][2])
    _exp = [12.651337940273786, 0.901310875, -0.417402664, -0.180982288, 0.8940025429324143, -0.41109302686798177, -0.17821890048728703, 1.0104652958110132, 4.289638913597694e-05, 8.11503405158132e-05, 3.517555136380563e-05, 0.9999999951686013, 1, 0, 0, 0, 1, 0, 0, 0, 1]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a_, _b in zip(_v, _exp):
        assert abs(float(_a_) - float(_b)) <= 1e-11, (_a_, _b)


def test_pymApcg13():
    _r = sf.pymApcg13(2456165.5, 0.401182685)
    _a = _r[0] if isinstance(_r, tuple) else _r
    _v = _flat(_a.pmt) + _flat(_a.eb[0]) + _flat(_a.eb[1]) + _flat(_a.eb[2]) + _flat(_a.eh[0]) + _flat(_a.eh[1]) + _flat(_a.eh[2]) + _flat(_a.em) + _flat(_a.v[0]) + _flat(_a.v[1]) + _flat(_a.v[2]) + _flat(_a.bm1) + _flat(_a.bpn[0][0]) + _flat(_a.bpn[1][0]) + _flat(_a.bpn[2][0]) + _flat(_a.bpn[0][1]) + _flat(_a.bpn[1][1]) + _flat(_a.bpn[2][1]) + _flat(_a.bpn[0][2]) + _flat(_a.bpn[1][2]) + _flat(_a.bpn[2][2])
    _exp = [12.651337940273786, 0.9013108747340645, -0.417402664040612, -0.18098228778678177, 0.8940025429255499, -0.41109302683318966, -0.17821890060197498, 1.0104652959646643, 4.289638912941341e-05, 8.115034032405042e-05, 3.5175551355364706e-05, 0.9999999951686013, 1, 0, 0, 0, 1, 0, 0, 0, 1]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a_, _b in zip(_v, _exp):
        assert abs(float(_a_) - float(_b)) <= 1e-11, (_a_, _b)


def test_pymApci():
    _r = sf.pymApci(2456165.5, 0.401182685, [[0.901310875, -0.417402664, -0.180982288], [0.00742727954, 0.0140507459, 0.00609045792]], [0.903358544, -0.415395237, -0.180084014], 0.0013122272, -2.92808623e-5, 3.05749468e-8)
    _a = _r[0] if isinstance(_r, tuple) else _r
    _v = _flat(_a.pmt) + _flat(_a.eb[0]) + _flat(_a.eb[1]) + _flat(_a.eb[2]) + _flat(_a.eh[0]) + _flat(_a.eh[1]) + _flat(_a.eh[2]) + _flat(_a.em) + _flat(_a.v[0]) + _flat(_a.v[1]) + _flat(_a.v[2]) + _flat(_a.bm1) + _flat(_a.bpn[0][0]) + _flat(_a.bpn[1][0]) + _flat(_a.bpn[2][0]) + _flat(_a.bpn[0][1]) + _flat(_a.bpn[1][1]) + _flat(_a.bpn[2][1]) + _flat(_a.bpn[0][2]) + _flat(_a.bpn[1][2]) + _flat(_a.bpn[2][2])
    _exp = [12.651337940273786, 0.901310875, -0.417402664, -0.180982288, 0.8940025429324143, -0.41109302686798177, -0.17821890048728703, 1.0104652958110132, 4.289638913597694e-05, 8.11503405158132e-05, 3.517555136380563e-05, 0.9999999951686013, 0.9999991390295159, 4.978650072505017e-08, 0.0013122272, -1.1363366537716096e-08, 0.9999999995713155, -2.92808623e-05, -0.0013122272008952603, 2.928082217872316e-05, 0.9999991386008323]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a_, _b in zip(_v, _exp):
        assert abs(float(_a_) - float(_b)) <= 1e-11, (_a_, _b)


def test_pymApco():
    _r = sf.pymApco(2456384.5, 0.970031644, [[-0.974170438, -0.211520082, -0.0917583024], [0.00364365824, -0.0154287319, -0.00668922024]], [-0.973458265, -0.209215307, -0.0906996477], 0.0013122272, -2.92808623e-5, 3.05749468e-8, 3.14540971, -0.527800806, -1.2345856, 2738.0, 2.47230737e-7, 1.82640464e-6, -3.01974337e-11, 0.000201418779, -2.36140831e-7)
    _a = _r[0] if isinstance(_r, tuple) else _r
    _v = _flat(_a.pmt) + _flat(_a.eb[0]) + _flat(_a.eb[1]) + _flat(_a.eb[2]) + _flat(_a.eh[0]) + _flat(_a.eh[1]) + _flat(_a.eh[2]) + _flat(_a.em) + _flat(_a.v[0]) + _flat(_a.v[1]) + _flat(_a.v[2]) + _flat(_a.bm1) + _flat(_a.bpn[0][0]) + _flat(_a.bpn[1][0]) + _flat(_a.bpn[2][0]) + _flat(_a.bpn[0][1]) + _flat(_a.bpn[1][1]) + _flat(_a.bpn[2][1]) + _flat(_a.bpn[0][2]) + _flat(_a.bpn[1][2]) + _flat(_a.bpn[2][2]) + _flat(_a.along) + _flat(_a.xpl) + _flat(_a.ypl) + _flat(_a.sphi) + _flat(_a.cphi) + _flat(_a.diurab) + _flat(_a.eral) + _flat(_a.refa) + _flat(_a.refb)
    _exp = [13.252484686225873, -0.9741827110630322, -0.21151301901353448, -0.09179840186949532, -0.9736425571689739, -0.2092452125849331, -0.09075578152243273, 0.9998233241709957, 2.0787049929167286e-05, -8.955360107151952e-05, -3.863338994288951e-05, 0.9999999950277562, 0.9999991390295159, 4.978650072505017e-08, 0.0013122272, -1.1363366537716096e-08, 0.9999999995713155, -2.92808623e-05, -0.0013122272008952603, 2.928082217872316e-05, 0.9999991386008323, -0.5278008060295996, 1.133427418130753e-06, 1.4533475957806462e-06, -0.9440115679003211, 0.3299123514971475, 0, 2.6176089039704005, 0.000201418779, -2.36140831e-07]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a_, _b in zip(_v, _exp):
        assert abs(float(_a_) - float(_b)) <= 1e-11, (_a_, _b)


def test_pymApco13():
    _r = sf.pymApco13(2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856, 2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    _a = _r[0] if isinstance(_r, tuple) else _r
    _v = _flat(_a.pmt) + _flat(_a.eb[0]) + _flat(_a.eb[1]) + _flat(_a.eb[2]) + _flat(_a.eh[0]) + _flat(_a.eh[1]) + _flat(_a.eh[2]) + _flat(_a.em) + _flat(_a.v[0]) + _flat(_a.v[1]) + _flat(_a.v[2]) + _flat(_a.bm1) + _flat(_a.bpn[0][0]) + _flat(_a.bpn[1][0]) + _flat(_a.bpn[2][0]) + _flat(_a.bpn[0][1]) + _flat(_a.bpn[1][1]) + _flat(_a.bpn[2][1]) + _flat(_a.bpn[0][2]) + _flat(_a.bpn[1][2]) + _flat(_a.bpn[2][2]) + _flat(_a.along) + _flat(_a.xpl) + _flat(_a.ypl) + _flat(_a.sphi) + _flat(_a.cphi) + _flat(_a.diurab) + _flat(_a.eral) + _flat(_a.refa) + _flat(_a.refb) + _flat(_r[1])
    _exp = [13.252484686224758, -0.9741827107320875, -0.21151301904897166, -0.09179840189496756, -0.9736425572586935, -0.20924521216033362, -0.09075578153885665, 0.9998233240913899, 2.0787049945204893e-05, -8.955360133238868e-05, -3.863338993055887e-05, 0.999999995027756, 0.9999991390295148, 4.9786500753155294e-08, 0.0013122272008502934, -1.1363366528124865e-08, 0.9999999995713155, -2.9280862309753673e-05, -0.0013122272017455537, 2.928082218847679e-05, 0.9999991386008312, -0.5278008060295996, 1.133427418130753e-06, 1.4533475957806462e-06, -0.9440115679003211, 0.3299123514971475, 0, 2.617608909189664, 0.0002014187785940397, -2.3614083149436963e-07, -0.0030205483548024128]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a_, _b in zip(_v, _exp):
        assert abs(float(_a_) - float(_b)) <= 1e-11, (_a_, _b)


def test_pymApcs():
    _r = sf.pymApcs(2456384.5, 0.970031644, [[-1836024.09, 1056607.72, -5998795.26], [-77.0361767, -133.310856, 0.0971855934]], [[-0.974170438, -0.211520082, -0.0917583024], [0.00364365824, -0.0154287319, -0.00668922024]], [-0.973458265, -0.209215307, -0.0906996477])
    _a = _r[0] if isinstance(_r, tuple) else _r
    _v = _flat(_a.pmt) + _flat(_a.eb[0]) + _flat(_a.eb[1]) + _flat(_a.eb[2]) + _flat(_a.eh[0]) + _flat(_a.eh[1]) + _flat(_a.eh[2]) + _flat(_a.em) + _flat(_a.v[0]) + _flat(_a.v[1]) + _flat(_a.v[2]) + _flat(_a.bm1) + _flat(_a.bpn[0][0]) + _flat(_a.bpn[1][0]) + _flat(_a.bpn[2][0]) + _flat(_a.bpn[0][1]) + _flat(_a.bpn[1][1]) + _flat(_a.bpn[2][1]) + _flat(_a.bpn[0][2]) + _flat(_a.bpn[1][2]) + _flat(_a.bpn[2][2])
    _exp = [13.252484686225873, -0.9741827110629881, -0.2115130190136416, -0.09179840186954412, -0.9736425571689454, -0.20924521258504358, -0.090755781522483, 0.9998233241709796, 2.0787049932826855e-05, -8.955360106989405e-05, -3.863338994289409e-05, 0.9999999950277562, 1, 0, 0, 0, 1, 0, 0, 0, 1]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a_, _b in zip(_v, _exp):
        assert abs(float(_a_) - float(_b)) <= 1e-11, (_a_, _b)


def test_pymApcs13():
    _r = sf.pymApcs13(2456165.5, 0.401182685, [[-6241497.16, 401346.896, -1251136.04], [-29.264597, -455.021831, 0.0266151194]])
    _a = _r[0] if isinstance(_r, tuple) else _r
    _v = _flat(_a.pmt) + _flat(_a.eb[0]) + _flat(_a.eb[1]) + _flat(_a.eb[2]) + _flat(_a.eh[0]) + _flat(_a.eh[1]) + _flat(_a.eh[2]) + _flat(_a.em) + _flat(_a.v[0]) + _flat(_a.v[1]) + _flat(_a.v[2]) + _flat(_a.bm1) + _flat(_a.bpn[0][0]) + _flat(_a.bpn[1][0]) + _flat(_a.bpn[2][0]) + _flat(_a.bpn[0][1]) + _flat(_a.bpn[1][1]) + _flat(_a.bpn[2][1]) + _flat(_a.bpn[0][2]) + _flat(_a.bpn[1][2]) + _flat(_a.bpn[2][2])
    _exp = [12.651337940273786, 0.9012691529025251, -0.4173999812023194, -0.18099065111464296, 0.893993910176013, -0.41110538917340217, -0.17823368806369974, 1.0104283843734911, 4.279877294121698e-05, 7.963255087052121e-05, 3.517564013384692e-05, 0.9999999952947981, 1, 0, 0, 0, 1, 0, 0, 0, 1]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a_, _b in zip(_v, _exp):
        assert abs(float(_a_) - float(_b)) <= 1e-11, (_a_, _b)


def test_pymApio():
    _r = sf.pymApio(-3.01974337e-11, 3.14540971, -0.527800806, -1.2345856, 2738.0, 2.47230737e-7, 1.82640464e-6, 0.000201418779, -2.36140831e-7)
    _a = _r[0] if isinstance(_r, tuple) else _r
    _v = _flat(_a.along) + _flat(_a.xpl) + _flat(_a.ypl) + _flat(_a.sphi) + _flat(_a.cphi) + _flat(_a.diurab) + _flat(_a.eral) + _flat(_a.refa) + _flat(_a.refb)
    _exp = [-0.5278008060295996, 1.133427418130753e-06, 1.4533475957806462e-06, -0.9440115679003211, 0.3299123514971475, 5.135843661699913e-07, 2.6176089039704005, 0.000201418779, -2.36140831e-07]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a_, _b in zip(_v, _exp):
        assert abs(float(_a_) - float(_b)) <= 1e-11, (_a_, _b)


def test_pymAtcc13():
    _r = sf.pymAtcc13(2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0, 2456165.5, 0.401182685)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2.7101265045313725, 0.17406325376283502]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymAtci13():
    _r = sf.pymAtci13(2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0, 2456165.5, 0.401182685)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2.710121572968697, 0.1729371367219539, -0.0029006187126573756]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymAtco13():
    _r = sf.pymAtco13(2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0, 2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856, 2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.09251774485485516, 1.4076614052564993, -0.09265154431529725, 0.1716626560072526, 2.710260453504961, -0.0030205483548024128]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymAtic13():
    _r = sf.pymAtic13(2.710121572969038991, 0.1729371367218230438, 2456165.5, 0.401182685)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2.7101265045317167, 0.17406325376270346, -0.0029006187126573756]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymAtio13():
    _r = sf.pymAtio13(2.710121572969038991, 0.1729371367218230438, 2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856, 2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.09233952224895123, 1.40775870451355, -0.09247619879881698, 0.17176534357562348, 2.7100851079884807]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymBp00():
    _r = sf.pymBp00(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999999999999942, -7.078279744199197e-08, 8.056217146976134e-08, 7.078279477857338e-08, 0.999999999999997, 3.3060414542221364e-08, -8.056217380986972e-08, -3.3060408839805523e-08, 0.9999999999999962, 0.9999995504864049, 0.0008696113836207084, 0.0003778928813389333, -0.0008696113818227266, 0.9999996218879366, -1.6906792630092422e-07, -0.0003778928854764695, -1.5955210041952866e-07, 0.9999999285984683, 0.9999995505175088, 0.0008695405883617885, 0.0003779734722239007, -0.0008695405990410864, 0.9999996219494925, -1.360775820404982e-07, -0.0003779734476558185, -1.925857585832024e-07, 0.9999999285680153]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymBp06():
    _r = sf.pymBp06(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999999999999942, -7.078368960971557e-08, 8.056213977613186e-08, 7.078368694637675e-08, 0.999999999999997, 3.305943742989134e-08, -8.056214211620056e-08, -3.305943172740587e-08, 0.9999999999999962, 0.999999550486496, 0.0008696112578855405, 0.000377892929334139, -0.0008696112560510187, 0.9999996218880459, -1.6916461689418963e-07, -0.0003778929335557603, -1.594554040786495e-07, 0.9999999285984501, 0.9999995505176007, 0.0008695404617348209, 0.0003779735201865589, -0.0008695404723772031, 0.9999996219496027, -1.3617524970802702e-07, -0.00037797349570340897, -1.924880847894457e-07, 0.9999999285679972]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymBpn2xy():
    _r = sf.pymBpn2xy([[9.999962358680738e-1, -2.516417057665452e-3, -1.093569785342370e-3], [2.516462370370876e-3, 9.999968329010883e-1, 4.006159587358310e-5], [1.093465510215479e-3, -4.281337229063151e-5, 9.999994012499173e-1]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.001093465510215479, -4.281337229063151e-05]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2i00a():
    _r = sf.pymC2i00a(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999998323037166, 5.58152634899214e-10, -0.0005791308477073444, -2.3842662278707524e-08, 0.9999999991917405, -4.02059495502821e-05, 0.0005791308472168153, 4.0205956615915e-05, 0.9999998314954572]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2i00b():
    _r = sf.pymC2i00b(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999998323040954, 5.581526349131824e-10, -0.0005791301934855394, -2.3842392854991757e-08, 0.9999999991917574, -4.02055297481903e-05, 0.0005791301929950209, 4.0205536813737205e-05, 0.999999831495853]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2i06a():
    _r = sf.pymC2i06a(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999998323037159, 5.581121329587614e-10, -0.000579130848774053, -2.3842531694523067e-08, 0.9999999991917468, -4.020579392895682e-05, 0.0005791308482835292, 4.0205800994540205e-05, 0.9999998314954629]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2ibpn():
    _r = sf.pymC2ibpn(2400000.5, 50123.9999, [[9.999962358680738e-1, -2.516417057665452e-3, -1.093569785342370e-3], [2.516462370370876e-3, 9.999968329010883e-1, 4.006159587358310e-5], [1.093465510215479e-3, -4.281337229063151e-5, 9.999994012499173e-1]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.999999402166409, -3.869195948017504e-09, -0.0010934655113832852, 5.068413965715446e-08, 0.9999999990835076, 4.281334246452709e-05, 0.001093465510215479, -4.281337229063151e-05, 0.9999994012499173]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2ixy():
    _r = sf.pymC2ixy(2400000.5, 53736, 0.5791308486706011000e-3, 0.4020579816732961219e-4)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999998323037157, 5.581526349032241e-10, -0.0005791308491611264, -2.384257057469843e-08, 0.9999999991917469, -4.0205791101723245e-05, 0.0005791308486706011, 4.020579816732961e-05, 0.9999998314954628]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2ixys():
    _r = sf.pymC2ixys(0.5791308486706011000e-3, 0.4020579816732961219e-4, -0.1220040848472271978e-7)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999998323037157, 5.581984869168499e-10, -0.0005791308491611282, -2.3842616426704402e-08, 0.9999999991917469, -4.020579110169669e-05, 0.0005791308486706011, 4.020579816732961e-05, 0.9999998314954628]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2s():
    _r = sf.pymC2s([100.0, -50.0, 25.0])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.4636476090008061, 0.21998797739545944]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2t00a():
    _r = sf.pymC2t00a(2400000.5, 53736.0, 2400000.5, 53736.0, 2.55060238e-7, 1.860359247e-6)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.18103321283071827, 0.9834769806938458, 6.555535638688342e-05, -0.9834768134135985, -0.18103322036495206, 0.0005749801116141057, 0.0005773474014081406, 3.9618323917701634e-05, 0.9999998325501692]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2t00b():
    _r = sf.pymC2t00b(2400000.5, 53736.0, 2400000.5, 53736.0, 2.55060238e-7, 1.860359247e-6)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.1810332128439679, 0.9834769806913872, 6.555565082458416e-05, -0.9834768134115436, -0.1810332203784002, 0.0005749793922030017, 0.0005773467471863534, 3.961790411549945e-05, 0.9999998325505636]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2t06a():
    _r = sf.pymC2t06a(2400000.5, 53736.0, 2400000.5, 53736.0, 2.55060238e-7, 1.860359247e-6)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.18103321283058973, 0.9834769806938592, 6.555550962998436e-05, -0.9834768134136215, -0.1810332203649131, 0.0005749800844905594, 0.0005773474024748546, 3.9618168296326906e-05, 0.9999998325501748]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2tcio():
    _r = sf.pymC2tcio([[0.9999998323037164738, 0.5581526271714303683e-9, -0.5791308477073443903e-3], [-0.2384266227524722273e-7, 0.9999999991917404296, -0.4020594955030704125e-4], [0.5791308472168153320e-3, 0.4020595661593994396e-4, 0.9999998314954572365]], 1.75283325530307, [[0.9999999999999674705, -0.1367174580728847031e-10, 0.2550602379999972723e-6], [0.1414624947957029721e-10, 0.9999999999982694954, -0.1860359246998866338e-5], [-0.2550602379741215275e-6, 0.1860359247002413923e-5, 0.9999999999982369658]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.18103321283071105, 0.983476980693847, 6.555535638685467e-05, -0.9834768134135997, -0.18103322036494485, 0.0005749801116141106, 0.0005773474014081407, 3.961832391772659e-05, 0.9999998325501692]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2teqx():
    _r = sf.pymC2teqx([[0.9999989440476103608, -0.1332881761240011518e-2, -0.5790767434730085097e-3], [0.1332858254308954453e-2, 0.9999991109044505944, -0.4097782710401555759e-4], [0.5791308472168153320e-3, 0.4020595661593994396e-4, 0.9999998314954572365]], 1.754166138040730516, [[0.9999999999999674705, -0.1367174580728847031e-10, 0.2550602379999972723e-6], [0.1414624947957029721e-10, 0.9999999999982694954, -0.1860359246998866338e-5], [-0.2550602379741215275e-6, 0.1860359247002413923e-5, 0.9999999999982369658]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.18103321285286858, 0.9834769806897685, 6.555535639982635e-05, -0.9834768134095211, -0.18103322038710237, 0.0005749801116126439, 0.000577347401408154, 3.961832391768641e-05, 0.9999998325501692]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2tpe():
    _r = sf.pymC2tpe(2400000.5, 53736.0, 2400000.5, 53736.0, -0.9630909107115582393e-5, 0.4090789763356509900, 2.55060238e-7, 1.860359247e-6)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.18136779957630295, 0.9023482206891683, -0.39099029386410855, -0.9834147641476805, -0.16598836354349952, 0.0730976389804282, 0.0010596854306732153, 0.3977631855605079, 0.9174875068792735]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymC2txy():
    _r = sf.pymC2txy(2400000.5, 53736.0, 2400000.5, 53736.0, 0.5791308486706011000e-3, 0.4020579816732961219e-4, 2.55060238e-7, 1.860359247e-6)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.18103321283062793, 0.983476980693852, 6.555551248057666e-05, -0.9834768134136143, -0.18103322036495292, 0.000574980084359414, 0.0005773474028619264, 3.9618165469116246e-05, 0.9999998325501747]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymCal2jd():
    _r = sf.pymCal2jd(2003, 6, 1)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2400000.5, 52791]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymCp():
    _r = sf.pymCp([0.3, 1.2, -2.5])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.3, 1.2, -2.5]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymCpv():
    _r = sf.pymCpv([[0.3, 1.2, -2.5], [-0.5, 3.1, 0.9]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.3, 1.2, -2.5, -0.5, 3.1, 0.9]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymCr():
    _r = sf.pymCr([[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2, 3, 2, 3, 2, 3, 3, 4, 5]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymD2tf():
    _r = sf.pymD2tf(4, -0.987654321)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [45, 23, 42, 13, 3333]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymEceq06():
    _r = sf.pymEceq06(2456165.5, 0.401182685, 5.1, -0.9)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [5.533459733613628, -1.2465429325544806]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymEcm06():
    _r = sf.pymEcm06(2456165.5, 0.401182685)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999952427708702, -0.0028290620576630426, -0.0012291637411000176, 0.0030845468769086534, 0.9174891871550392, 0.3977487611849338, 2.488512951527406e-06, -0.39775066041611956, 0.9174935488232863]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymEpv00():
    _r = sf.pymEpv00(2400000.5, 53411.52501161)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.7757238809297706, 0.559805224136334, 0.2426998466481687, -0.010918918241473138, -0.01247187268440845, -0.005407569418065039, -0.7714104440491112, 0.5598412061824172, 0.24259962777224525, -0.010918742681168233, -0.012465254617328616, -0.0054047731809662315]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymEqec06():
    _r = sf.pymEqec06(1234.5, 2440000.5, 1.234, 0.987)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.3425099189946545, 0.5926215259704608]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymFk425():
    _r = sf.pymFk425(0.07626899753879587532, -1.137405378399605780, 0.1973749217849087460e-4, 0.5659714913272723189e-5, 0.134, 8.7)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.08757989933556445, -1.132279113042092, 1.953670614474396e-05, 5.63768667865964e-06, 0.13399199505827677, 8.736999669183529]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymFk45z():
    _r = sf.pymFk45z(0.01602284975382960982, -0.1164347929099906024, 1954.677617625256806)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.027192959116068623, -0.1115766001565927]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymFk524():
    _r = sf.pymFk524(0.8723503576487275595, -0.7517076365138887672, 0.2019447755430472323e-4, 0.3541563940505160433e-5, 0.1559, 86.87)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.8636359659799604, -0.7550281733160843, 2.0236281927471725e-05, 3.6244597549353345e-06, 0.15600799632993903, 86.79606353469164]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymFk52h():
    _r = sf.pymFk52h(1.76779433, -0.2917517103, -1.91851572e-7, -5.8468475e-6, 0.379210, -7.6)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.7677942262999475, -0.29175160705303915, -1.9618741256057212e-07, -5.845990517669391e-06, 0.37921, -7.600000094000025]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymFk54z():
    _r = sf.pymFk54z(0.02719026625066316119, -0.1115815170738754813, 1954.677308160316374)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.016020155883900655, -0.11643971011107654, -1.1757126484710908e-08, 2.108109051316431e-08]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymFk5hz():
    _r = sf.pymFk5hz(1.76779433, -0.2917517103, 2400000.5, 54479.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.767794191464424, -0.29175160016798846]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymFw2m():
    _r = sf.pymFw2m(-0.2243387670997992368e-5, 0.4091014602391312982, -0.9501954178013015092e-3, 0.4091014316587367472)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999995505176007, 0.0008695404617348192, 0.00037797352018655825, -0.0008695404723772016, 0.9999996219496027, -1.3617524968871e-07, -0.00037797349570340826, -1.9248808480876157e-07, 0.9999999285679972]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymFw2xy():
    _r = sf.pymFw2xy(-0.2243387670997992368e-5, 0.4091014602391312982, -0.9501954178013015092e-3, 0.4091014316587367472)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.00037797349570340826, -1.9248808480876157e-07]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymH2fk5():
    _r = sf.pymH2fk5(1.767794352, -0.2917512594, -2.76413026e-6, -5.92994449e-6, 0.379210, -7.6)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.7677944557000655, -0.2917513626469639, -2.7597945024511204e-06, -5.930801409326283e-06, 0.37921, -7.600000130907112]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymHd2ae():
    _r = sf.pymHd2ae(1.1, 1.2, 0.3)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [5.916889243730066, 0.44721863049904864]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymHd2pa():
    _r = sf.pymHd2pa(1.1, 1.2, 0.3)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.9062274280019955]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymHfk5z():
    _r = sf.pymHfk5z(1.767794352, -0.2917512594, 2400000.5, 54479.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.7677944905355811, -0.2917513695320114, 4.335890983539243e-09, -8.569648841237746e-10]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymJd2cal():
    _r = sf.pymJd2cal(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1996, 2, 10, 0.9999]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymLteceq():
    _r = sf.pymLteceq(2500.0, 1.5, 0.6)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.2751560218619211, 0.9966573543519205]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymLtecm():
    _r = sf.pymLtecm(-3000.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.3564105644859789, 0.8530575738617683, 0.381135520779506, -0.934328346964071, 0.3247830597681746, 0.14678727515359408, 0.0014316361912011678, -0.4084222566960599, 0.9127919865189031]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymLteqec():
    _r = sf.pymLteqec(-1500.0, 1.234, 0.987)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.5039483649047115, 0.5848534459726225]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymLtp():
    _r = sf.pymLtp(1666.666)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9967044141159214, 0.0743780189319321, 0.03237624409345603, -0.07437802731819618, 0.9972293894454534, -0.0012057688427235932, -0.03237622482766576, -0.001206286039697609, 0.9994750246704011]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymLtpb():
    _r = sf.pymLtpb(1666.666)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9967044167723272, 0.0743779473120334, 0.03237632684841626, -0.07437795663437177, 0.9972293947500014, -0.0012057418659112433, -0.03237630543224665, -0.0012063167910764854, 0.9994750220222439]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymLtpecl():
    _r = sf.pymLtpecl(-1500.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.00047686256764770964, -0.40522595330918754, 0.9142164401096448]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymLtpequ():
    _r = sf.pymLtpequ(-2500.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.35866525602373267, -0.19969789107711286, 0.911855244225082]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymMoon98():
    _r = sf.pymMoon98(2400000.5, 43999.9)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.002601295959971044, 0.0006139750944302743, 0.0002640794528229829, -0.0001244321506649895, -0.0005219076942678119, -0.0001716132214378462]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymNum00a():
    _r = sf.pymNum00a(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999999999536228, 8.836238544090872e-06, 3.830835237722401e-06, -8.83608288079857e-06, 0.9999999991354656, -4.0632408653625e-05, -3.831194272065996e-06, 4.063237480216292e-05, 0.9999999991671661]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymNum00b():
    _r = sf.pymNum00b(2400000.5, 53736)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.999999999953607, 8.837746144871248e-06, 3.831488838252203e-06, -8.837590456632305e-06, 0.9999999991354692, -4.0631987985595914e-05, -3.831847930134941e-06, 4.063195412258168e-05, 0.9999999991671806]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymNum06a():
    _r = sf.pymNum06a(2400000.5, 53736)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999999999536228, 8.836241998111535e-06, 3.8308346084152875e-06, -8.83608633487074e-06, 0.9999999991354658, -4.063240188248455e-05, -3.831193642839398e-06, 4.0632368031014796e-05, 0.9999999991671663]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymNumat():
    _r = sf.pymNumat(0.4090789763356509900, -0.9630909107115582393e-5, 0.4063239174001678826e-4)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999999999536228, 8.83623932023625e-06, 3.830833447458252e-06, -8.83608365701669e-06, 0.9999999991354654, -4.0632408653618574e-05, -3.8311924818333855e-06, 4.063237480216934e-05, 0.9999999991671661]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymNut00a():
    _r = sf.pymNut00a(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-9.630909107115518e-06, 4.063239174001679e-05]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymNut00b():
    _r = sf.pymNut00b(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-9.632552291148363e-06, 4.063197106621159e-05]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymNut06a():
    _r = sf.pymNut06a(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-9.63091202582031e-06, 4.06323849688725e-05]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymNut80():
    _r = sf.pymNut80(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-9.643658353226563e-06, 4.060051006879713e-05]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymNutm80():
    _r = sf.pymNutm80(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999999999535, 8.847935789636432e-06, 3.8359065021640195e-06, -8.847780042583437e-06, 0.999999999136657, -4.060052702727131e-05, -3.836265729708479e-06, 4.0600493086126384e-05, 0.9999999991684415]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymP06e():
    _r = sf.pymP06e(2400000.5, 52541.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.4090926006005829, 0.0006664369630191613, 0.4090925973783256, 5.561149371265209e-07, -6.191517193290621e-06, 6.216441751884383e-06, 3.0520141800237797, 0.4090864054922432, 1.3877033795309153e-06, 0.00029217898466517907, 0.0003178773290332009, 0.00026509327016574973, 0.0006651637681381016, 1.398077115963755e-06, 0.40908640908374627, 0.0006664464807480921]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymP2s():
    _r = sf.pymP2s([100.0, -50.0, 25.0])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.4636476090008061, 0.21998797739545944, 114.564392373896]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPb06():
    _r = sf.pymPb06(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.0005092634016326479, -0.00036027720605660444, -0.0003779735537167811]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPfw06():
    _r = sf.pymPfw06(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-2.2433876709979958e-06, 0.4091014602391313, -0.0009501954178013031, 0.40910143165873675]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPmat00():
    _r = sf.pymPmat00(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999995505175088, 0.0008695405883617885, 0.0003779734722239007, -0.0008695405990410864, 0.9999996219494925, -1.360775820404982e-07, -0.0003779734476558185, -1.925857585832024e-07, 0.9999999285680153]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPmat06():
    _r = sf.pymPmat06(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999995505176007, 0.0008695404617348209, 0.0003779735201865589, -0.0008695404723772031, 0.9999996219496027, -1.3617524970802702e-07, -0.00037797349570340897, -1.924880847894457e-07, 0.9999999285679972]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPmat76():
    _r = sf.pymPmat76(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999995504328351, 0.0008696632209480961, 0.00037791534749598884, -0.0008696632209485112, 0.9999996218428561, -1.6432847761118864e-07, -0.0003779153474950335, -1.643306746147367e-07, 0.999999928589979]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPmp():
    _r = sf.pymPmp([2.0, 2.0, 3.0], [1.0, 3.0, 4.0])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1, -1, -1]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPmpx():
    _r = sf.pymPmpx(1.234, 0.789, 1e-5, -2e-5, 1e-2, 10.0, 8.75, [0.9, 0.4, 0.1])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.23281376239603085, 0.6651097085397856, 0.709525776589636]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPmsafe():
    _r = sf.pymPmsafe(1.234, 0.789, 1e-5, -2e-5, 1e-2, 10.0, 2400000.5, 48348.5625, 2400000.5, 51544.5)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.234087484501017, 0.7888249982450468, 9.996457663586074e-06, -2.0000400851067547e-05, 0.009999997295356831, 10.3846838029392]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPn():
    _r = sf.pymPn([0.3, 1.2, -2.5])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2.7892651361962706, 0.10755521090731121, 0.43022084362924484, -0.8962934242275934]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPn00():
    _r = sf.pymPn00(2400000.5, 53736.0, -0.9632552291149335877e-5, 0.4063197106621141414e-4)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.409079178940423, 0.9999999999999942, -7.078279744199197e-08, 8.056217146976134e-08, 7.078279477857338e-08, 0.999999999999997, 3.3060414542221364e-08, -8.056217380986972e-08, -3.3060408839805523e-08, 0.9999999999999962, 0.9999989300532289, -0.0013416472267918243, -0.0005829880927190296, 0.001341647231069759, 0.999999099990875, -3.8374444415837154e-07, 0.0005829880828740958, -3.984203267708835e-07, 0.9999998300623538, 0.9999989300052244, -0.0013417179902397037, -0.0005829075749891684, 0.00134171801383174, 0.9999990998959192, -3.505759733565421e-07, 0.0005829075206857718, -4.315219955198609e-07, 0.9999998301093036, 0.999999999953607, 8.83774614487214e-06, 3.83148883825259e-06, -8.837590456633198e-06, 0.9999999991354692, -4.063198798559574e-05, -3.831847930135328e-06, 4.0631954122581504e-05, 0.9999999991671806, 0.9999989440499982, -0.0013328802536408484, -0.0005790760898731087, 0.0013328567469799487, 0.9999991109064769, -4.097740555723064e-05, 0.0005791301929950205, 4.020553681373703e-05, 0.999999831495853]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPn00a():
    _r = sf.pymPn00a(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-9.630909107115518e-06, 4.063239174001679e-05, 0.409079178940423, 0.9999999999999942, -7.078279744199197e-08, 8.056217146976134e-08, 7.078279477857338e-08, 0.999999999999997, 3.3060414542221364e-08, -8.056217380986972e-08, -3.3060408839805523e-08, 0.9999999999999962, 0.9999989300532289, -0.0013416472267918243, -0.0005829880927190296, 0.001341647231069759, 0.999999099990875, -3.8374444415837154e-07, 0.0005829880828740958, -3.984203267708835e-07, 0.9999998300623538, 0.9999989300052244, -0.0013417179902397037, -0.0005829075749891684, 0.00134171801383174, 0.9999990998959192, -3.505759733565421e-07, 0.0005829075206857718, -4.315219955198609e-07, 0.9999998301093036, 0.9999999999536228, 8.836238544090872e-06, 3.830835237722401e-06, -8.83608288079857e-06, 0.9999999991354656, -4.0632408653625e-05, -3.831194272065996e-06, 4.063237480216292e-05, 0.9999999991671661, 0.9999989440476104, -0.0013328817612400117, -0.0005790767434730086, 0.0013328582543089547, 0.9999991109044506, -4.0977827103965806e-05, 0.0005791308472168153, 4.0205956615915e-05, 0.9999998314954572]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPn00b():
    _r = sf.pymPn00b(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-9.632552291148363e-06, 4.063197106621159e-05, 0.409079178940423, 0.9999999999999942, -7.078279744199197e-08, 8.056217146976134e-08, 7.078279477857338e-08, 0.999999999999997, 3.3060414542221364e-08, -8.056217380986972e-08, -3.3060408839805523e-08, 0.9999999999999962, 0.9999989300532289, -0.0013416472267918243, -0.0005829880927190296, 0.001341647231069759, 0.999999099990875, -3.8374444415837154e-07, 0.0005829880828740958, -3.984203267708835e-07, 0.9999998300623538, 0.9999989300052244, -0.0013417179902397037, -0.0005829075749891684, 0.00134171801383174, 0.9999990998959192, -3.505759733565421e-07, 0.0005829075206857718, -4.315219955198609e-07, 0.9999998301093036, 0.999999999953607, 8.837746144871248e-06, 3.831488838252203e-06, -8.837590456632305e-06, 0.9999999991354692, -4.0631987985595914e-05, -3.831847930134941e-06, 4.063195412258168e-05, 0.9999999991671806, 0.9999989440499982, -0.0013328802536408493, -0.0005790760898731092, 0.0013328567469799496, 0.9999991109064769, -4.097740555723082e-05, 0.0005791301929950209, 4.0205536813737205e-05, 0.999999831495853]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPn06a():
    _r = sf.pymPn06a(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-9.63091202582031e-06, 4.06323849688725e-05, 0.409078976335651, 0.9999999999999942, -7.078368960971557e-08, 8.056213977613186e-08, 7.078368694637675e-08, 0.999999999999997, 3.305943742989134e-08, -8.056214211620056e-08, -3.305943172740587e-08, 0.9999999999999962, 0.9999989300536855, -0.0013416468862044438, -0.0005829880933488628, 0.0013416468905697821, 0.999999099991332, -3.835944216374477e-07, 0.0005829880833027868, -3.985701514686976e-07, 0.9999998300623535, 0.9999989300056797, -0.0013417176505450595, -0.0005829075756493729, 0.001341717674223918, 0.9999990998963748, -3.504269280170069e-07, 0.0005829075211461455, -4.316708436255949e-07, 0.9999998301093033, 0.9999999999536228, 8.836241998111535e-06, 3.8308346084152875e-06, -8.83608633487074e-06, 0.9999999991354658, -4.063240188248455e-05, -3.831193642839398e-06, 4.0632368031014796e-05, 0.9999999991671663, 0.999998944048067, -0.001332881418091916, -0.0005790767447612043, 0.0013328579112509892, 0.9999991109049142, -4.097767128546785e-05, 0.0005791308482835292, 4.0205800994540205e-05, 0.9999998314954629]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPn06():
    _r = sf.pymPn06(2400000.5, 53736.0, -0.9632552291149335877e-5, 0.4063197106621141414e-4)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.409078976335651, 0.9999999999999942, -7.078368960971557e-08, 8.056213977613186e-08, 7.078368694637675e-08, 0.999999999999997, 3.305943742989134e-08, -8.056214211620056e-08, -3.305943172740587e-08, 0.9999999999999962, 0.9999989300536855, -0.0013416468862044438, -0.0005829880933488628, 0.0013416468905697821, 0.999999099991332, -3.835944216374477e-07, 0.0005829880833027868, -3.985701514686976e-07, 0.9999998300623535, 0.9999989300056797, -0.0013417176505450595, -0.0005829075756493729, 0.001341717674223918, 0.9999990998963748, -3.504269280170069e-07, 0.0005829075211461455, -4.316708436255949e-07, 0.9999998301093033, 0.999999999953607, 8.837746921149881e-06, 3.831487047682968e-06, -8.837591232983692e-06, 0.9999999991354692, -4.0631987985589314e-05, -3.831846139597251e-06, 4.063195412258793e-05, 0.9999999991671806, 0.9999989440504506, -0.0013328799131704927, -0.0005790760923225656, 0.0013328564065957548, 0.9999991109069367, -4.0977256511426416e-05, 0.0005791301952321297, 4.02053879619523e-05, 0.9999998314958577]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPnm00a():
    _r = sf.pymPnm00a(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999995832793134, 0.0008372384254137809, 0.0003639684306407151, -0.0008372535226570394, 0.9999996486491582, 4.132915262664073e-05, -0.0003639337004054318, -4.163386925461776e-05, 0.9999999329094391]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPnm00b():
    _r = sf.pymPnm00b(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999995832776208, 0.0008372401264429655, 0.00036396916814502716, -0.0008372552234147138, 0.9999996486477686, 4.132832190946053e-05, -0.0003639344385341866, -4.1633039774215225e-05, 0.999999932909205]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPnm06a():
    _r = sf.pymPnm06a(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999995832794205, 0.0008372382772630962, 0.0003639684771140623, -0.0008372533744743683, 0.9999996486492861, 4.1329059446110195e-05, -0.0003639337469629465, -4.163377605910664e-05, 0.999999932909426]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPnm80():
    _r = sf.pymPnm80(2400000.5, 50123.9999)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999995831934612, 0.0008373654045728124, 0.0003639121916933106, -0.0008373804896118301, 0.9999996485439674, 4.13020251042155e-05, -0.0003638774789072144, -4.160674085851722e-05, 0.9999999329310275]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPom00():
    _r = sf.pymPom00(2.55060238e-7, 1.860359247e-6, -0.1367174580728891460e-10)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9999999999999675, -1.367174580728847e-11, 2.550602379999972e-07, 1.4146249479570297e-11, 0.9999999999982695, -1.8603592469988663e-06, -2.5506023797412153e-07, 1.860359247002414e-06, 0.999999999998237]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPpp():
    _r = sf.pymPpp([2.0, 2.0, 3.0], [1.0, 3.0, 4.0])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [3, 5, 7]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPpsp():
    _r = sf.pymPpsp([2.0, 2.0, 3.0], 5.0, [1.0, 3.0, 4.0])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [7, 17, 23]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPr00():
    _r = sf.pymPr00(2400000.5, 53736)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-8.716465172668348e-08, -7.342018386722813e-09]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPrec76():
    _r = sf.pymPrec76(2400000.5, 33282.0, 2400000.5, 51544.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.005588961642000161, 0.005589922365870681, 0.004858945471687297]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPv2p():
    _r = sf.pymPv2p([[0.3, 1.2, -2.5], [-0.5, 3.1, 0.9]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.3, 1.2, -2.5]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPv2s():
    _r = sf.pymPv2s([[-0.4514964673880165, 0.03093394277342585, 0.05594668105108779], [1.292270850663260e-5, 2.652814182060692e-6, 2.568431853930293e-6]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [3.0731853071795867, 0.123, 0.45599999999999996, -7.8e-06, 9.010000000000002e-06, -1.2299999999999999e-05]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPvdpv():
    _r = sf.pymPvdpv([[2.0, 2.0, 3.0], [6.0, 0.0, 4.0]], [[1.0, 3.0, 4.0], [0.0, 2.0, 8.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [20, 50]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPvm():
    _r = sf.pymPvm([[0.3, 1.2, -2.5], [0.45, -0.25, 1.1]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2.7892651361962706, 1.2144957801491119]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPvmpv():
    _r = sf.pymPvmpv([[2.0, 2.0, 3.0], [5.0, 6.0, 3.0]], [[1.0, 3.0, 4.0], [3.0, 2.0, 1.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1, -1, -1, 2, 4, 2]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPvppv():
    _r = sf.pymPvppv([[2.0, 2.0, 3.0], [5.0, 6.0, 3.0]], [[1.0, 3.0, 4.0], [3.0, 2.0, 1.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [3, 5, 7, 8, 8, 4]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPvstar():
    _r = sf.pymPvstar([[126668.5912743160601, 2136.792716839935195, -245251.2339876830091], [-0.4051854035740712739e-2, -0.6253919754866173866e-2, 0.1189353719774107189e-1]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.01686756, -1.093989828, -1.7832351600004728e-05, 2.3360240470006194e-06, 0.74723, -21.60000010107306]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPvu():
    _r = sf.pymPvu(2920.0, [[126668.5912743160734, 2136.792716839935565, -245251.2339876830229], [-0.4051854035740713039e-2, -0.6253919754866175788e-2, 0.1189353719774107615e-1]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [126656.7598605317, 2118.5312711557262, -245216.5048590656, -0.004051854035740713, -0.006253919754866176, 0.011893537197741076]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPvup():
    _r = sf.pymPvup(2920.0, [[126668.5912743160734, 2136.792716839935565, -245251.2339876830229], [-0.4051854035740713039e-2, -0.6253919754866175788e-2, 0.1189353719774107615e-1]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [126656.7598605317, 2118.5312711557262, -245216.5048590656]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPvxpv():
    _r = sf.pymPvxpv([[2.0, 2.0, 3.0], [6.0, 0.0, 4.0]], [[1.0, 3.0, 4.0], [0.0, 2.0, 8.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-1, -5, 4, -2, -36, 22]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymPxp():
    _r = sf.pymPxp([2.0, 2.0, 3.0], [1.0, 3.0, 4.0])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-1, -5, 4]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymRefco():
    _r = sf.pymRefco(800.0, 10.0, 0.9, 0.4)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.0002264949956241415, -2.598658261729344e-07]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymRm2v():
    _r = sf.pymRm2v([[0.00, -0.80, -0.60], [0.80, -0.36, 0.48], [0.60, 0.48, -0.64]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0, 1.413716694115407, -1.8849555921538759]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymRv2m():
    _r = sf.pymRv2m([0.0, 1.41371669, -1.88495559])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.707106778222112, -0.565685427680913, -0.4242640700104211, 0.565685427680913, -0.09254833945322742, -0.8194112531408834, 0.4242640700104211, -0.8194112531408834, 0.38544156123111545]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymRx():
    _r = sf.pymRx(0.3456789, [[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2, 3, 2, 3.8390433882356123, 3.237033249594112, 4.5167143790059825, 1.8060304159245018, 3.0857115453363724, 3.6877216839778733]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymRxp():
    _r = sf.pymRxp([[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]], [0.2, 1.5, 0.1])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [5.1, 3.9, 7.1]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymRxr():
    _r = sf.pymRxr([[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]], [[1.0, 2.0, 2.0], [4.0, 1.0, 1.0], [3.0, 0.0, 1.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [20, 7, 9, 20, 8, 11, 34, 10, 15]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymRy():
    _r = sf.pymRy(0.3456789, [[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.865184781897816, 1.4671949205393167, 0.18751379112744573, 3, 2, 3, 3.5002078928504274, 4.7798890222622985, 5.3818991609037985]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymRz():
    _r = sf.pymRz(0.3456789, [[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2.8981977542089266, 3.5002078928504274, 2.8981977542089266, 2.1448659113096866, 0.865184781897816, 2.1448659113096866, 3, 4, 5]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymS2p():
    _r = sf.pymS2p(-3.21, 0.123, 0.456)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.4514964673880165, 0.030933942773425867, 0.05594668105108779]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymS2pv():
    _r = sf.pymS2pv(-3.21, 0.123, 0.456, -7.8e-6, 9.01e-6, -1.23e-5)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.4514964673880165, 0.030933942773425867, 0.05594668105108779, 1.2922708506632602e-05, 2.6528141820606914e-06, 2.568431853930292e-06]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymS2xpv():
    _r = sf.pymS2xpv(2.0, 3.0, [[0.3, 1.2, -2.5], [0.5, 2.3, -0.4]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.6, 2.4, -5, 1.5, 6.9, -1.2]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymStarpm():
    _r = sf.pymStarpm(0.01686756, -1.093989828, -1.78323516e-5, 2.336024047e-6, 0.74723, -21.6, 2400000.5, 50083.0, 2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.016689190694142562, -1.093966454217128, -1.7836626821531766e-05, 2.3380929159839896e-06, 0.7473533835317719, -21.59905170476417]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymSxp():
    _r = sf.pymSxp(2.0, [0.3, 1.2, -2.5])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.6, 2.4, -5]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymSxpv():
    _r = sf.pymSxpv(2.0, [[0.3, 1.2, -2.5], [0.5, 3.2, -0.7]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.6, 2.4, -5, 1, 6.4, -1.4]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTaitt():
    _r = sf.pymTaitt(2453750.5, 0.892482639)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.892855139]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTaiut1():
    _r = sf.pymTaiut1(2453750.5, 0.892482639, -32.6659)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8921045614537036]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTaiutc():
    _r = sf.pymTaiutc(2453750.5, 0.892482639)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8921006945555555]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTcbtdb():
    _r = sf.pymTcbtdb(2453750.5, 0.893019599)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8928551362746343]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTcgtt():
    _r = sf.pymTcgtt(2453750.5, 0.892862531)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8928551387488817]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTdbtcb():
    _r = sf.pymTdbtcb(2453750.5, 0.892855137)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8930195997253657]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTdbtt():
    _r = sf.pymTdbtt(2453750.5, 0.892855137, -0.000201)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8928551393263889]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTf2a():
    _r = sf.pymTf2a('+', 4, 58, 20.2)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.3017392781895374]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTf2d():
    _r = sf.pymTf2d(' ', 23, 55, 10.9)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.9966539351851852]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTpors():
    _r = sf.pymTpors(-0.03, 0.07, 1.3, 1.5)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [1.7366215777832088, 1.4367365618440904, 4.004971075806584, 1.565084088476418]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTpsts():
    _r = sf.pymTpsts(-0.03, 0.07, 2.3, 1.5)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.759612716735963, 1.5408646451092631]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTpxes():
    _r = sf.pymTpxes(1.3, 1.55, 2.3, 1.5)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [-0.017532009832369806, 0.05962940005778713]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTr():
    _r = sf.pymTr([[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2, 3, 3, 3, 2, 4, 2, 3, 5]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTrxp():
    _r = sf.pymTrxp([[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]], [0.2, 1.5, 0.1])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [5.2, 4, 5.4]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTrxpv():
    _r = sf.pymTrxpv([[2.0, 3.0, 2.0], [3.0, 2.0, 3.0], [3.0, 4.0, 5.0]], [[0.2, 1.5, 0.1], [1.5, 0.2, 0.1]])
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [5.2, 4, 5.4, 3.9, 5.3, 4.1]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTttai():
    _r = sf.pymTttai(2453750.5, 0.892482639)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.892110139]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTttcg():
    _r = sf.pymTttcg(2453750.5, 0.892482639)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8924900312508587]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTttdb():
    _r = sf.pymTttdb(2453750.5, 0.892855139, -0.000201)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8928551366736112]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymTtut1():
    _r = sf.pymTtut1(2453750.5, 0.892855139, 64.8499)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8921045614537036]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymUt1tai():
    _r = sf.pymUt1tai(2453750.5, 0.892104561, -32.6659)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8924826385462963]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymUt1tt():
    _r = sf.pymUt1tt(2453750.5, 0.892104561, 64.8499)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8928551385462963]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymUt1utc():
    _r = sf.pymUt1utc(2453750.5, 0.892104561, 0.3341)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8921006941018519]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymUtctai():
    _r = sf.pymUtctai(2453750.5, 0.892100694)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8924826384444444]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymUtcut1():
    _r = sf.pymUtcut1(2453750.5, 0.892100694, 0.3341)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [2453750.5, 0.8921045608981482]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymXy06():
    _r = sf.pymXy06(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.0005791308486706011, 4.020579816732958e-05]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymXys00a():
    _r = sf.pymXys00a(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.0005791308472168153, 4.0205956615915e-05, -1.2200408484715497e-08]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymXys00b():
    _r = sf.pymXys00b(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.0005791301929950209, 4.0205536813737205e-05, -1.2200273772850832e-08]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)


def test_pymXys06a():
    _r = sf.pymXys06a(2400000.5, 53736.0)
    _v = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _v += _flat(_x)
    _exp = [0.0005791308482835292, 4.0205800994540205e-05, -1.22003229416458e-08]
    assert len(_v) == len(_exp), (repr(_v), _exp)
    for _a, _b in zip(_v, _exp):
        assert abs(float(_a) - float(_b)) <= 1e-11, (_a, _b)



# =====================================================================
# Extension module (IAU 2006J2 / 2000AR26 precession-nutation model)
# =====================================================================
_DATE1, _DATE2 = 2456165.5, 0.401182685

def test_extension_pymXy06J2():
    x, y = sf.pymXy06J2(_DATE1, _DATE2)
    assert np.isfinite(x) and np.isfinite(y)

def test_extension_pymS06J2():
    s = sf.pymS06J2(_DATE1, _DATE2, 0.0013122272, -2.92808623e-5)
    assert np.isfinite(s)

def test_extension_pymS06J2direct():
    assert np.isfinite(sf.pymS06J2direct(_DATE1, _DATE2))

def test_extension_pymXys06J2a():
    x, y, s = sf.pymXys06J2a(_DATE1, _DATE2)
    assert np.isfinite(x) and np.isfinite(y) and np.isfinite(s)

def test_extension_pymEo06J2a():
    assert np.isfinite(sf.pymEo06J2a(_DATE1, _DATE2))

def test_extension_pymOppolzer():
    dpsi, deps = sf.pymOppolzer(_DATE1, _DATE2)
    assert np.isfinite(dpsi) and np.isfinite(deps)

def test_extension_pymNut00aR26():
    dpsi, deps = sf.pymNut00aR26(_DATE1, _DATE2)
    assert np.isfinite(dpsi) and np.isfinite(deps)

def test_extension_pymObl06J2():
    assert np.isfinite(sf.pymObl06J2(_DATE1, _DATE2))

def test_extension_pymP06J2():
    p = sf.pymP06J2(_DATE1, _DATE2)
    assert len(p) == 5 and np.isfinite(np.asarray(p, dtype=float)).all()

def test_extension_pymPfw06J2():
    p = sf.pymPfw06J2(_DATE1, _DATE2)
    assert len(p) == 4 and np.isfinite(np.asarray(p, dtype=float)).all()

def test_extension_pymPnm06J2a():
    m = sf.pymPnm06J2a(_DATE1, _DATE2)
    assert np.shape(m) == (3, 3)
    assert np.allclose(m @ m.T, np.eye(3), atol=1e-6)

def test_extension_pymC2i06J2a():
    m = sf.pymC2i06J2a(_DATE1, _DATE2)
    assert np.shape(m) == (3, 3)
    assert np.allclose(m @ m.T, np.eye(3), atol=1e-6)

# vectorized extension: batch == scalar element-wise
def test_extension_vectorized():
    d1 = np.array([_DATE1, _DATE1]); d2 = np.array([_DATE2, _DATE2])
    a = sf.pymNut00aR26(d1, d2)
    s = sf.pymNut00aR26(_DATE1, _DATE2)
    assert np.allclose(np.asarray(a[0])[0], np.asarray(s[0]))
    m = sf.pymPnm06J2a(d1, d2)
    assert np.shape(m) == (2, 3, 3)


# =====================================================================
# Vectorization: scalar input must agree with array input, element-wise
# =====================================================================
def test_vectorized_utctai():
    utc1 = 2451545.0 + np.arange(1000.0); utc2 = np.zeros_like(utc1)
    tai1, tai2 = sf.pymUtctai(utc1, utc2)
    s1, s2 = sf.pymUtctai(2451545.0, 0.0)
    assert tai1.shape == (1000,)
    assert tai1[0] == np.asarray(s1).item()
    assert tai2[0] == np.asarray(s2).item()

def test_vectorized_cal2jd():
    djm0, djm = sf.pymCal2jd(np.array([2003, 2004]), np.array([6, 1]), np.array([1, 15]))
    assert np.allclose(djm, [52791.0, 53019.0])

def test_vectorized_jd2cal():
    iy, im, id_, fd = sf.pymJd2cal(np.array([2451545.0, 2451546.0]), np.array([0.0, 0.5]))
    assert iy[0] == 2000 and iy[1] == 2000

def test_vectorized_dat():
    dat = sf.pymDat(np.array([2003, 2020]), np.array([6, 1]), np.array([1, 1]), np.array([0.0, 0.0]))
    assert np.allclose(dat, [32.0, 37.0])

def test_vectorized_taitt():
    tt1, tt2 = sf.pymTaitt(np.array([2451545.0, 2451546.0]), np.array([0.5, 0.5]))
    assert tt1.shape == (2,)

def test_vectorized_tttdb():
    a, b = sf.pymTttdb(np.array([2451545.0, 2451546.0]), np.array([0.5, 0.5]), np.array([0.0, 0.0]))
    assert a.shape == (2,)

def test_vectorized_anp():
    r = sf.pymAnp(np.array([-0.1, -4.0]))
    assert np.allclose(r, [6.183185307179587, 2.2831853071795862])

def test_vectorized_s2c():
    c = sf.pymS2c(np.array([0.1, 0.2]), np.array([0.2, 0.3]))
    assert np.shape(c) == (2, 3)

def test_vectorized_pmsafe():
    ra, dec = 0.08788796644747092, -1.132188403551008
    pmra, pmdec = 8.27454225597756e-06, 5.647882757242327e-06
    px, rv = 116.18257854098105e-3, 9.283571
    b = sf.pymPmsafe(np.array([ra, ra]), np.array([dec, dec]), np.array([pmra, pmra]),
                     np.array([pmdec, pmdec]), np.array([px, px]), np.array([rv, rv]),
                     np.array([2400000.5, 2400000.5]), np.array([57388.450625, 57388.450625]),
                     np.array([2400000.5, 2400000.5]), np.array([60991.538933, 60991.538933]))
    s = sf.pymPmsafe(ra, dec, pmra, pmdec, px, rv, 2400000.5, 57388.450625, 2400000.5, 60991.538933)
    for i in range(6):
        assert np.asarray(b[i])[0] == pytest.approx(np.asarray(s[i]).item(), rel=1e-9)

def test_vectorized_era00():
    r = sf.pymEra00(np.array([2451545.0, 2451546.0]), np.array([0.0, 0.0]))
    assert np.allclose(r, [4.894961212823756, 4.912163391631917])


# =====================================================================
# ASTROM "13" routines: vectorized input must match scalar element-wise
# =====================================================================
def test_vectorized_atci13():
    rc, dc, pr, pd, px, rv = 2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0
    date1, date2 = 2456165.5, 0.401182685
    scalar = sf.pymAtci13(rc, dc, pr, pd, px, rv, date1, date2)
    args = [np.full(3, x) for x in (rc, dc, pr, pd, px, rv, date1, date2)]
    R = sf.pymAtci13(*args)
    assert R[0].shape == (3,)
    for i in range(3):
        assert R[i][0] == pytest.approx(np.asarray(scalar[i]).item(), rel=1e-11)

def test_vectorized_atic13():
    ri, di, date1, date2 = 2.710121572969038991, 0.1729371367218230438, 2456165.5, 0.401182685
    scalar = sf.pymAtic13(ri, di, date1, date2)
    args = [np.full(3, x) for x in (ri, di, date1, date2)]
    R = sf.pymAtic13(*args)
    assert R[0].shape == (3,)
    for i in range(3):
        assert R[i][0] == pytest.approx(np.asarray(scalar[i]).item(), rel=1e-11)
