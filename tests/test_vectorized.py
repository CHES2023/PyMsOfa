# -*- coding: utf-8 -*-
"""Vectorized-input check for every vectorized routine. Auto-generated."""
import numpy as np
import pytest
import PyMsOfa as sf


def _flat(x):
    if isinstance(x, str):
        return [ord(x)]
    if isinstance(x, np.ndarray):
        x = x.tolist()
    if isinstance(x, (tuple, list)):
        o = []
        for e in x:
            o += _flat(e)
        return o
    try:
        return [float(x)]
    except (TypeError, ValueError):
        return []



def test_vec_pymA2af():
    _r = sf.pymA2af(4, 2.345)
    _v = sf.pymA2af(np.array([4, 4]), np.array([2.345, 2.345]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymA2tf():
    _r = sf.pymA2tf(4, -3.01234)
    _v = sf.pymA2tf(np.array([4, 4]), np.array([-3.01234, -3.01234]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymAe2hd():
    _r = sf.pymAe2hd(5.5, 1.1, 0.7)
    _v = sf.pymAe2hd(np.array([5.5, 5.5]), np.array([1.1, 1.1]), np.array([0.7, 0.7]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymAf2a():
    _r = sf.pymAf2a('-', 45, 13, 27.2)
    _v = sf.pymAf2a(np.array(['-', '-']), np.array([45, 45]), np.array([13, 13]), np.array([27.2, 27.2]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymAnp():
    _r = sf.pymAnp(0.5)
    _v = sf.pymAnp(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymAnpm():
    _r = sf.pymAnpm(0.5)
    _v = sf.pymAnpm(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymAtcc13():
    _r = sf.pymAtcc13(2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0, 2456165.5, 0.401182685)
    _v = sf.pymAtcc13(np.array([2.71, 2.71]), np.array([0.174, 0.174]), np.array([1e-5, 1e-5]), np.array([5e-6, 5e-6]), np.array([0.1, 0.1]), np.array([55.0, 55.0]), np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymAtci13():
    _r = sf.pymAtci13(2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0, 2456165.5, 0.401182685)
    _v = sf.pymAtci13(np.array([2.71, 2.71]), np.array([0.174, 0.174]), np.array([1e-5, 1e-5]), np.array([5e-6, 5e-6]), np.array([0.1, 0.1]), np.array([55.0, 55.0]), np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymAtco13():
    _r = sf.pymAtco13(2.71, 0.174, 1e-5, 5e-6, 0.1, 55.0, 2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856, 2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    _v = sf.pymAtco13(np.array([2.71, 2.71]), np.array([0.174, 0.174]), np.array([1e-5, 1e-5]), np.array([5e-6, 5e-6]), np.array([0.1, 0.1]), np.array([55.0, 55.0]), np.array([2456384.5, 2456384.5]), np.array([0.969254051, 0.969254051]), np.array([0.1550675, 0.1550675]), np.array([-0.527800806, -0.527800806]), np.array([-1.2345856, -1.2345856]), np.array([2738.0, 2738.0]), np.array([2.47230737e-7, 2.47230737e-7]), np.array([1.82640464e-6, 1.82640464e-6]), np.array([731.0, 731.0]), np.array([12.8, 12.8]), np.array([0.59, 0.59]), np.array([0.55, 0.55]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymAtic13():
    _r = sf.pymAtic13(2.710121572969038991, 0.1729371367218230438, 2456165.5, 0.401182685)
    _v = sf.pymAtic13(np.array([2.710121572969038991, 2.710121572969038991]), np.array([0.1729371367218230438, 0.1729371367218230438]), np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymAtio13():
    _r = sf.pymAtio13(2.710121572969038991, 0.1729371367218230438, 2456384.5, 0.969254051, 0.1550675, -0.527800806, -1.2345856, 2738.0, 2.47230737e-7, 1.82640464e-6, 731.0, 12.8, 0.59, 0.55)
    _v = sf.pymAtio13(np.array([2.710121572969038991, 2.710121572969038991]), np.array([0.1729371367218230438, 0.1729371367218230438]), np.array([2456384.5, 2456384.5]), np.array([0.969254051, 0.969254051]), np.array([0.1550675, 0.1550675]), np.array([-0.527800806, -0.527800806]), np.array([-1.2345856, -1.2345856]), np.array([2738.0, 2738.0]), np.array([2.47230737e-7, 2.47230737e-7]), np.array([1.82640464e-6, 1.82640464e-6]), np.array([731.0, 731.0]), np.array([12.8, 12.8]), np.array([0.59, 0.59]), np.array([0.55, 0.55]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymBp00():
    _r = sf.pymBp00(2400000.5, 50123.9999)
    _v = sf.pymBp00(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymBp06():
    _r = sf.pymBp06(2400000.5, 50123.9999)
    _v = sf.pymBp06(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2i00a():
    _r = sf.pymC2i00a(2400000.5, 53736.0)
    _v = sf.pymC2i00a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2i00b():
    _r = sf.pymC2i00b(2400000.5, 53736.0)
    _v = sf.pymC2i00b(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2i06J2a():
    _r = sf.pymC2i06J2a(2456165.5, 0.401182685)
    _v = sf.pymC2i06J2a(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2i06a():
    _r = sf.pymC2i06a(2400000.5, 53736.0)
    _v = sf.pymC2i06a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2ixy():
    _r = sf.pymC2ixy(2400000.5, 53736, 0.5791308486706011000e-3, 0.4020579816732961219e-4)
    _v = sf.pymC2ixy(np.array([2400000.5, 2400000.5]), np.array([53736, 53736]), np.array([0.5791308486706011000e-3, 0.5791308486706011000e-3]), np.array([0.4020579816732961219e-4, 0.4020579816732961219e-4]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2ixys():
    _r = sf.pymC2ixys(0.5791308486706011000e-3, 0.4020579816732961219e-4, -0.1220040848472271978e-7)
    _v = sf.pymC2ixys(np.array([0.5791308486706011000e-3, 0.5791308486706011000e-3]), np.array([0.4020579816732961219e-4, 0.4020579816732961219e-4]), np.array([-0.1220040848472271978e-7, -0.1220040848472271978e-7]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2t00a():
    _r = sf.pymC2t00a(2400000.5, 53736.0, 2400000.5, 53736.0, 2.55060238e-7, 1.860359247e-6)
    _v = sf.pymC2t00a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([2.55060238e-7, 2.55060238e-7]), np.array([1.860359247e-6, 1.860359247e-6]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2t00b():
    _r = sf.pymC2t00b(2400000.5, 53736.0, 2400000.5, 53736.0, 2.55060238e-7, 1.860359247e-6)
    _v = sf.pymC2t00b(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([2.55060238e-7, 2.55060238e-7]), np.array([1.860359247e-6, 1.860359247e-6]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2t06a():
    _r = sf.pymC2t06a(2400000.5, 53736.0, 2400000.5, 53736.0, 2.55060238e-7, 1.860359247e-6)
    _v = sf.pymC2t06a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([2.55060238e-7, 2.55060238e-7]), np.array([1.860359247e-6, 1.860359247e-6]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2tpe():
    _r = sf.pymC2tpe(2400000.5, 53736.0, 2400000.5, 53736.0, -0.9630909107115582393e-5, 0.4090789763356509900, 2.55060238e-7, 1.860359247e-6)
    _v = sf.pymC2tpe(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([-0.9630909107115582393e-5, -0.9630909107115582393e-5]), np.array([0.4090789763356509900, 0.4090789763356509900]), np.array([2.55060238e-7, 2.55060238e-7]), np.array([1.860359247e-6, 1.860359247e-6]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymC2txy():
    _r = sf.pymC2txy(2400000.5, 53736.0, 2400000.5, 53736.0, 0.5791308486706011000e-3, 0.4020579816732961219e-4, 2.55060238e-7, 1.860359247e-6)
    _v = sf.pymC2txy(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([0.5791308486706011000e-3, 0.5791308486706011000e-3]), np.array([0.4020579816732961219e-4, 0.4020579816732961219e-4]), np.array([2.55060238e-7, 2.55060238e-7]), np.array([1.860359247e-6, 1.860359247e-6]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymCal2jd():
    _r = sf.pymCal2jd(2003, 6, 1)
    _v = sf.pymCal2jd(np.array([2003, 2003]), np.array([6, 6]), np.array([1, 1]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymD2dtf():
    _r = sf.pymD2dtf("UTC", 5, 2400000.5, 49533.99999)
    _v = sf.pymD2dtf(np.array(["UTC", "UTC"]), np.array([5, 5]), np.array([2400000.5, 2400000.5]), np.array([49533.99999, 49533.99999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymD2tf():
    _r = sf.pymD2tf(4, -0.987654321)
    _v = sf.pymD2tf(np.array([4, 4]), np.array([-0.987654321, -0.987654321]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymDat():
    _r = sf.pymDat(2003, 6, 1, 0.0)
    _v = sf.pymDat(np.array([2003, 2003]), np.array([6, 6]), np.array([1, 1]), np.array([0.0, 0.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymDtdb():
    _r = sf.pymDtdb(2456165.5, 2456165.5, 0.5, 0.5, 0.5, 0.5)
    _v = sf.pymDtdb(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([0.5, 0.5]), np.array([0.5, 0.5]), np.array([0.5, 0.5]), np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymDtf2d():
    _r = sf.pymDtf2d("UTC", 1994, 6, 30, 23, 59, 60.13599)
    _v = sf.pymDtf2d(np.array(["UTC", "UTC"]), np.array([1994, 1994]), np.array([6, 6]), np.array([30, 30]), np.array([23, 23]), np.array([59, 59]), np.array([60.13599, 60.13599]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEceq06():
    _r = sf.pymEceq06(2456165.5, 0.401182685, 5.1, -0.9)
    _v = sf.pymEceq06(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]), np.array([5.1, 5.1]), np.array([-0.9, -0.9]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEcm06():
    _r = sf.pymEcm06(2456165.5, 0.401182685)
    _v = sf.pymEcm06(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEe00():
    _r = sf.pymEe00(2456165.5, 2456165.5, 0.5, 0.5)
    _v = sf.pymEe00(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([0.5, 0.5]), np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEe00a():
    _r = sf.pymEe00a(2456165.5, 2456165.5)
    _v = sf.pymEe00a(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEe00b():
    _r = sf.pymEe00b(2456165.5, 2456165.5)
    _v = sf.pymEe00b(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEe06a():
    _r = sf.pymEe06a(2456165.5, 2456165.5)
    _v = sf.pymEe06a(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEect00():
    _r = sf.pymEect00(2456165.5, 2456165.5)
    _v = sf.pymEect00(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEform():
    _r = sf.pymEform(1)
    _v = sf.pymEform(np.array([1, 1]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEo06J2a():
    _r = sf.pymEo06J2a(2456165.5, 0.401182685)
    _v = sf.pymEo06J2a(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEo06a():
    _r = sf.pymEo06a(2456165.5, 2456165.5)
    _v = sf.pymEo06a(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEpb():
    _r = sf.pymEpb(2456165.5, 2456165.5)
    _v = sf.pymEpb(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEpb2jd():
    _r = sf.pymEpb2jd(1957.3)
    _v = sf.pymEpb2jd(np.array([1957.3, 1957.3]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEpj():
    _r = sf.pymEpj(2456165.5, 2456165.5)
    _v = sf.pymEpj(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEpj2jd():
    _r = sf.pymEpj2jd(1996.8)
    _v = sf.pymEpj2jd(np.array([1996.8, 1996.8]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEpv00():
    _r = sf.pymEpv00(2400000.5, 53411.52501161)
    _v = sf.pymEpv00(np.array([2400000.5, 2400000.5]), np.array([53411.52501161, 53411.52501161]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEqec06():
    _r = sf.pymEqec06(1234.5, 2440000.5, 1.234, 0.987)
    _v = sf.pymEqec06(np.array([1234.5, 1234.5]), np.array([2440000.5, 2440000.5]), np.array([1.234, 1.234]), np.array([0.987, 0.987]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEqeq94():
    _r = sf.pymEqeq94(2456165.5, 2456165.5)
    _v = sf.pymEqeq94(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymEra00():
    _r = sf.pymEra00(2456165.5, 2456165.5)
    _v = sf.pymEra00(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFad03():
    _r = sf.pymFad03(0.5)
    _v = sf.pymFad03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFae03():
    _r = sf.pymFae03(0.5)
    _v = sf.pymFae03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFaf03():
    _r = sf.pymFaf03(0.5)
    _v = sf.pymFaf03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFaju03():
    _r = sf.pymFaju03(0.5)
    _v = sf.pymFaju03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFal03():
    _r = sf.pymFal03(0.5)
    _v = sf.pymFal03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFalp03():
    _r = sf.pymFalp03(0.5)
    _v = sf.pymFalp03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFama03():
    _r = sf.pymFama03(0.5)
    _v = sf.pymFama03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFame03():
    _r = sf.pymFame03(0.5)
    _v = sf.pymFame03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFane03():
    _r = sf.pymFane03(0.5)
    _v = sf.pymFane03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFaom03():
    _r = sf.pymFaom03(0.5)
    _v = sf.pymFaom03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFapa03():
    _r = sf.pymFapa03(0.5)
    _v = sf.pymFapa03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFasa03():
    _r = sf.pymFasa03(0.5)
    _v = sf.pymFasa03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFaur03():
    _r = sf.pymFaur03(0.5)
    _v = sf.pymFaur03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFave03():
    _r = sf.pymFave03(0.5)
    _v = sf.pymFave03(np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFk425():
    _r = sf.pymFk425(0.07626899753879587532, -1.137405378399605780, 0.1973749217849087460e-4, 0.5659714913272723189e-5, 0.134, 8.7)
    _v = sf.pymFk425(np.array([0.07626899753879587532, 0.07626899753879587532]), np.array([-1.137405378399605780, -1.137405378399605780]), np.array([0.1973749217849087460e-4, 0.1973749217849087460e-4]), np.array([0.5659714913272723189e-5, 0.5659714913272723189e-5]), np.array([0.134, 0.134]), np.array([8.7, 8.7]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFk45z():
    _r = sf.pymFk45z(0.01602284975382960982, -0.1164347929099906024, 1954.677617625256806)
    _v = sf.pymFk45z(np.array([0.01602284975382960982, 0.01602284975382960982]), np.array([-0.1164347929099906024, -0.1164347929099906024]), np.array([1954.677617625256806, 1954.677617625256806]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFk524():
    _r = sf.pymFk524(0.8723503576487275595, -0.7517076365138887672, 0.2019447755430472323e-4, 0.3541563940505160433e-5, 0.1559, 86.87)
    _v = sf.pymFk524(np.array([0.8723503576487275595, 0.8723503576487275595]), np.array([-0.7517076365138887672, -0.7517076365138887672]), np.array([0.2019447755430472323e-4, 0.2019447755430472323e-4]), np.array([0.3541563940505160433e-5, 0.3541563940505160433e-5]), np.array([0.1559, 0.1559]), np.array([86.87, 86.87]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFk52h():
    _r = sf.pymFk52h(1.76779433, -0.2917517103, -1.91851572e-7, -5.8468475e-6, 0.379210, -7.6)
    _v = sf.pymFk52h(np.array([1.76779433, 1.76779433]), np.array([-0.2917517103, -0.2917517103]), np.array([-1.91851572e-7, -1.91851572e-7]), np.array([-5.8468475e-6, -5.8468475e-6]), np.array([0.379210, 0.379210]), np.array([-7.6, -7.6]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFk54z():
    _r = sf.pymFk54z(0.02719026625066316119, -0.1115815170738754813, 1954.677308160316374)
    _v = sf.pymFk54z(np.array([0.02719026625066316119, 0.02719026625066316119]), np.array([-0.1115815170738754813, -0.1115815170738754813]), np.array([1954.677308160316374, 1954.677308160316374]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFk5hz():
    _r = sf.pymFk5hz(1.76779433, -0.2917517103, 2400000.5, 54479.0)
    _v = sf.pymFk5hz(np.array([1.76779433, 1.76779433]), np.array([-0.2917517103, -0.2917517103]), np.array([2400000.5, 2400000.5]), np.array([54479.0, 54479.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFw2m():
    _r = sf.pymFw2m(-0.2243387670997992368e-5, 0.4091014602391312982, -0.9501954178013015092e-3, 0.4091014316587367472)
    _v = sf.pymFw2m(np.array([-0.2243387670997992368e-5, -0.2243387670997992368e-5]), np.array([0.4091014602391312982, 0.4091014602391312982]), np.array([-0.9501954178013015092e-3, -0.9501954178013015092e-3]), np.array([0.4091014316587367472, 0.4091014316587367472]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymFw2xy():
    _r = sf.pymFw2xy(-0.2243387670997992368e-5, 0.4091014602391312982, -0.9501954178013015092e-3, 0.4091014316587367472)
    _v = sf.pymFw2xy(np.array([-0.2243387670997992368e-5, -0.2243387670997992368e-5]), np.array([0.4091014602391312982, 0.4091014602391312982]), np.array([-0.9501954178013015092e-3, -0.9501954178013015092e-3]), np.array([0.4091014316587367472, 0.4091014316587367472]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymG2icrs():
    _r = sf.pymG2icrs(5.5850536063818546461558105, -0.7853981633974483096156608)
    _v = sf.pymG2icrs(np.array([5.5850536063818546461558105, 5.5850536063818546461558105]), np.array([-0.7853981633974483096156608, -0.7853981633974483096156608]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymGd2gc():
    _r = sf.pymGd2gc(1, 2.0, 3.0, 4.0)
    _v = sf.pymGd2gc(np.array([1, 1]), np.array([2.0, 2.0]), np.array([3.0, 3.0]), np.array([4.0, 4.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymGd2gce():
    _r = sf.pymGd2gce(6378136.0, 0.0033528, 3.1, -0.5, 2500.0)
    _v = sf.pymGd2gce(np.array([6378136.0, 6378136.0]), np.array([0.0033528, 0.0033528]), np.array([3.1, 3.1]), np.array([-0.5, -0.5]), np.array([2500.0, 2500.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymGmst00():
    _r = sf.pymGmst00(2456165.5, 2456165.5, 2456165.5, 2456165.5)
    _v = sf.pymGmst00(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymGmst06():
    _r = sf.pymGmst06(2456165.5, 2456165.5, 2456165.5, 2456165.5)
    _v = sf.pymGmst06(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymGmst82():
    _r = sf.pymGmst82(2456165.5, 2456165.5)
    _v = sf.pymGmst82(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymGst00a():
    _r = sf.pymGst00a(2456165.5, 2456165.5, 2456165.5, 2456165.5)
    _v = sf.pymGst00a(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymGst00b():
    _r = sf.pymGst00b(2456165.5, 2456165.5)
    _v = sf.pymGst00b(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymGst06a():
    _r = sf.pymGst06a(2456165.5, 2456165.5, 2456165.5, 2456165.5)
    _v = sf.pymGst06a(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymGst94():
    _r = sf.pymGst94(2456165.5, 2456165.5)
    _v = sf.pymGst94(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymH2fk5():
    _r = sf.pymH2fk5(1.767794352, -0.2917512594, -2.76413026e-6, -5.92994449e-6, 0.379210, -7.6)
    _v = sf.pymH2fk5(np.array([1.767794352, 1.767794352]), np.array([-0.2917512594, -0.2917512594]), np.array([-2.76413026e-6, -2.76413026e-6]), np.array([-5.92994449e-6, -5.92994449e-6]), np.array([0.379210, 0.379210]), np.array([-7.6, -7.6]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymHd2ae():
    _r = sf.pymHd2ae(1.1, 1.2, 0.3)
    _v = sf.pymHd2ae(np.array([1.1, 1.1]), np.array([1.2, 1.2]), np.array([0.3, 0.3]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymHd2pa():
    _r = sf.pymHd2pa(1.1, 1.2, 0.3)
    _v = sf.pymHd2pa(np.array([1.1, 1.1]), np.array([1.2, 1.2]), np.array([0.3, 0.3]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymHfk5z():
    _r = sf.pymHfk5z(1.767794352, -0.2917512594, 2400000.5, 54479.0)
    _v = sf.pymHfk5z(np.array([1.767794352, 1.767794352]), np.array([-0.2917512594, -0.2917512594]), np.array([2400000.5, 2400000.5]), np.array([54479.0, 54479.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymIcrs2g():
    _r = sf.pymIcrs2g(5.9338074302227188048671087, -1.1784870613579944551540570)
    _v = sf.pymIcrs2g(np.array([5.9338074302227188048671087, 5.9338074302227188048671087]), np.array([-1.1784870613579944551540570, -1.1784870613579944551540570]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymJd2cal():
    _r = sf.pymJd2cal(2400000.5, 50123.9999)
    _v = sf.pymJd2cal(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymLteceq():
    _r = sf.pymLteceq(2500.0, 1.5, 0.6)
    _v = sf.pymLteceq(np.array([2500.0, 2500.0]), np.array([1.5, 1.5]), np.array([0.6, 0.6]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymLtecm():
    _r = sf.pymLtecm(-3000.0)
    _v = sf.pymLtecm(np.array([-3000.0, -3000.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymLteqec():
    _r = sf.pymLteqec(-1500.0, 1.234, 0.987)
    _v = sf.pymLteqec(np.array([-1500.0, -1500.0]), np.array([1.234, 1.234]), np.array([0.987, 0.987]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymLtp():
    _r = sf.pymLtp(1666.666)
    _v = sf.pymLtp(np.array([1666.666, 1666.666]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymLtpb():
    _r = sf.pymLtpb(1666.666)
    _v = sf.pymLtpb(np.array([1666.666, 1666.666]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymLtpecl():
    _r = sf.pymLtpecl(-1500.0)
    _v = sf.pymLtpecl(np.array([-1500.0, -1500.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymLtpequ():
    _r = sf.pymLtpequ(-2500.0)
    _v = sf.pymLtpequ(np.array([-2500.0, -2500.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymMoon98():
    _r = sf.pymMoon98(2400000.5, 43999.9)
    _v = sf.pymMoon98(np.array([2400000.5, 2400000.5]), np.array([43999.9, 43999.9]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNum00a():
    _r = sf.pymNum00a(2400000.5, 53736.0)
    _v = sf.pymNum00a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNum00b():
    _r = sf.pymNum00b(2400000.5, 53736)
    _v = sf.pymNum00b(np.array([2400000.5, 2400000.5]), np.array([53736, 53736]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNum06a():
    _r = sf.pymNum06a(2400000.5, 53736)
    _v = sf.pymNum06a(np.array([2400000.5, 2400000.5]), np.array([53736, 53736]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNumat():
    _r = sf.pymNumat(0.4090789763356509900, -0.9630909107115582393e-5, 0.4063239174001678826e-4)
    _v = sf.pymNumat(np.array([0.4090789763356509900, 0.4090789763356509900]), np.array([-0.9630909107115582393e-5, -0.9630909107115582393e-5]), np.array([0.4063239174001678826e-4, 0.4063239174001678826e-4]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNut00a():
    _r = sf.pymNut00a(2400000.5, 53736.0)
    _v = sf.pymNut00a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNut00aR26():
    _r = sf.pymNut00aR26(2456165.5, 0.401182685)
    _v = sf.pymNut00aR26(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNut00b():
    _r = sf.pymNut00b(2400000.5, 53736.0)
    _v = sf.pymNut00b(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNut06a():
    _r = sf.pymNut06a(2400000.5, 53736.0)
    _v = sf.pymNut06a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNut80():
    _r = sf.pymNut80(2400000.5, 53736.0)
    _v = sf.pymNut80(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymNutm80():
    _r = sf.pymNutm80(2400000.5, 53736.0)
    _v = sf.pymNutm80(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymObl06():
    _r = sf.pymObl06(2456165.5, 2456165.5)
    _v = sf.pymObl06(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymObl06J2():
    _r = sf.pymObl06J2(2456165.5, 0.401182685)
    _v = sf.pymObl06J2(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymObl80():
    _r = sf.pymObl80(2456165.5, 2456165.5)
    _v = sf.pymObl80(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymOppolzer():
    _r = sf.pymOppolzer(2456165.5, 0.401182685)
    _v = sf.pymOppolzer(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymP06J2():
    _r = sf.pymP06J2(2456165.5, 0.401182685)
    _v = sf.pymP06J2(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymP06e():
    _r = sf.pymP06e(2400000.5, 52541.0)
    _v = sf.pymP06e(np.array([2400000.5, 2400000.5]), np.array([52541.0, 52541.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPas():
    _r = sf.pymPas(0.5, 0.5, 0.5, 0.5)
    _v = sf.pymPas(np.array([0.5, 0.5]), np.array([0.5, 0.5]), np.array([0.5, 0.5]), np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPb06():
    _r = sf.pymPb06(2400000.5, 50123.9999)
    _v = sf.pymPb06(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPfw06():
    _r = sf.pymPfw06(2400000.5, 50123.9999)
    _v = sf.pymPfw06(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPfw06J2():
    _r = sf.pymPfw06J2(2456165.5, 0.401182685)
    _v = sf.pymPfw06J2(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPlan94():
    _r = sf.pymPlan94(2400000.5, -320000, 3)
    _v = sf.pymPlan94(np.array([2400000.5, 2400000.5]), np.array([-320000, -320000]), np.array([3, 3]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPmat00():
    _r = sf.pymPmat00(2400000.5, 50123.9999)
    _v = sf.pymPmat00(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPmat06():
    _r = sf.pymPmat06(2400000.5, 50123.9999)
    _v = sf.pymPmat06(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPmat76():
    _r = sf.pymPmat76(2400000.5, 50123.9999)
    _v = sf.pymPmat76(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPmsafe():
    _r = sf.pymPmsafe(1.234, 0.789, 1e-5, -2e-5, 1e-2, 10.0, 2400000.5, 48348.5625, 2400000.5, 51544.5)
    _v = sf.pymPmsafe(np.array([1.234, 1.234]), np.array([0.789, 0.789]), np.array([1e-5, 1e-5]), np.array([-2e-5, -2e-5]), np.array([1e-2, 1e-2]), np.array([10.0, 10.0]), np.array([2400000.5, 2400000.5]), np.array([48348.5625, 48348.5625]), np.array([2400000.5, 2400000.5]), np.array([51544.5, 51544.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPn00():
    _r = sf.pymPn00(2400000.5, 53736.0, -0.9632552291149335877e-5, 0.4063197106621141414e-4)
    _v = sf.pymPn00(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([-0.9632552291149335877e-5, -0.9632552291149335877e-5]), np.array([0.4063197106621141414e-4, 0.4063197106621141414e-4]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPn00a():
    _r = sf.pymPn00a(2400000.5, 53736.0)
    _v = sf.pymPn00a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPn00b():
    _r = sf.pymPn00b(2400000.5, 53736.0)
    _v = sf.pymPn00b(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPn06():
    _r = sf.pymPn06(2400000.5, 53736.0, -0.9632552291149335877e-5, 0.4063197106621141414e-4)
    _v = sf.pymPn06(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]), np.array([-0.9632552291149335877e-5, -0.9632552291149335877e-5]), np.array([0.4063197106621141414e-4, 0.4063197106621141414e-4]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPn06a():
    _r = sf.pymPn06a(2400000.5, 53736.0)
    _v = sf.pymPn06a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPnm00a():
    _r = sf.pymPnm00a(2400000.5, 50123.9999)
    _v = sf.pymPnm00a(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPnm00b():
    _r = sf.pymPnm00b(2400000.5, 50123.9999)
    _v = sf.pymPnm00b(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPnm06J2a():
    _r = sf.pymPnm06J2a(2456165.5, 0.401182685)
    _v = sf.pymPnm06J2a(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPnm06a():
    _r = sf.pymPnm06a(2400000.5, 50123.9999)
    _v = sf.pymPnm06a(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPnm80():
    _r = sf.pymPnm80(2400000.5, 50123.9999)
    _v = sf.pymPnm80(np.array([2400000.5, 2400000.5]), np.array([50123.9999, 50123.9999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPom00():
    _r = sf.pymPom00(2.55060238e-7, 1.860359247e-6, -0.1367174580728891460e-10)
    _v = sf.pymPom00(np.array([2.55060238e-7, 2.55060238e-7]), np.array([1.860359247e-6, 1.860359247e-6]), np.array([-0.1367174580728891460e-10, -0.1367174580728891460e-10]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPr00():
    _r = sf.pymPr00(2400000.5, 53736)
    _v = sf.pymPr00(np.array([2400000.5, 2400000.5]), np.array([53736, 53736]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPrec76():
    _r = sf.pymPrec76(2400000.5, 33282.0, 2400000.5, 51544.0)
    _v = sf.pymPrec76(np.array([2400000.5, 2400000.5]), np.array([33282.0, 33282.0]), np.array([2400000.5, 2400000.5]), np.array([51544.0, 51544.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymPvtob():
    _r = sf.pymPvtob(2.0, 0.5, 3000.0, 1e-6, -0.5e-6, 1e-8, 5.0)
    _v = sf.pymPvtob(np.array([2.0, 2.0]), np.array([0.5, 0.5]), np.array([3000.0, 3000.0]), np.array([1e-6, 1e-6]), np.array([-0.5e-6, -0.5e-6]), np.array([1e-8, 1e-8]), np.array([5.0, 5.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymRefco():
    _r = sf.pymRefco(800.0, 10.0, 0.9, 0.4)
    _v = sf.pymRefco(np.array([800.0, 800.0]), np.array([10.0, 10.0]), np.array([0.9, 0.9]), np.array([0.4, 0.4]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS00():
    _r = sf.pymS00(2456165.5, 2456165.5, 0.5, 0.5)
    _v = sf.pymS00(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([0.5, 0.5]), np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS00a():
    _r = sf.pymS00a(2456165.5, 2456165.5)
    _v = sf.pymS00a(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS00b():
    _r = sf.pymS00b(2456165.5, 2456165.5)
    _v = sf.pymS00b(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS06():
    _r = sf.pymS06(2456165.5, 2456165.5, 0.5, 0.5)
    _v = sf.pymS06(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]), np.array([0.5, 0.5]), np.array([0.5, 0.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS06J2():
    _r = sf.pymS06J2(2456165.5, 0.401182685, 0.0013122272, -2.92808623e-5)
    _v = sf.pymS06J2(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]), np.array([0.0013122272, 0.0013122272]), np.array([-2.92808623e-5, -2.92808623e-5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS06J2direct():
    _r = sf.pymS06J2direct(2456165.5, 0.401182685)
    _v = sf.pymS06J2direct(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS06a():
    _r = sf.pymS06a(2456165.5, 2456165.5)
    _v = sf.pymS06a(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS2c():
    _r = sf.pymS2c(3.0123, -0.999)
    _v = sf.pymS2c(np.array([3.0123, 3.0123]), np.array([-0.999, -0.999]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS2p():
    _r = sf.pymS2p(-3.21, 0.123, 0.456)
    _v = sf.pymS2p(np.array([-3.21, -3.21]), np.array([0.123, 0.123]), np.array([0.456, 0.456]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymS2pv():
    _r = sf.pymS2pv(-3.21, 0.123, 0.456, -7.8e-6, 9.01e-6, -1.23e-5)
    _v = sf.pymS2pv(np.array([-3.21, -3.21]), np.array([0.123, 0.123]), np.array([0.456, 0.456]), np.array([-7.8e-6, -7.8e-6]), np.array([9.01e-6, 9.01e-6]), np.array([-1.23e-5, -1.23e-5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymSeps():
    _r = sf.pymSeps(0.1, 0.2, 0.3, 0.4)
    _v = sf.pymSeps(np.array([0.1, 0.1]), np.array([0.2, 0.2]), np.array([0.3, 0.3]), np.array([0.4, 0.4]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymSp00():
    _r = sf.pymSp00(2456165.5, 2456165.5)
    _v = sf.pymSp00(np.array([2456165.5, 2456165.5]), np.array([2456165.5, 2456165.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymStarpm():
    _r = sf.pymStarpm(0.01686756, -1.093989828, -1.78323516e-5, 2.336024047e-6, 0.74723, -21.6, 2400000.5, 50083.0, 2400000.5, 53736.0)
    _v = sf.pymStarpm(np.array([0.01686756, 0.01686756]), np.array([-1.093989828, -1.093989828]), np.array([-1.78323516e-5, -1.78323516e-5]), np.array([2.336024047e-6, 2.336024047e-6]), np.array([0.74723, 0.74723]), np.array([-21.6, -21.6]), np.array([2400000.5, 2400000.5]), np.array([50083.0, 50083.0]), np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymStarpv():
    _r = sf.pymStarpv(0.01686756, -1.093989828, -1.78323516e-5, 2.336024047e-6, 0.74723, -21.6)
    _v = sf.pymStarpv(np.array([0.01686756, 0.01686756]), np.array([-1.093989828, -1.093989828]), np.array([-1.78323516e-5, -1.78323516e-5]), np.array([2.336024047e-6, 2.336024047e-6]), np.array([0.74723, 0.74723]), np.array([-21.6, -21.6]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTaitt():
    _r = sf.pymTaitt(2453750.5, 0.892482639)
    _v = sf.pymTaitt(np.array([2453750.5, 2453750.5]), np.array([0.892482639, 0.892482639]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTaiut1():
    _r = sf.pymTaiut1(2453750.5, 0.892482639, -32.6659)
    _v = sf.pymTaiut1(np.array([2453750.5, 2453750.5]), np.array([0.892482639, 0.892482639]), np.array([-32.6659, -32.6659]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTaiutc():
    _r = sf.pymTaiutc(2453750.5, 0.892482639)
    _v = sf.pymTaiutc(np.array([2453750.5, 2453750.5]), np.array([0.892482639, 0.892482639]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTcbtdb():
    _r = sf.pymTcbtdb(2453750.5, 0.893019599)
    _v = sf.pymTcbtdb(np.array([2453750.5, 2453750.5]), np.array([0.893019599, 0.893019599]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTcgtt():
    _r = sf.pymTcgtt(2453750.5, 0.892862531)
    _v = sf.pymTcgtt(np.array([2453750.5, 2453750.5]), np.array([0.892862531, 0.892862531]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTdbtcb():
    _r = sf.pymTdbtcb(2453750.5, 0.892855137)
    _v = sf.pymTdbtcb(np.array([2453750.5, 2453750.5]), np.array([0.892855137, 0.892855137]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTdbtt():
    _r = sf.pymTdbtt(2453750.5, 0.892855137, -0.000201)
    _v = sf.pymTdbtt(np.array([2453750.5, 2453750.5]), np.array([0.892855137, 0.892855137]), np.array([-0.000201, -0.000201]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTf2a():
    _r = sf.pymTf2a('+', 4, 58, 20.2)
    _v = sf.pymTf2a(np.array(['+', '+']), np.array([4, 4]), np.array([58, 58]), np.array([20.2, 20.2]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTf2d():
    _r = sf.pymTf2d(' ', 23, 55, 10.9)
    _v = sf.pymTf2d(np.array([' ', ' ']), np.array([23, 23]), np.array([55, 55]), np.array([10.9, 10.9]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTpors():
    _r = sf.pymTpors(-0.03, 0.07, 1.3, 1.5)
    _v = sf.pymTpors(np.array([-0.03, -0.03]), np.array([0.07, 0.07]), np.array([1.3, 1.3]), np.array([1.5, 1.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTpsts():
    _r = sf.pymTpsts(-0.03, 0.07, 2.3, 1.5)
    _v = sf.pymTpsts(np.array([-0.03, -0.03]), np.array([0.07, 0.07]), np.array([2.3, 2.3]), np.array([1.5, 1.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTpxes():
    _r = sf.pymTpxes(1.3, 1.55, 2.3, 1.5)
    _v = sf.pymTpxes(np.array([1.3, 1.3]), np.array([1.55, 1.55]), np.array([2.3, 2.3]), np.array([1.5, 1.5]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTttai():
    _r = sf.pymTttai(2453750.5, 0.892482639)
    _v = sf.pymTttai(np.array([2453750.5, 2453750.5]), np.array([0.892482639, 0.892482639]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTttcg():
    _r = sf.pymTttcg(2453750.5, 0.892482639)
    _v = sf.pymTttcg(np.array([2453750.5, 2453750.5]), np.array([0.892482639, 0.892482639]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTttdb():
    _r = sf.pymTttdb(2453750.5, 0.892855139, -0.000201)
    _v = sf.pymTttdb(np.array([2453750.5, 2453750.5]), np.array([0.892855139, 0.892855139]), np.array([-0.000201, -0.000201]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymTtut1():
    _r = sf.pymTtut1(2453750.5, 0.892855139, 64.8499)
    _v = sf.pymTtut1(np.array([2453750.5, 2453750.5]), np.array([0.892855139, 0.892855139]), np.array([64.8499, 64.8499]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymUt1tai():
    _r = sf.pymUt1tai(2453750.5, 0.892104561, -32.6659)
    _v = sf.pymUt1tai(np.array([2453750.5, 2453750.5]), np.array([0.892104561, 0.892104561]), np.array([-32.6659, -32.6659]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymUt1tt():
    _r = sf.pymUt1tt(2453750.5, 0.892104561, 64.8499)
    _v = sf.pymUt1tt(np.array([2453750.5, 2453750.5]), np.array([0.892104561, 0.892104561]), np.array([64.8499, 64.8499]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymUt1utc():
    _r = sf.pymUt1utc(2453750.5, 0.892104561, 0.3341)
    _v = sf.pymUt1utc(np.array([2453750.5, 2453750.5]), np.array([0.892104561, 0.892104561]), np.array([0.3341, 0.3341]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymUtctai():
    _r = sf.pymUtctai(2453750.5, 0.892100694)
    _v = sf.pymUtctai(np.array([2453750.5, 2453750.5]), np.array([0.892100694, 0.892100694]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymUtcut1():
    _r = sf.pymUtcut1(2453750.5, 0.892100694, 0.3341)
    _v = sf.pymUtcut1(np.array([2453750.5, 2453750.5]), np.array([0.892100694, 0.892100694]), np.array([0.3341, 0.3341]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymXy06():
    _r = sf.pymXy06(2400000.5, 53736.0)
    _v = sf.pymXy06(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymXy06J2():
    _r = sf.pymXy06J2(2456165.5, 0.401182685)
    _v = sf.pymXy06J2(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymXys00a():
    _r = sf.pymXys00a(2400000.5, 53736.0)
    _v = sf.pymXys00a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymXys00b():
    _r = sf.pymXys00b(2400000.5, 53736.0)
    _v = sf.pymXys00b(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymXys06J2a():
    _r = sf.pymXys06J2a(2456165.5, 0.401182685)
    _v = sf.pymXys06J2a(np.array([2456165.5, 2456165.5]), np.array([0.401182685, 0.401182685]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

def test_vec_pymXys06a():
    _r = sf.pymXys06a(2400000.5, 53736.0)
    _v = sf.pymXys06a(np.array([2400000.5, 2400000.5]), np.array([53736.0, 53736.0]))
    _a = []
    for _x in _v if isinstance(_v, (tuple, list)) else [_v]:
        _a.append(_x)
    _s = []
    for _x in _r if isinstance(_r, (tuple, list)) else [_r]:
        _s.append(_x)
    assert len(_a) == len(_s), (name, len(_a), len(_s))
    for _av, _sv in zip(_a, _s):
        _av = np.asarray(_av)
        assert _av.shape[0] == 2, (name, _av.shape)
        _af = _flat(_av[0]); _sf = _flat(_sv)
        assert len(_af) == len(_sf), (name, _af, _sf)
        for _x, _y in zip(_af, _sf):
            assert abs(float(_x) - float(_y)) <= 1e-11, (name, _x, _y)

