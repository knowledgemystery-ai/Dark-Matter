"""Synthetic CLASS-format full audit() regression, EOS off, no native solver."""
import ast
import json
from pathlib import Path
import re
import sys
import tempfile
import unittest
import warnings

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

SOURCE = 'finite_cooling_pair_split_tracer_reference.py'
PREFIX = 'finite_cooling_pairmix_tracer_ratio5_s14'
TAGS = (PREFIX+'_sync', PREFIX+'_split_sync', 'finite_cooling_tracer_ratio5_s14_sync')
MESSAGE = 'nonfinite derived split-tracer transfer diagnostic'


def load(path):
    names = {'split_background', 'transfer', 'audit'}
    nodes = [n for n in ast.parse(path.read_text()).body
             if isinstance(n, ast.FunctionDef) and n.name in names]
    ns = dict(np=np, re=re, CubicSpline=CubicSpline, PchipInterpolator=PchipInterpolator,
              ONE=TAGS[0], TWO=TAGS[1], PROMPT=TAGS[2])
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), 'exec'), ns)
    return ns['audit']


def cases():
    m = np.finfo(float).max
    adverse = [('joined_positive', (1e308,-1e308,-1e308,-1e308), None),
               ('joined_negative', (-1e308,1e308,1e308,1e308), None),
               ('prompt_positive', (1e308,1e308,1e308,-1e308), None),
               ('prompt_negative', (-1e308,-1e308,-1e308,1e308), None),
               ('later_epoch', (1e308,-1e308,-1e308,-1e308), 3),
               ('both', (1e308,-1e308,-1e308,1e308), None),
               ('near_limit', (m,-m,-m,-m), None)]
    for name, vals, epoch in adverse:
        yield name, vals, (1.,1.), False, epoch, False
    for name, vals, weights, variable in [
        ('boundary_safe',(8e307,-8e307,-8e307,-8e307),(1.,1.),False),
        ('max_same_sign',(m,m,m,m),(1.,1.),False),
        ('signed_cancel',(0.,1e308,-1e308,1e308),(1.,1.),False),
        ('ordinary',(.9,.8,.6,.7),(2.,1.),True),
        ('tiny',(1e-200,2e-200,-1e-200,0.),(1.,1.),False),
        ('zeros',(0.,0.,0.,0.),(1.,1.),False),
        ('negative_finite',(-.9,-.8,-.6,-.7),(1.,3.),True)]:
        yield name, vals, weights, variable, None, True
    rng = np.random.default_rng(20261202)
    for i in range(12):
        yield f'random_{i}', tuple(rng.uniform(-2.,2.,4)), tuple(rng.uniform(.01,10.,2)), True, None, True


def fixture(root, vals, weights, variable, bad_epoch):
    dirs = [root/x for x in ('joined','split','prompt')]
    for p in dirs: p.mkdir()
    psd = [root/'joined.dat', root/'prompt.dat', dirs[1]/'finite_pair_only_ratio5_s14.dat']
    q = np.array([.01,.1,1.,2.]); f = np.array([4.,2.,1.,.5])
    for p, m in zip(psd, (4.,3.,1.)): np.savetxt(p, np.c_[q,m*f])
    (dirs[1]/(TAGS[1]+'_00_background.dat')).write_text(
        f'# 1:z 2:(.)rho_ncdm[0] 3:(.)rho_ncdm[1]\n20 {weights[0]} {weights[1]}\n0 {weights[0]} {weights[1]}\n')
    for i,z in enumerate((0,5,20),1):
        v = vals if bad_epoch is None or i == bad_epoch else (.9,.8,.6,.7)
        for folder, tag, ratios in zip(dirs, TAGS, ([v[0]],list(v[1:3]),[v[3]])):
            labels = ' '.join(f'{n+3}:d_ncdm[{n}]' for n in range(len(ratios)))
            lines = [f'# CLASS transfer redshift z={z}', f'# 1:k (h/Mpc) 2:d_cdm {labels}']
            grid = ((.015,1.),(.1,.95),(1.,.9),(10.,.85)) if variable else ((.015,1.),(10.,1.))
            for k,factor in grid:
                lines.append(' '.join(map(str,[k,-1.]+[-x*factor for x in ratios])))
            (folder/f'{tag}_00_z{i}_tk.dat').write_text('\n'.join(lines)+'\n')
    return (*dirs,*psd[:2])


class DerivedTransfer(unittest.TestCase):
    def test_contract(self):
        audit = load(Path(__file__).with_name(SOURCE))
        for name,vals,weights,variable,epoch,valid in cases():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as t, warnings.catch_warnings():
                args = fixture(Path(t),vals,weights,variable,epoch)
                warnings.simplefilter('error')
                if valid:
                    result = audit(*args)
                    self.assertEqual(len(result['rows']),3)
                    json.dumps(result,allow_nan=False)
                else:
                    with self.assertRaisesRegex(ValueError,MESSAGE): audit(*args)


def differential(old_path,new_path):
    old,new = load(old_path),load(new_path)
    counts = dict(adverse=0,exact_valid=0)
    for name,vals,weights,variable,epoch,valid in cases():
        with tempfile.TemporaryDirectory() as t, warnings.catch_warnings(record=True) as ws:
            args = fixture(Path(t),vals,weights,variable,epoch)
            warnings.simplefilter('always')
            previous = old(*args)
            if valid:
                a = json.dumps(previous,sort_keys=True,allow_nan=False)
                b = json.dumps(new(*args),sort_keys=True,allow_nan=False)
                if a != b: raise AssertionError(name+' changed finite report')
                counts['exact_valid'] += 1
            else:
                try: json.dumps(previous,allow_nan=False)
                except ValueError: pass
                else: raise AssertionError(name+' did not reproduce nonfinite old report')
                if not ws: raise AssertionError(name+' missing old warning')
                with warnings.catch_warnings():
                    warnings.simplefilter('error')
                    try: new(*args)
                    except ValueError as exc:
                        if str(exc) != MESSAGE: raise
                    else: raise AssertionError(name+' accepted')
                counts['adverse'] += 1
    print(json.dumps(counts,sort_keys=True))


if __name__ == '__main__':
    if len(sys.argv)==3: differential(Path(sys.argv[1]),Path(sys.argv[2]))
    else: unittest.main()
