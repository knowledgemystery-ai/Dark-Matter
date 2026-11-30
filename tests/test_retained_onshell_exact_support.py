import ast, os
from pathlib import Path
from decimal import Decimal as D, localcontext
from fractions import Fraction
import numpy as np
import pytest
M,m,mp=.1,.02,86e-9
# Execute only the exact source functions under test; no external solver import.
ns={'np':np,'M':M,'m':m,'mp':mp,'Fraction':Fraction}
source=Path(os.environ.get('SUPPORT_SOURCE', str(Path(__file__).resolve().parents[1]/'kinetics'/'retained_onshell_support_audit_reference.py')))
node=ast.parse(source.read_text())
sub=ast.Module(body=[x for x in node.body if isinstance(x,ast.FunctionDef) and x.name in ('minimum_incident','pair_mask','_positive_float')],type_ignores=[])
exec(compile(sub,str(source),'exec'),ns)
pair_mask=ns['pair_mask']; minimum_incident=ns['minimum_incident']

def exact_mask(edges):
    with localcontext() as ctx:
        ctx.prec=90
        parent,v,u=map(D.from_float,(M,m,mp))
        C=(parent**2-v*v-u*u)/2
        e=[D.from_float(float(t)) for t in edges]
        E=lambda p,m:(p*p+m*m).sqrt()
        out=[]
        for a,b in zip(e,e[1:]):
            row=[]
            for c,d in zip(e,e[1:]):
                hi=E(b,u)*E(d,v)+b*d
                if a*v>d*u: lo=E(a,u)*E(d,v)-a*d
                elif c*u>b*v: lo=E(b,u)*E(c,v)-b*c
                else:lo=u*v
                row.append(lo<C<hi)
            out.append(row)
        return np.asarray(out)

@pytest.mark.parametrize('cap_hex',['0x1.89374bc6a6869p-5','0x1.89374bc6a686ap-5','0x1.89374bc6a686bp-5','0x1.89374bc6a686cp-5','0x1.89374bc6a686dp-5','0x1.89374bc6a686ep-5'])
def test_grazing_upper_support(cap_hex):
    e=np.array([0.,float.fromhex(cap_hex)])
    assert np.array_equal(pair_mask(e),exact_mask(e))

@pytest.mark.parametrize('u,v,cap_hex',[(mp,m,'0x1.b40be82f9f2e6p+15'),(m,mp,'0x1.eb851eb850288p-3'),(mp,m,'0x1.b40be82f9f2e7p+15'),(m,mp,'0x1.eb851eb850289p-3')])
def test_rest_floor(u,v,cap_hex):
    p=float.fromhex(cap_hex)
    with localcontext() as ctx:
        ctx.prec=90
        a,b,c,d=map(D.from_float,(M,u,v,p)); C=(a*a-b*b-c*c)/2
        root=(C*C-(b*c)**2).sqrt(); E=(c*c+d*d).sqrt()
        expected=float(max(D(0),(root-b*d)*(root+b*d)/(C*d+E*root)))
    actual=minimum_incident(u,v,p)
    assert actual==0. if expected==0. else abs(actual/expected-1)<3e-15

@pytest.mark.parametrize('cap',[.02183204154859071,.04366408309718142,.048515647885757136,.1746563323887257,.3493126647774514,100.])
def test_multi_cell_geometry(cap):
    e=np.r_[0.,np.geomspace(cap*1e-7,cap,28)]
    assert np.array_equal(pair_mask(e),exact_mask(e))

@pytest.mark.parametrize('e',[[0,0],[1,0],[-1,1],[0,float('nan')],[0,float('inf')],[0],[[0,1]]])
def test_bad_edges(e):
    with pytest.raises(ValueError):pair_mask(e)

@pytest.mark.parametrize('u,v,p',[(0,m,1),(mp,-m,1),(mp,m,-1),(mp,m,float('nan')),(M,m,1)])
def test_bad_floor(u,v,p):
    with pytest.raises(ValueError):minimum_incident(u,v,p)
