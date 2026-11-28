"""Six-band within-aperture contrast from independently observed gross F and B."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from early_pole_native_cold_lowest_exact_aperture import Q, contract, merge, read
from early_pole_native_d8_full_held_corridor import CUTS, run as upper
from early_pole_native_d8_lowest_weighted_run import bind, context, panel
from early_pole_native_lowest_d2d4_coefficient_boxes import run as lower24
from early_pole_native_lowest_d8_coefficient_boxes import run as lower8
from early_pole_native_six_band_normalized_order import OLD_LOCAL, OLD_ORDER, LOW24, LOW8, pin, recover
from early_pole_native_six_band_constant_corridors import FULL

TRIAL=F(103,100)
NORM='c5b0a1694bf2f1cd4e70b19274e37330c4bbf076f763a8a2bae59a3c42b05ded'


def observed(a,b,j,col):
    pairs=[sorted((F(t[j][col]),F(u[j][col]))) for t,u in zip(a,b,strict=True)]
    out=tuple(map(sum,zip(*pairs,strict=True)))
    if not 0<out[0]<=out[1]: raise ArithmeticError('Positive original gross source required')
    return out


def within(older,newer,j,trial=TRIAL):
    old_tot=[sum(row[1][i] for row in older) for i in (0,1)]
    new_tot=[sum(row[1][i] for row in newer) for i in (0,1)]
    caps=[]; residual=[]
    for a,b in zip(older,newer,strict=True):
        Foh=a[0][1]/old_tot[0]; Bol=a[1][0]/old_tot[1]
        Fnl=b[0][0]/new_tot[1]; Bnh=b[1][1]/new_tot[0]
        cap=(Fnl+Bol)/(Foh+Bnh)
        p=trial*Foh-Bol; q=Fnl-trial*Bnh
        if not 0<p<q or trial>=cap:
            raise ArithmeticError('Trial not sufficient or signed gain not robust in an exact band')
        caps.append(cap);residual.append(p/q)
    i=caps.index(min(caps));r=max(residual)
    return dict(moment=j,relative_max_min_strict_upper_exact=str(caps[i]),relative_max_min_strict_upper=float(caps[i]),
                limiting_band_index=i,cap_by_band_exact=list(map(str,caps)),
                at_trial_max_old_over_new_gain_exact=str(r),
                at_trial_older_loss_if_newer_nonpositive_lower_bound=float(1-r))


def run(lo24,lo8,old_local,old_order,whole,normalized,patches,number,signed,
        low_plan,low_past,low_canary_dir,low_canary_receipt,low_raw,low_accepted,**args):
    x24=pin(lo24,LOW24); x8=pin(lo8,LOW8); L=pin(old_local,OLD_LOCAL)
    pin(old_order,OLD_ORDER); fl=pin(whole,FULL); N=pin(normalized,NORM)
    if lower24(args['root'],patches,number,signed)!=x24 or lower8(
            args['below'],low_plan,low_past,low_canary_dir,low_canary_receipt,low_raw,low_accepted)!=x8:
        raise ArithmeticError('Both exact lowest aperture weighted receipts must reclose from original arrays')
    n=F(L['nominal_occupation'])
    p,_=bind(args['below'],low_plan,low_past,low_canary_dir,low_canary_receipt)
    def arrays8(m):
        C=context(args['below'],p,m)
        return [panel(args['below'],m,low_raw/f'mesh{m}',j,C,False)[0] for j in p['panel_ids']]
    def arrays24(k,m,t):
        patch,orig,_,c,nn=contract(args['root'],patches,k,m)
        if F(nn)!=n: raise ArithmeticError('Original low occupation changed')
        o=Path(t)/f'{k}-{m}.jsonl'
        merge(orig,patch,c,o)
        return [r['coeff'] for r in read(o)
                if Q[0]<=r['bounds'][0]<r['bounds'][1]<=Q[1]]
    with TemporaryDirectory() as t:
        a={k:[arrays24(k,m,t) for m in (1,2)] for k in (2,4)}
    a[8]=[arrays8(1),arrays8(2)]
    by={}
    def sink(parts,nn):
        if nn!=n: raise ArithmeticError('Original upper occupation changed')
        by.update(parts)
    if json.loads(json.dumps(upper(**args,coefficient_sink=sink),allow_nan=False))!=fl:
        raise ArithmeticError('Same independently admitted upper weighted inputs required')
    data={}
    for k,nm,new,old in zip((2,4,8),(1,3,3),[*x24['charts'],x8],L['chart_band_boxes'],strict=True):
        if not k==new['level']==old['level']: raise ArithmeticError('Chart identity changed')
        for j in range(nm):
            upper_obs=[r for r in old['observations'] if r['moment']==j]
            B=[tuple(map(F,new['bands'][j]['inverse_exact'])),*[recover(r,n)[0] for r in upper_obs]]
            D=[tuple(map(F,new['bands'][j]['slope_exact'])),*[recover(r,n)[1] for r in upper_obs]]
            meshes=[tuple(a[k]),*[(u,v) for _,u,v in by[k]]]
            v=[]
            for (u,w), bb,dd in zip(meshes,B,D,strict=True):
                if observed(u,w,j,1)!=bb or observed(u,w,j,2)!=dd:
                    raise ArithmeticError('Original B,D extrema do not match independent exact recovery')
                for m1,m2 in zip(u,w,strict=True):
                    for z in (m1[j],m2[j]):
                        if min(z)<=0 or abs((z[1]+z[2])/z[0]-1.)>7e-13:
                            raise ArithmeticError('Gross weighted original affine coefficients did not close')
                v.append((observed(u,w,j,0),bb))
            data[k,j]=v
    rr=[]
    es=[Q[0],*CUTS]
    for x,y,js in ((2,4,(0,)),(4,8,(0,1,2))):
        for j in js:
            r=within(data[x,j],data[y,j],j)
            known=next(z for z in N['orderings'] if (z['older'],z['newer'],z['moment'])==(x,y,j))
            i=r['limiting_band_index']; r['limiting_band']=es[i:i+2]
            if r['limiting_band']!=known['limiting_band']:
                raise ArithmeticError('New limiting condition needs independent inspection')
            rr.append(dict(older=x,newer=y,**r))
    return dict(scope='Conditional observed gross bounds for shared nonnegative profile varying within each band by finite max/min; not the maximal admissible variation or physical distribution.',
                q_band_edges=es,test_ratio=str(TRIAL),verified=rr,normalized_constant_reference_sha256=NORM)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('lo24','lo8','old_local','old_order','whole','normalized','patches','number','signed',
              'low_plan','low_past','low_canary_dir','low_canary_receipt','low_raw','low_accepted',
              'root','below','highroot','middle','middle_core','eight','high','canary','reference','prior_affine'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
