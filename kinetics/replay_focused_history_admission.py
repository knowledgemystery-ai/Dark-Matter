"""Isolated replay: pinned history and helpers, synthetic CLASS-format tables."""
import json, re, sys, tempfile, warnings
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator

LABELS={'joined_on_l36':'on','joined_off_l36':'off'}
def fields(path):
    """Parse the producer's single-assignment INI without silent key overwrites."""
    result={}
    for lineno,line in enumerate(path.read_text().splitlines(),1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        key,separator,value=line.partition("=")
        key=key.strip()
        if not separator or not key:
            raise ValueError(f"{path}: invalid INI assignment on line {lineno}")
        if key in result:
            raise ValueError(f"{path}: duplicate INI key {key!r} on line {lineno}")
        result[key]=value.strip()
    return result

def indices(p,match):
    with p.open() as f:
        l=next(x for x in f if x.startswith("#") and match in x)
    return {k:int(i)-1 for i,k in re.findall(r"(\d+):(\S+)",l)}

def match(native,a,b,only):
    A,B=[fields(native/(LABELS[q]+".ini")) for q in (a,b)]
    if set(A)!=set(B) or {k for k in A if A[k]!=B[k]}!={"root",only}:
        raise ValueError(f"focused tracer INI pair {a}/{b}: expected only root and {only} to differ")

def load(path):
    ns=globals().copy()
    exec(compile(Path(path).read_text(),str(path),'exec'),ns)
    return ns['history']

def fixture(p,mutation):
    klist=[2.6944,6.736]
    lines=[f'Mode k={k}: switch on ncdm fluid approximation at tau=10' for k in klist]
    if mutation=='duplicate_switch': lines.append(lines[0])
    if mutation=='missing_switch': lines=lines[1:]
    if mutation=='negative_switch': lines[0]=lines[0].replace('tau=10','tau=-10')
    if mutation=='zero_switch': lines[0]=lines[0].replace('tau=10','tau=0')
    if mutation=='overflow_switch': lines[0]=lines[0].replace('tau=10','tau=1e999')
    (p/'on.log').write_text('\n'.join(lines)+'\n')
    for n in ('on','off'):
        (p/f'{n}.ini').write_text(f'root = {n}\nncdm_fluid_approximation = {2 if n=="on" else 3}\nl_max_ncdm = 36\n')
        for i,k in enumerate(klist):
            t=np.geomspace(1,1000,81)
            a=np.geomspace(.001,.1,81)
            c=-1.-np.log(t)/10
            d=.8*c
            if mutation=='z20_endpoint_roundoff':
                t=np.geomspace(1,900,81); a=np.geomspace(.001,1/21,81)
                c=-1.-np.log(t)/10; d=.8*c
            cs=np.full_like(t,.02)
            X=np.column_stack((t,a,c,d,cs)); header=k
            if i==0 and n=='off':
                if mutation=='wrong_k': header=3.
                if mutation=='nan_k': header='nan'
                if mutation=='missing_k': header=None
                if mutation=='short_tail': X=X[:-3]
                if mutation=='late_start': X=X[30:]
                if mutation=='z20_above': X[:,1]*=.4
                if mutation=='z20_below': X[:,1]*=100
                if mutation=='nonmonotone_scale': X[20,1]=X[10,1]
                if mutation=='zero_scale': X[2,1]=0.
                if mutation=='negative_scale': X[2,1]=-1.
                if mutation=='negative_time': X[0,0]=-1.
                if mutation=='zero_time': X[0,0]=0.
                if mutation=='nan_delta': X[20,3]=np.nan
                if mutation=='inf_cs': X[20,4]=np.inf
                if mutation=='inf_scale': X[20,1]=np.inf
                if mutation=='positive_cdm': X[20,2]=1.
                if mutation=='zero_cdm': X[20,2]=0.
                if mutation=='ratio_overflow': X[20,2]=-1e-308; X[20,3]=1e308
                if mutation=='pressure_overflow': X[20,3]=1e200; X[20,4]=1e200
                if mutation=='preswitch_defect': X[:,3]*=1.001
                if mutation=='conflicting_duplicate': row=X[10].copy();row[3]*=2;X=np.insert(X,11,row,axis=0)
                if mutation=='exact_duplicate': X=np.insert(X,11,X[10],axis=0)
                if mutation=='reverse_input': X=X[::-1]
                if mutation=='one_row': X=X[:1]
                if mutation=='early_z20': X[:,1]=np.geomspace(.04,1.,81)
                if mutation=='unequal_grid': X=X[np.r_[0:81:2]]
            if i==0 and n=='on':
                if mutation=='z20_time_outside_on': X=X[:80]
                if mutation=='late_on_start': X=X[10:]
                if mutation=='early_z20': X=X[10:]
            # Place z20 above the on time range while all switch probes remain bracketed.
            if mutation=='z20_time_outside_on' and i==0 and n=='off': X[:,1]=np.geomspace(.001,.048,81)
            f=p/f'{n}_00_perturbations_k{i}_s.dat'
            with f.open('w') as stream:
                stream.write((f'# k = {header}' if header is not None else '# mode missing')+'\n')
                stream.write('# 1:tau 2:a 3:delta_cdm 4:delta_ncdm[0] 5:cs2_ncdm[0]\n')
                np.savetxt(stream,X,fmt='%.17g')

def run(fn,case):
    with tempfile.TemporaryDirectory() as td:
        p=Path(td);fixture(p,case)
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter('always')
            try:
                result=fn(p)
                try: json.dumps(result,allow_nan=False); outcome='finite'
                except ValueError: outcome='nonfinite'
                return {'outcome':outcome,'result':result if outcome=='finite' else None,'warnings':[str(w.message) for w in ws]}
            except Exception as e:
                return {'outcome':type(e).__name__,'message':str(e).replace(str(p),'<fixture>'),'warnings':[str(w.message) for w in ws]}

if __name__=='__main__':
    old,new=map(load,sys.argv[1:3])
    adverse=['duplicate_switch','missing_switch','negative_switch','zero_switch','overflow_switch','wrong_k','nan_k','missing_k','short_tail','late_start','z20_above','z20_below','nonmonotone_scale','zero_scale','negative_scale','negative_time','zero_time','nan_delta','inf_cs','inf_scale','positive_cdm','zero_cdm','ratio_overflow','pressure_overflow','preswitch_defect','conflicting_duplicate','one_row','early_z20','z20_time_outside_on']
    valid=['baseline','exact_duplicate','reverse_input','unequal_grid','late_on_start','z20_endpoint_roundoff']
    rows=[]
    for case in adverse+valid:
        a,b=run(old,case),run(new,case)
        rows.append({'case':case,'expected':'reject' if case in adverse else 'exact','old':a,'new':b,'exact':a['result']==b['result'] if a.get('result') is not None and b.get('result') is not None else False})
    summary={'optimized':not __debug__,'adverse':len(adverse),'old_finite':sum(r['old']['outcome']=='finite' for r in rows if r['expected']=='reject'),'new_valueerror':sum(r['new']['outcome']=='ValueError' for r in rows if r['expected']=='reject'),'valid':len(valid),'valid_exact':sum(r['exact'] for r in rows if r['expected']=='exact')}
    print(json.dumps({'summary':summary,'rows':rows},allow_nan=False,indent=2))
