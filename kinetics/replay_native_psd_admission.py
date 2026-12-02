"""Synthetic PSD/nonmetric admission replay against exact before/after modules.
Dependency excerpts as documented; no native CLASS input or physical validation.
Run in both normal and optimized Python with original.py and candidate.py.
"""
import hashlib, json, sys, tempfile, warnings
from pathlib import Path
import numpy as np
import scipy
import original, candidate


def replay():
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp); eos=root/'eos'; metric=root/'metric'
        paths=[root/x for x in ('joined','prompt','recoil','extra')]
        np.savetxt(eos,[[0,3.9,3.36],[1e-12,3.9,3.36],[1e-8,3.9,3.36]])
        q=np.geomspace(.05,8,60); f=np.exp(-q); g=.3*np.exp(-q/2)
        def pair(x,y): return np.c_[x,y]
        def trip(q,f,g): return [pair(q,f+g),pair(q,f),pair(q,g)]
        base=trip(q,f,g)
        h=f.copy(); h[30]=-1e-5
        high=np.geomspace(.05,80,80); hf=np.exp(-high/30)
        upper=np.geomspace(50,80,60); uf=np.exp(-upper/30)
        tiny=np.geomspace(1e-120,2e-120,60); tf=np.full_like(tiny,1e-100)
        zero_q=q.copy(); zero_q[0]=0.
        neg_q=q.copy(); neg_q[0]=-.05
        dup_q=q.copy(); dup_q[1]=dup_q[0]
        unordered_q=q.copy(); unordered_q[[10,11]]=unordered_q[[11,10]]
        nan_f=f.copy(); nan_f[10]=np.nan
        inf_f=f.copy(); inf_f[10]=np.inf
        cases={
            'valid_base':(base,.5,None,True),
            'valid_fast':(base,20,None,True),
            'valid_negative_drive':(base,20,'negative',True),
            'valid_zero_nodes':(trip(q,np.maximum(f-.05,0.),.5*np.maximum(f-.05,0.)),20,None,True),
            'clipped_additivity':(trip(q,np.maximum(f-.05,0.),g),20,None,False),
            'two_psds':([pair(q,f),pair(q,f)],.5,None,False),
            'four_psds':([pair(q,f+g),pair(q,f*.5),pair(q,f*.5),pair(q,g)],.5,None,False),
            'negative_occupation':(trip(q,h,g),.5,None,False),
            'zero_q':([base[0],pair(zero_q,f),base[2]],.5,None,False),
            'negative_q':([base[0],pair(neg_q,f),base[2]],.5,None,False),
            'duplicate_q':([base[0],pair(dup_q,f),base[2]],.5,None,False),
            'unordered_q':([base[0],pair(unordered_q,f),base[2]],.5,None,False),
            'nonfinite_occupation_nan':([base[0],pair(q,nan_f),base[2]],.5,None,False),
            'nonfinite_occupation_inf':([base[0],pair(q,inf_f),base[2]],.5,None,False),
            'one_row':([base[0],base[1][:1],base[2]],.5,None,False),
            'extra_column':([base[0],np.c_[q,f,f],base[2]],.5,None,False),
            'zero_raw_number':(trip(q,f,np.zeros_like(g)),.5,None,False),
            'underflow_raw_number':(trip(tiny,tf,tf),.5,None,False),
            'overflow_raw_number':([base[0],pair(q,np.full_like(q,1e308)),base[2]],.5,None,False),
            'cut_below_support':(trip(upper,uf,uf),.5,None,False),
            'zero_retained_species':([base[0],base[1],pair(upper,uf)],.5,None,False),
            'tail_loss':(trip(high,hf,hf),.5,None,False),
            'nonadditive_response':([pair(q,2*f),base[1],base[2]],20,None,False),
            'time_refinement':(base,20,'spike',False),
        }
        results={}
        for name,(tables,scale,mode,valid) in cases.items():
            a=np.geomspace(.0008,.06,40)
            if mode=='spike': a=np.sort(np.r_[a,.007*np.exp([-.0005,0,.0005])])
            psi=np.ones_like(a)
            if mode=='negative': psi=-psi
            if mode=='spike': psi[np.argmin(abs(a-.007))]=1e5
            with metric.open('w') as out:
                out.write('# k = 6.736\n# 1:tau 2:a 3:psi 4:delta_ncdm[0]\n')
                np.savetxt(out,np.c_[100+scale*np.log(a),a,psi,np.zeros_like(a)])
            for path,tab in zip(paths,tables): np.savetxt(path,tab)
            row={'valid':valid}
            receipts={}
            for key,mod in [('old',original),('new',candidate)]:
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        r=mod.run(eos,metric,paths[:len(tables)])
                        serialized=json.dumps(r,sort_keys=True,allow_nan=False)
                    receipts[key]=r
                    row[key]={'status':'finite_receipt','sha256':hashlib.sha256(serialized.encode()).hexdigest(),
                        'max_tail_loss':max(max(c['removed_number_fraction']) for c in r['cases']),
                        'max_additivity':max(c['joined_split_difference'] for c in r['cases']),
                        'max_time_defect':max(c['time_quadrature_defect'] for c in r['cases']),
                        'response_length':len(r['cases'][0]['normalized_joined_prompt_recoil_late_response'])}
                except Exception as e:
                    row[key]={'status':type(e).__name__,'message':str(e).replace(str(root),'TEMP')}
            if valid: row['exact_equal']=len(receipts)==2 and receipts['old']==receipts['new']
            results[name]=row
        counts={'adverse':sum(not r['valid'] for r in results.values()),
                'old_finite':sum(not r['valid'] and r['old']['status']=='finite_receipt' for r in results.values()),
                'new_valueerror':sum(not r['valid'] and r['new']['status']=='ValueError' for r in results.values()),
                'valid_exact':sum(r.get('exact_equal',False) for r in results.values())}
        return {'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,
                'optimized':not __debug__,'counts':counts,'cases':results}


if __name__=='__main__':
    r=replay(); print(json.dumps(r,indent=2,allow_nan=False))
    if r['counts']['new_valueerror']!=r['counts']['adverse'] or r['counts']['valid_exact']!=4:
        raise SystemExit('replay failed')
