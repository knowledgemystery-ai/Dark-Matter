"""Synthetic exact-source admission replay; helper excerpts, not native CLASS."""
import json, tempfile, sys, warnings
from pathlib import Path
import numpy as np
import scipy
import original, candidate

HEADER='# 1:tau 2:a 3:psi 4:delta_ncdm[0]'

def replay():
    with tempfile.TemporaryDirectory() as d:
        p=Path(d); eos=p/'eos'; metric=p/'metric'; files=[p/x for x in ('joined','prompt','recoil')]
        np.savetxt(eos,[[0,3.9,3.36],[1e-12,3.9,3.36],[1e-8,3.9,3.36]])
        q=np.geomspace(.05,8,60); prompt=np.exp(-q); recoil=.3*np.exp(-q/2)
        for path,f in zip(files,(prompt+recoil,prompt,recoil)):
            np.savetxt(path,np.c_[q,f])
        def table(lo=.0008,hi=.06):
            a=np.geomspace(lo,hi,40); return np.c_[100+.5*np.log(a),a,np.ones_like(a),np.zeros_like(a)]
        t=table(); duplicate=np.insert(t,12,t[12],axis=0); conflicting=duplicate.copy(); conflicting[12,2]=2.
        nonmonotone=t.copy(); nonmonotone[1,0]=nonmonotone[0,0]-.01
        negative=t.copy(); negative[:,2]=-1.
        changing=t.copy(); changing[15,2]=-1.
        invalid=t.copy(); invalid[10,2]=np.nan
        cases={
          'valid':(t,'# k = 6.736',HEADER,True),
          'exact_duplicate':(duplicate,'# k = 6.736',HEADER,True),
          'reversed_rows':(t[::-1],'# k = 6.736',HEADER,True),
          'negative_drive':(negative,'# k = 6.736',HEADER,True),
          'exact_boundary':(table(.001,1/21),'# k = 6.736',HEADER,True),
          'wrong_k':(t,'# k = 6.8',HEADER,False),
          'duplicate_k':(t,'# k = 6.736 k = 6.8',HEADER,False),
          'lower_extrapolation':(table(.002,.06),'# k = 6.736',HEADER,False),
          'upper_extrapolation':(table(.0008,.04),'# k = 6.736',HEADER,False),
          'duplicate_label':(t,'# k = 6.736',HEADER+' 3:psi',False),
          'duplicate_index':(t,'# k = 6.736','# 1:tau 2:a 3:psi 3:delta_ncdm[0]',False),
          'duplicate_header':(t,'# k = 6.736',HEADER+'\n'+HEADER,False),
          'conflicting_duplicate_scale':(conflicting,'# k = 6.736',HEADER,False),
          'nonmonotone_time':(nonmonotone,'# k = 6.736',HEADER,False),
          'sign_change':(changing,'# k = 6.736',HEADER,False),
          'nonfinite_potential':(invalid,'# k = 6.736',HEADER,False),
        }
        results={}
        for name,(data,first,header,valid) in cases.items():
            with metric.open('w') as f:
                f.write(first+'\n'+header+'\n'); np.savetxt(f,data)
            row={'valid':valid}
            for key,mod in [('old',original),('new',candidate)]:
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore')
                        receipt=mod.run(eos,metric,files)
                        json.dumps(receipt,allow_nan=False)
                    row[key]={'status':'finite_receipt','receipt':receipt}
                except Exception as e: row[key]={'status':type(e).__name__,'message':str(e).replace(str(p),'TEMP')}
            if valid: row['exact_equal']=row['old']==row['new']
            results[name]=row
        counts={'adverse':sum(not r['valid'] for r in results.values()),'old_finite':sum(not r['valid'] and r['old']['status']=='finite_receipt' for r in results.values()),'new_valueerror':sum(not r['valid'] and r['new']['status']=='ValueError' for r in results.values()),'valid_exact':sum(r.get('exact_equal',False) for r in results.values())}
        return {'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'optimized':not __debug__,'counts':counts,'cases':results}

if __name__=='__main__':
    result=replay(); print(json.dumps(result,indent=2,allow_nan=False)); assert result['counts']['new_valueerror']==result['counts']['adverse'] and result['counts']['valid_exact']==5
