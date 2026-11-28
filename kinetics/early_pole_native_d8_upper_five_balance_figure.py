"""Recreate the zoomed SVG on the paired archive nodes; no interpolated sign data."""
import argparse
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from early_pole_native_d8_upper_balanced_smooth_switch import shape
from early_pole_native_d8_upper_five_balance import SIGNED,ledger
from early_pole_native_d8_upper_switch_profile import profile
from early_pole_native_d8_planned_upper_real import digest

RESULT='191f4db9e246f39445aee2e78c9ae87833bbbe2ba9bd8f138132102c0b6f2059'


def run(root,signed,correction,destination):
    a,b=signed.read_bytes(),gzip.decompress(correction.read_bytes())
    if [digest(a),digest(b)]!=[SIGNED,RESULT]:
        raise ArithmeticError('Use original verified signed samples and the exact authored five-balance profile')
    r,c=json.loads(a),json.loads(b)
    n=F(r['held_n'])
    nodes,_,h=ledger(root)
    if h!=r['upper_sha256']:
        raise ArithmeticError('The plotted samples must match the accepted original whole-aperture custody')
    V=[]
    for u in c['exact_corrections']:
        x,y=map(lambda v:int(v,0),u['coefficient_rational_hex'])
        V.append((F(x,y),[tuple(map(F,t)) for t in u['knots']]))
    window=(F('1.214e-5'),F('1.232e-5'))
    with matplotlib.rc_context({'font.family':'DejaVu Sans','svg.hashsalt':'d8-five-balances-2026-11-28',
                                'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,
                                'font.size':10,'axes.titleweight':'bold'}):
        fig,axs=plt.subplots(2,1,figsize=(7.3,5.05),sharex=True,sharey=True)
        for (ax,Y,title) in zip(axs,nodes,('Coarse quadrature','Fine quadrature'),strict=True):
            x,y,z=[],[],[]
            for q,_,_,T,_ in Y:
                if not window[0]<=q<=window[1]:
                    continue
                delta=profile(q)+sum(p*shape(q,k) for p,k in V)
                x.append(float(q*10**6));y.append(float(1000*(1-T/n)));z.append(float(1000*(1+delta-T/n)))
            ax.axhline(0,color='#607080',linestyle=(0,(3,3)),linewidth=.9,zorder=1)
            ax.scatter(x,y,label='Original fixed occupation',s=31,marker='o',facecolors='none',
                       edgecolors='#506681',linewidths=1.45,zorder=2)
            ax.scatter(x,z,label='Number- and energy-balanced perturbation',s=27,marker='D',
                       color='#005C55',zorder=3)
            if title.startswith('Coarse'):
                [(u,v)]=[(q,d) for q,o,d in zip(x,y,z,strict=True) if o>0>d]
                ax.annotate(f'{v:+.3f}‰',xy=(u,v),xytext=(12,-22),textcoords='offset points',
                            color='#005C55',fontsize=8,
                            arrowprops={'arrowstyle':'-','color':'#005C55','lw':.8})
            ax.set_title(title,loc='left',fontsize=11,pad=6)
            ax.grid(axis='x',color='#E5EAF1',linewidth=.7)
            ax.set_axisbelow(True)
            ax.set_xlim(*(float(v*10**6) for v in window))
        axs[-1].set_xlabel('Sampled momentum q  (× 10⁻⁶)',labelpad=10)
        fig.supylabel('Normalized signed number factor  (‰)',x=.04,fontsize=10)
        fig.suptitle('Three sampled switches after exact balance',x=.15,y=.97,
                     ha='left',fontsize=13,fontweight='bold',color='#172433')
        fig.text(.15,.912,'Positive is gain; negative is loss. Markers are archived q nodes, not a curve.',
                 fontsize=9.3,color='#495767')
        H,L=axs[0].get_legend_handles_labels()
        fig.legend(H,L,ncol=2,loc='upper center',bbox_to_anchor=(.55,.858),frameon=False,
                   fontsize=8.65,handletextpad=.4,columnspacing=2.3)
        fig.subplots_adjust(top=.742,bottom=.135,right=.965,left=.153,hspace=.29)
        fig.savefig(destination,metadata={'Date':None,'Description':'Original and balanced held-number sign margin on exact paired D8 samples.'})
        plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','signed','correction','destination'):
        p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
