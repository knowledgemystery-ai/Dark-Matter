// Run: node replay.cjs > receipt.json
// Source rows and approximate Figure 3 endpoints; see receipt and report.
const data={
  "UGC-11583": {
    "rows": [
      [
        3,
        0.07,
        2.1,
        4
      ],
      [
        9,
        0.22,
        7.7,
        4
      ],
      [
        15,
        0.36,
        13.8,
        5.3
      ],
      [
        22.4,
        0.54,
        21.4,
        12.1
      ],
      [
        29,
        0.7,
        26.7,
        4
      ],
      [
        33,
        0.8,
        28.7,
        4
      ],
      [
        39,
        0.95,
        30.4,
        4
      ],
      [
        51,
        1.24,
        33,
        4
      ],
      [
        55.5,
        1.35,
        34,
        4
      ],
      [
        62.1,
        1.51,
        35.6,
        5.6
      ]
    ],
    "pub": [
      0.4,
      23.9,
      0,
      null,
      0.08,
      0.23,
      0.08,
      0.1
    ],
    "fig": [
      2.1,
      2.16
    ]
  },
  "ESO-3020120": {
    "rows": [
      [
        0.6,
        0.2,
        5.9,
        12
      ],
      [
        2.1,
        0.7,
        19.6,
        12
      ],
      [
        4.2,
        1.4,
        36.3,
        12
      ],
      [
        6.7,
        2.24,
        52.6,
        4.8
      ],
      [
        10.8,
        3.62,
        70.7,
        16.6
      ],
      [
        13,
        4.35,
        75.9,
        15.4
      ],
      [
        15.7,
        5.26,
        79.7,
        13.2
      ],
      [
        17.8,
        5.96,
        81.7,
        15.1
      ],
      [
        23,
        7.7,
        84,
        12.1
      ],
      [
        30,
        10,
        86.3,
        12.4
      ],
      [
        32.7,
        10.95,
        86,
        13.2
      ]
    ],
    "pub": [
      1.2,
      54.3,
      0.06,
      152,
      0.002,
      0.003,
      0.002,
      0.04
    ],
    "fig": [
      11.1,
      11.3
    ]
  },
  "UGC-4115": {
    "rows": [
      [
        3.8,
        0.06,
        3.1,
        4.2
      ],
      [
        9,
        0.14,
        7.7,
        4.2
      ],
      [
        15,
        0.23,
        12,
        4.2
      ],
      [
        20,
        0.31,
        15.7,
        9.1
      ],
      [
        22.1,
        0.34,
        17.3,
        4.9
      ],
      [
        26.2,
        0.4,
        20.2,
        11.2
      ],
      [
        28.3,
        0.44,
        21.5,
        6.3
      ],
      [
        33.1,
        0.51,
        24.3,
        4.2
      ],
      [
        34.8,
        0.54,
        25.3,
        4.2
      ],
      [
        38.6,
        0.6,
        27.7,
        4.2
      ],
      [
        44.8,
        0.7,
        31.6,
        4.2
      ],
      [
        57.3,
        0.89,
        38,
        4.2
      ],
      [
        62.4,
        0.97,
        39.8,
        4.2
      ]
    ],
    "pub": [
      1.1,
      59.2,
      2.46,
      61,
      0.002,
      0.003,
      0.004,
      0.004
    ],
    "fig": [
      1.64,
      1.71
    ]
  },
  "F583-4": {
    "rows": [
      [
        1,
        0.2,
        10.7,
        4.9
      ],
      [
        3,
        0.7,
        24.7,
        4.9
      ],
      [
        5,
        1.2,
        38.9,
        4.9
      ],
      [
        15,
        3.6,
        55,
        4.9
      ],
      [
        17,
        4,
        57.2,
        4.9
      ],
      [
        19.5,
        4.6,
        59.8,
        4.9
      ],
      [
        23.5,
        5.6,
        64.4,
        4.9
      ],
      [
        26,
        6.2,
        67.2,
        4.9
      ],
      [
        28.3,
        6.7,
        69.9,
        4.9
      ]
    ],
    "pub": [
      0.6,
      44.1,
      2.61,
      86,
      0.43,
      0.43,
      0.83,
      0.33
    ],
    "fig": [
      6.9,
      7.1
    ]
  }
};
function replay(data) {
 const co=[2.612375348685488,1.4603545088095868,-0.10394311248867728,0.004247533648305506,0.00035487203241043046,-3.7008427795661934e-05,-4.293985065577547e-06,5.300511944244493e-07,6.812420484962472e-08,-9.008596705798665e-09,-1.216940275850113e-09,1.6715198353742387e-10,2.326948902455193e-11,-3.275559753380427e-12,-4.654251296129395e-13,6.666434552781358e-14,9.615068088964928e-15,-1.3952453213446556e-15], Z=co[0],K=2290370050.6137753;
 function exact(t){if(t<=1){let p=0;for(let i=co.length-1;i>=0;i--)p=p*t+co[i];return p-2*Math.sqrt(Math.PI*t)}let sum=0;for(let j=1;j<=50;j++)sum+=Math.exp(-t*j)/j**1.5;return sum;}
 function level(step,n){
 const table=Array.from({length:n+1},(_,i)=>Math.log(exact(40*(i/n)**2)));const d=t=>{t=Math.max(t,0);if(t>=40)return Math.exp(-t);let y=Math.sqrt(t/40)*n,i=Math.floor(y),f=y-i;return Math.exp(table[i]*(1-f)+table[i+1]*f)};
 const check=[0,1e-10,1e-6,.01,.1,.99,1,1.01,5,10,20,39].map(t=>Math.abs(d(t)/exact(t)-1)); const cache=new Map();
 function shape(nu){if(cache.has(nu))return cache.get(nu);let eta=0;if(nu>0&&nu<Z){let a=0,b=60;for(let i=0;i<64;i++){let m=(a+b)/2;if(d(m)>nu)a=m;else b=m}eta=(a+b)/2}let l0=Math.log(1e-7),N=Math.ceil((10-l0)/step),h=(10-l0)/N,us=new Float64Array(N+1);let psi=1e-14/6,u=1e-14/3;us[0]=Math.log(u);
 const g=(l,p,v)=>Math.exp(2*l)*(nu===0?Math.exp(-p):d(eta+p)/nu)-v;
 for(let i=0;i<N;i++){let l=l0+i*h,k1=u,q1=g(l,psi,u),k2=u+h*q1/2,q2=g(l+h/2,psi+h*k1/2,u+h*q1/2),k3=u+h*q2/2,q3=g(l+h/2,psi+h*k2/2,u+h*q2/2),k4=u+h*q3,q4=g(l+h,psi+h*k3,u+h*q3);psi+=h*(k1+2*k2+2*k3+k4)/6;u+=h*(q1+2*q2+2*q3+q4)/6;if(!(u>0&&Number.isFinite(u)))throw Error("bad ODE");us[i+1]=Math.log(u)}
 const ans=x=>{let l=Math.log(x);if(l<l0)return x/Math.sqrt(3);let f=(l-l0)/h,i=Math.floor(f);if(i>=N)throw Error("outside shape");return Math.exp((us[i]+(us[i+1]-us[i])*(f-i))/2)};cache.set(nu,ans);return ans;}
 function minimize(f,a,b,steps=160){let l=a,score=Infinity;for(let i=0;i<=steps;i++){let x=a+(b-a)*i/steps,y=f(x);if(y<score){score=y;l=x}}let delta=(b-a)/steps,left=Math.max(a,l-delta),right=Math.min(b,l+delta);for(let i=0;i<48;i++){let p=(2*left+right)/3,q=(left+2*right)/3;if(f(p)<f(q))right=q;else left=p}let x=(left+right)/2;return f(x)<score?{x,q:f(x)}:{x:l,q:score}}
 const pis=x=>x<.001?x*Math.sqrt(1/3-x*x/5+x**4/7):Math.sqrt(1-Math.atan(x)/x);
 function fit(rows,rad,h){const r=rows.map(q=>q[rad]),v=rows.map(q=>q[2]),s=rows.map(q=>q[3]);let max=Math.max(...r);
 function evalR(l){let R=Math.exp(l),g=r.map(x=>h(x/R)),num=0,den=0;for(let j=0;j<r.length;j++){num+=g[j]*v[j]/s[j]**2;den+=g[j]**2/s[j]**2}let V=num/den,q=r.reduce((z,_,j)=>z+((V*g[j]-v[j])/s[j])**2,0);return {R,V,q,red2:q/(r.length-2),red3:q/(r.length-3)}}
 let o=minimize(l=>evalR(l).q,Math.log(max)-7,Math.log(max)+8,300);if(o.x<=Math.log(max)-6.999||o.x>=Math.log(max)+7.999)throw Error("radius boundary");return evalR(o.x)}
 function fixed(rows,scale){let r=rows.map(q=>q[0]*scale),v=rows.map(q=>q[2]),s=rows.map(q=>q[3]),max=Math.max(...r);
 function profile(lognu){let nu=Z*Math.exp(lognu),h=shape(nu);let fn=l=>{let R=Math.exp(l),V=K/(86**4*nu*R*R);return r.reduce((z,x,j)=>z+((V*h(x/R)-v[j])/s[j])**2,0)};let o=minimize(fn,Math.log(max)-7,Math.log(max)+4,110);let R=Math.exp(o.x),V=K/(86**4*nu*R*R);return {q:o.q,R,V,nu,red2:o.q/(r.length-2),red1:o.q/(r.length-1)}}
 let grid=Array.from({length:31},(_,i)=>-15+i*.5),vals=grid.map(profile),idx=vals.reduce((j,q,i)=>q.q<vals[j].q?i:j,0);let best=vals[idx];let a=grid[Math.max(0,idx-1)],b=grid[Math.min(30,idx+1)];
 // Refinement only near best sampled basin. Include exact upper boundary.
 for(let i=0;i<24;i++){let l=(2*a+b)/3,r=(a+2*b)/3,pl=profile(l),pr=profile(r);if(pl.q<best.q)best=pl;if(pr.q<best.q)best=pr;if(pl.q<pr.q)b=r;else a=l}
 return {...best,grid_best:vals[idx],critical_boundary:vals[30],lower_boundary:vals[0],scope:"bounded grid plus local refinement, not proof of global optimum"}}
 const result={step,n,polylog_interpolation_selected_max:Math.max(...check),galaxies:{}};
 for(const [name,dat] of Object.entries(data)){let rows=dat.rows, [Rpub,Vpub,nu,mpub]=dat.pub; if(nu===2.61)nu=Z;let amax=rows.at(-1)[0],scale=rows.reduce((z,q)=>z+q[0]*q[1],0)/rows.reduce((z,q)=>z+q[0]**2,0),fsc=dat.fig.map(x=>x/amax),fmid=(fsc[0]+fsc[1])/2;
 let fa=fit(rows,0,shape(nu)),pa=fit(rows,0,pis),pk=fit(rows,1,pis),is=fit(rows,0,shape(0));let res={N:rows.length,printed:dat.pub,figure_endpoint_visual_kpc:dat.fig,source_linear_scale:scale,figure_scale_interval:fsc,figure_over_source:fmid/scale,PIS_angular:pa,PIS_rounded_kpc:pk,fixed_printed_nu:fa,IS:is,source_R:fa.R*scale,figure_R:fa.R*fmid,Rpub_implied_scale:Rpub/fa.R};
 if(nu>0){res.source_m=(K/(nu*(fa.R*scale)**2*fa.V))**.25;res.figure_m=(K/(nu*(fa.R*fmid)**2*fa.V))**.25;res.mpub_implied_scale=Math.sqrt(K/(nu*fa.V*mpub**4))/fa.R;}
 // The fixed-mass fits are a distance-sensitivity control, not independent distance determination.
 res.fixed86_source=fixed(rows,scale);res.fixed86_figure=fixed(rows,fmid);result.galaxies[name]=res;
 }return result;
 }
 return {source:"https://astroweb.case.edu/ssm/data/RCsmooth.0701.dat",paper:"https://arxiv.org/pdf/2107.06237",input:"manual transcription of displayed source columns; figure endpoint bounds visually estimated, not independently measured distances",K,Z,levels:[level(.004,8192),level(.002,16384)]};
}
console.log(JSON.stringify(replay(data),null,2));
