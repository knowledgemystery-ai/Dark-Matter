// Round016 reproducible wrapper. node live-profile-reduction-016.cjs /path/to/pinned/kinetics/results
// Cell reduction algorithm from executed Round015 code. Node wrapper not separately executed in this run.
const fs=require('node:fs'),path=require('node:path'),zlib=require('node:zlib'),crypto=require('node:crypto');
const sum=a=>{let s=0,c=0;for(let x of a){let y=x-c,t=s+y;c=(t-s)-y;s=t;}return s;},K=(m,p)=>p*p/(Math.hypot(m,p)+m),fd=x=>x>=0?1/(1+Math.exp(-x)):Math.exp(x)/(1+Math.exp(x)),rel=(x,y)=>Math.abs(x/y-1),max=a=>Math.max(...a),min=a=>Math.min(...a),must=(x,s)=>{if(!x)throw Error(s);};
function gl(n){let r=[];for(let i=0;i<n/2;i++){let x=Math.cos(Math.PI*(i+.75)/(n+.5)),d;for(let j=0;j<50;j++){let p=1,q=0;for(let k=1;k<=n;k++){let z=q;q=p;p=((2*k-1)*x*q-(k-1)*z)/k;}d=n*(x*p-q)/(x*x-1);let y=x-p/d;if(Math.abs(y-x)<1e-15){x=y;break;}x=y;}let w=2/((1-x*x)*d*d);r.push([-x,w],[x,w]);}return r;}
function reduce(a,g){
let o=a.endpoint_profile,q=o.comoving_pivots,v=o.control_volume,d=o.dark_chart_D0,m=o.fermion_mass,alpha=d*Math.exp(-o.terminal_expansion),beta=d*Math.exp(-o.observable_expansion),norm=2*d**3/Math.PI**2,edge=[0,...q.slice(1).map((x,i)=>(x+q[i])/2),q.at(-1)],bas=x=>fd(o.initial_eta-Math.hypot(m,d*x)/d),M=x=>{let k=K(m,beta*x);return[1,k,k*fd(Math.log(Math.max(x,1e-200)/32)/.18)]};
must(q.length===a.radial+1&&q[0]===0&&q.at(-1)===64&&q.every((x,i)=>!i||x>q[i-1]),"grid");must(a.interpolation==="occupation"&&a.columns.join("|")==="number|endpoint kinetic|smooth q>32 endpoint kinetic","columns");
const cells=q.map((x,i)=>{let l=edge[i],h=edge[i+1],mid=(l+h)/2,half=(h-l)/2,p=g.map(([z])=>mid+half*z),w=p.map((u,j)=>norm*half*g[j][1]*u*u),L=sum(w),C=sum(w.map((z,j)=>z*p[j]))/L,ks=p.map(u=>K(m,alpha*u)),avg=sum(w.map((z,j)=>z*ks[j]))/L,cov=sum(w.map((z,j)=>z*(p[j]-C)*(ks[j]-avg)))/L,bN=sum(w.map((z,j)=>z*bas(p[j]))),bK=sum(w.map((z,j)=>z*bas(p[j])*ks[j]));must(cov>0&&L>0,"cov");return{l,h,p,w,L,C,ks,avg,cov,bN,bK,k:K(m,alpha*x),M:p.map(M)};});
const pv=q.map(M),volume_error=max(cells.map((c,i)=>rel(c.L,v[i])));
const rows=[o.frozen_trajectory,...o.trajectories].map((z,idx)=>{
let N=z.cell_number_increment,ev=z.reference_observables,df=N.map((x,i)=>x/v[i]),occ=df.map((x,i)=>x+o.reference_grid_occupation[i]),piv=[0,1,2].map(k=>sum(N.map((x,i)=>x*pv[i][k])));must(min(occ)>=0&&max(occ)<=1,"occupation");
let bad=[],minimum=Infinity,lo=Infinity,hi=-Infinity,rr=[];
for(let i=0;i<q.length;i++){let c=cells[i],av=N[i]/c.L,slope=av*(c.k-c.avg)/c.cov,dp=x=>av+slope*(x-c.C),s=[...c.p,c.l,c.h].map(x=>bas(x)+dp(x));minimum=Math.min(minimum,min(s));if(min(s)<0||max(s)>1){bad.push(q[i]);if(i===q.length-1)slope=0;}let ends=[dp(c.l),dp(c.h)],ds=c.p.map(dp);lo=Math.min(lo,bas(c.h)+min(ends));hi=Math.max(hi,bas(c.l)+max(ends));rr.push({mom:[0,1,2].map(k=>sum(c.w.map((w,j)=>w*ds[j]*c.M[j][k]))),constant:[0,1,2].map(k=>sum(c.w.map((w,j)=>w*av*c.M[j][k]))),n:sum(c.w.map((w,j)=>w*ds[j])),k:sum(c.w.map((w,j)=>w*ds[j]*c.ks[j]))});}
let affine=[0,1,2].map(k=>sum(rr.map(x=>x.mom[k]))),constant=[0,1,2].map(k=>sum(rr.map(x=>x.constant[k]))),linear=[0,1,2].map(k=>sum(q.slice(1).map((h,i)=>{let l=q[i],mid=(l+h)/2,half=(h-l)/2;return sum(g.map(([u,w])=>{let x=mid+half*u,delta=df[i]*(1-u)/2+df[i+1]*(1+u)/2;return norm*half*w*x*x*delta*M(x)[k];}));})));
let t=cells.at(-1),nt=t.bN+N.at(-1),fill=nt/t.L,d3=(t.h-t.l)*(t.h*t.h+t.h*t.l+t.l*t.l),avgk=high=>sum(g.map(([u,w])=>{let z=(u+1)/2,x=Math.cbrt(high?t.h**3-d3*fill*z:t.l**3+d3*fill*z);return w/2*K(m,alpha*x)})),lowK=nt*avgk(false),hiK=nt*avgk(true),target=t.bK+N.at(-1)*t.k;
return{events:ev,pivots:piv,linear,constant,affine,number_error:rel(piv[0],ev[0]),number_defect:sum(rr.map((x,i)=>Math.abs(x.n-N[i])))/sum(N.map(Math.abs)),energy_defect:sum(rr.map((x,i)=>Math.abs(x.k-N[i]*cells[i].k)))/sum(N.map((x,i)=>Math.abs(x*cells[i].k))),negative_affine_minimum:minimum,violated_pivots:bad,certified_lower:lo,certified_upper:hi,tail_upper_margin:(hiK-target)/(hiK-lowK),tail_warm_share:N.at(-1)*pv.at(-1)[2]/ev[2],dark_energy_residual:idx?(sum(N.map((x,i)=>x*Math.hypot(m,alpha*q[i])))+z.dark_pressure_work-z.transferred_heat)/z.transferred_heat:null,heat:z.transferred_heat};
});return{radial:a.radial,segments:a.segments,volume_error,rows};}

const sources={
  "baseline512": {
    "file": "fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz",
    "blob": "acdcc92686f2d94abd1c59a6d299e71be16f0099",
    "bytes": 28524,
    "crc32": "58ae2c89"
  },
  "baseline1024": {
    "file": "fd-portal-nonthermal-endpoint-profile-1024-32-2026-11-29.json.gz",
    "blob": "157e327e591c7cfeb5c49a71fdec447ccaf631ce",
    "bytes": 53769,
    "crc32": "b6d877bc"
  },
  "local1024-": {
    "file": "fd-portal-elastic-bilinear-local-live-1024-minus-2026-11-29.json.gz",
    "blob": "9486b6a9c0e5f849f608cca892be634ac19d7864",
    "bytes": 53859,
    "crc32": "49061881"
  },
  "local1024+": {
    "file": "fd-portal-elastic-bilinear-local-live-1024-plus-2026-11-29.json.gz",
    "blob": "7a431c32d0bab4c95f9e96c9be44e71f97bcd2f1",
    "bytes": 53860,
    "crc32": "6db1af3a"
  },
  "union512-": {
    "file": "fd-portal-elastic-bilinear-union-live-512-minus-2026-11-29.json.gz",
    "blob": "17222043aa8d5dd890fe2007e994112c2c1eda3c",
    "bytes": 28641,
    "crc32": "d660b20d"
  },
  "union512+": {
    "file": "fd-portal-elastic-bilinear-union-live-512-plus-2026-11-29.json.gz",
    "blob": "ba7ccfe2419dbbfdb9f9b60cb2e9681bde012e3d",
    "bytes": 28594,
    "crc32": "c9f64a90"
  },
  "union1024-": {
    "file": "fd-portal-elastic-bilinear-union-live-1024-minus-2026-11-29.json.gz",
    "blob": "cac476d700d4a96706453427d104e644de534813",
    "bytes": 53896,
    "crc32": "f2b75671"
  },
  "union1024+": {
    "file": "fd-portal-elastic-bilinear-union-live-1024-plus-2026-11-29.json.gz",
    "blob": "27a46cf3a852dfd7940b474fd9723c1f2e0297c9",
    "bytes": 53844,
    "crc32": "1950124f"
  },
  "refined512-": {
    "file": "fd-portal-elastic-refined-local-live-512-minus-2026-11-29.json.gz",
    "blob": "5e09bb3f8e600fceffcc29625b919c6fd04bdbd7",
    "bytes": 28591,
    "crc32": "c04f8888"
  },
  "refined512+": {
    "file": "fd-portal-elastic-refined-local-live-512-plus-2026-11-29.json.gz",
    "blob": "2ed364c7c5b949883f5310217615d43fb7f354c1",
    "bytes": 28568,
    "crc32": "17058658"
  },
  "refined1024-": {
    "file": "fd-portal-elastic-refined-local-live-1024-minus-2026-11-29.json.gz",
    "blob": "80964b905cded043b19792f8d92a793922570acc",
    "bytes": 53904,
    "crc32": "cdcec990"
  },
  "refined1024+": {
    "file": "fd-portal-elastic-refined-local-live-1024-plus-2026-11-29.json.gz",
    "blob": "40aca0803e849ca6ccdcc4eea39bf0ed20ac5448",
    "bytes": 53851,
    "crc32": "63a96b9f"
  },
  "tol1e6-": {
    "file": "fd-portal-elastic-live-tolerated-1e6-minus-2026-11-29.json.gz",
    "blob": "c29cd2bca603bc2e62d5f34c8557fbe4319003e9",
    "bytes": 28610,
    "crc32": "bac07cf9"
  },
  "tol1e6+": {
    "file": "fd-portal-elastic-live-tolerated-1e6-plus-2026-11-29.json.gz",
    "blob": "c6204e702ba8535c1dc60b31b937a27745e3f1c3",
    "bytes": 28581,
    "crc32": "7b3d476a"
  },
  "tol1e7-": {
    "file": "fd-portal-elastic-live-tolerated-1e7-minus-2026-11-29.json.gz",
    "blob": "364cbd78ea7c4fb984510e6c3d9c45eb8c1689a6",
    "bytes": 28615,
    "crc32": "c3156872"
  },
  "tol1e7+": {
    "file": "fd-portal-elastic-live-tolerated-1e7-plus-2026-11-29.json.gz",
    "blob": "c5945d6d15b354ee24eeccae45a2f29c979b438d",
    "bytes": 28566,
    "crc32": "94f6f095"
  }
};
const cards={};for(const [key,s] of Object.entries(sources)){let b=fs.readFileSync(path.join(process.argv[2],s.file));if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s.blob||b.length!==s.bytes)throw Error('blob mismatch '+key);let raw=JSON.parse(zlib.gunzipSync(b));let a=reduce(raw,gl(16)),red=reduce(raw,gl(32));red.quadrature_change=Math.max(...red.rows.flatMap((x,i)=>['linear','constant','affine'].flatMap(k=>x[k].map((v,j)=>Math.abs(v/a.rows[i][k][j]-1)))));cards[key]={raw,red};}
const results={};for(let name of ["local1024","union512","union1024","refined512","refined1024","tol1e6","tol1e7"]){let m=cards[name+'-'],p=cards[name+'+'],b=cards['baseline'+(name.endsWith('1024')?'1024':'512')],a=p.raw,c=m.raw,d=b.raw;const fields=['eos_sha256','restart_sha256','segments','radial','q_max','pair_orders','elastic_order','interpolation','multipliers','stop_visible_chart_temperature','appended_time_panels'];must(fields.every(k=>JSON.stringify(a[k])===JSON.stringify(c[k])&&JSON.stringify(a[k])===JSON.stringify(d[k]))&&a.elastic_witness_sha256===c.elastic_witness_sha256&&a.witness_strength===-c.witness_strength,'pair '+name);const odd={},frozen={},even={};for(let k of ['events','pivots','linear','constant','affine']){odd[k]=p.red.rows[1][k].map((v,i)=>(v-m.red.rows[1][k][i])/2);frozen[k]=p.red.rows[0][k].map((v,i)=>(v-m.red.rows[0][k][i])/2);even[k]=p.red.rows[1][k].map((v,i)=>(v+m.red.rows[1][k][i])/2-b.red.rows[1][k][i]);}let orig=(key,idx)=>{let x=idx?a[key][0]:a[key],y=idx?c[key][0]:c[key];return x.original_observables.map((v,i)=>(v-y.original_observables[i])/2)};results[name]={odd,frozen,even,original:{live:orig('finite_at_original_checkpoint',1),frozen:orig('frozen_at_original_checkpoint',0)},heat_relative_original:[c,a].map(x=>x.frozen_at_original_checkpoint.transferred_heat/d.frozen_at_original_checkpoint.transferred_heat-1),heat_relative_terminal:[m,p].map(x=>x.red.rows[0].heat/b.red.rows[0].heat-1),rows:[...m.red.rows,...p.red.rows],quadrature_change:Math.max(m.red.quadrature_change,p.red.quadrature_change)};}
console.log(JSON.stringify({source_head:'5c75413ce8f40073cf4951ae3dec48ec89d16db7',sources,results},null,2));
