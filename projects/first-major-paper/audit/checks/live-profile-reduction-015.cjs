// Round 015: node live-profile-reduction-015.cjs /path/to/pinned/kinetics/results
const fs=require('node:fs'),path=require('node:path'),zlib=require('node:zlib'),crypto=require('node:crypto');
function replay(raw,reference,live){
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
let reduced={};for(let [k,a] of Object.entries(raw)){let r=reduce(a,gl(16)),s=reduce(a,gl(32));s.quadrature_change=max(s.rows.flatMap((x,i)=>["affine","constant","linear"].flatMap(t=>x[t].map((v,j)=>rel(v,r.rows[i][t][j])))));for(let x of s.rows)must(x.number_error<2e-11&&x.number_defect<2e-13&&x.energy_defect<2e-13,"conservation "+k);must(s.quadrature_change<2e-10,"quadrature");reduced[k]=s;}
let baseline={};for(let k of ["256-16","512-32","1024-32"]){let rows=reduced[k].rows,r=reference.cases[k],rr=[r.frozen,...r.finite];let e=max(rows.flatMap((x,i)=>x.affine.map((v,j)=>rel(v,rr[i].reconstructed[j]))));must(e<2e-11,"archived ref "+k);let modes=["pivots","linear","constant","affine"];baseline[k]={max_archive_relative_error:e,warm_error:rows.map(x=>Object.fromEntries(modes.map(t=>[t,x[t][2]/x.events[2]-1]))),warm_feedback_error:Object.fromEntries(modes.map(t=>[t,((rows[1][t][2]-rows[0][t][2])-(rows[1].events[2]-rows[0].events[2]))/Math.abs(rows[1].events[2]-rows[0].events[2])]))};}
let pp=raw.plus,mm=raw.minus,bb=raw["512-32"],r=live.cases["512"],match=["eos_sha256","restart_sha256","segments","radial","q_max","pair_orders","elastic_order","interpolation","multipliers","stop_visible_chart_temperature","appended_time_panels"].every(k=>JSON.stringify(pp[k])===JSON.stringify(mm[k])&&JSON.stringify(pp[k])===JSON.stringify(bb[k]));let witness=pp.elastic_witness_sha256===mm.elastic_witness_sha256&&pp.elastic_witness_sha256===live.witness_sha256;
must(match&&witness&&pp.witness_strength===-mm.witness_strength,"paired provenance");
let p=reduced.plus.rows,m=reduced.minus.rows,b=reduced["512-32"].rows,odd={},even={},frozen={};for(let k of ["events","pivots","linear","constant","affine"]){odd[k]=p[1][k].map((v,i)=>(v-m[1][k][i])/2);even[k]=p[1][k].map((v,i)=>(v+m[1][k][i])/2-b[1][k][i]);frozen[k]=p[0][k].map((v,i)=>(v-m[0][k][i])/2);}
const origFrozen=pp.frozen_at_original_checkpoint.original_observables.map((v,i)=>(v-mm.frozen_at_original_checkpoint.original_observables[i])/2),origLive=pp.finite_at_original_checkpoint[0].original_observables.map((v,i)=>(v-mm.finite_at_original_checkpoint[0].original_observables[i])/2),diff=(a,b)=>max(a.map((v,i)=>Math.abs(v-b[i])));
let diffs={terminal_live:diff(odd.events,r.live_odd),terminal_even:diff(even.events,r.live_even),terminal_frozen:diff(frozen.events,r.frozen_odd),original_frozen:diff(origFrozen,r.frozen_odd),original_live:diff(origLive,r.live_odd)};
let all=Object.values(reduced).flatMap(x=>x.rows),out={scope:"Five actual gzip cards, ten states; static arithmetic, no collision solver",baseline,pair:{metadata_match:match,witness_match:witness,odd,even,frozen,original_checkpoint:{frozen_odd:origFrozen,live_odd:origLive},summary_absolute_discrepancies:diffs,feedback_ratio:odd.events[2]/Math.abs(b[1].events[2]-b[0].events[2]),warm_odd_ratio:Object.fromEntries(Object.keys(odd).map(k=>[k,odd[k][2]/odd.events[2]])),frozen_heat_relative_terminal:[m[0].heat/b[0].heat-1,p[0].heat/b[0].heat-1],frozen_heat_relative_original:[mm.frozen_at_original_checkpoint.transferred_heat/bb.frozen_at_original_checkpoint.transferred_heat-1,pp.frozen_at_original_checkpoint.transferred_heat/bb.frozen_at_original_checkpoint.transferred_heat-1]},reduced,summary:{max_number_error:max(all.map(x=>x.number_error)),max_number_defect:max(all.map(x=>x.number_defect)),max_energy_defect:max(all.map(x=>x.energy_defect)),max_quadrature_change:max(Object.values(reduced).map(x=>x.quadrature_change)),min_unconstrained_affine:min(all.map(x=>x.negative_affine_minimum)),violated_rows:all.filter(x=>x.violated_pivots.length).length,only_tail:all.every(x=>x.violated_pivots.every(v=>v===64)),min_interval_lower:min(all.map(x=>x.certified_lower)),max_interval_upper:max(all.map(x=>x.certified_upper)),tail_margin:[min(all.map(x=>x.tail_upper_margin)),max(all.map(x=>x.tail_upper_margin))],max_tail_warm_share:max(all.map(x=>Math.abs(x.tail_warm_share))),max_energy_closure:max(all.filter(x=>x.dark_energy_residual!==null).map(x=>Math.abs(x.dark_energy_residual)))}};return out;
}
const sources={
  "256-16": {
    "file": "fd-portal-nonthermal-endpoint-profile-256-16-2026-11-29.json.gz",
    "blob": "088527ae29877093f01be63724d65f3b27c6f393",
    "bytes": 15412,
    "crc32": "b0843dba"
  },
  "512-32": {
    "file": "fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz",
    "blob": "acdcc92686f2d94abd1c59a6d299e71be16f0099",
    "bytes": 28524,
    "crc32": "58ae2c89"
  },
  "1024-32": {
    "file": "fd-portal-nonthermal-endpoint-profile-1024-32-2026-11-29.json.gz",
    "blob": "157e327e591c7cfeb5c49a71fdec447ccaf631ce",
    "bytes": 53769,
    "crc32": "b6d877bc"
  },
  "minus": {
    "file": "fd-portal-elastic-bilinear-local-live-512-minus-2026-11-29.json.gz",
    "blob": "d63c3844ed0304473bf22eeab5fefff0eba83f51",
    "bytes": 28607,
    "crc32": "c9c1ef54"
  },
  "plus": {
    "file": "fd-portal-elastic-bilinear-local-live-512-plus-2026-11-29.json.gz",
    "blob": "a1bc292775081ee5609e6194344ca96ccc2a6288",
    "bytes": 28610,
    "crc32": "dbc8b598"
  },
  "reference": {
    "file": "fd-portal-nonthermal-conservative-profile-2026-11-29.json",
    "blob": "e1f74b603eec43d5e26b6b1620bb1bbf2be6d78b"
  },
  "live": {
    "file": "fd-portal-elastic-bilinear-local-live-2026-11-29.json",
    "blob": "d82f23599096b0810913483c1a9c3cc98807aaa5"
  }
},raw={},receipts={};for(const [k,s] of Object.entries(sources)){const b=fs.readFileSync(path.join(process.argv[2],s.file));if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!==s.blob)throw Error('blob mismatch '+k);if(s.file.endsWith('.gz'))raw[k]=JSON.parse(zlib.gunzipSync(b));else receipts[k]=JSON.parse(b);}
const out=replay(raw,receipts.reference,receipts.live);out.source_head="5c75413ce8f40073cf4951ae3dec48ec89d16db7";out.sources=sources;console.log(JSON.stringify(out,null,2));
