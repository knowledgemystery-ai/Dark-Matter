function auditBoundary(arch,p2,strong) {
 const m=86e-9,U=.0021509632982910924,C=[-6.581061116761629e-14,-3.0943944628484195e-13],pmax=Math.sqrt((U-m)*(U+m)),pi=Math.PI;
 function rule(n){
  let xs=[],ws=[];
  for(let j=1;j<=n;j++){let z=Math.cos(pi*(j-.25)/(n+.5));let dp;
   for(let i=0;i<32;i++){let p=1,q=z;for(let k=2;k<=n;k++){let r=((2*k-1)*z*q-(k-1)*p)/k;p=q;q=r}dp=n*(z*q-p)/(z*z-1);let dz=q/dp;z-=dz;if(Math.abs(dz)<2e-16)break}
   let p=1,q=z;for(let k=2;k<=n;k++){let r=((2*k-1)*z*q-(k-1)*p)/k;p=q;q=r}dp=n*(z*q-p)/(z*z-1);
   xs.push(z);ws.push(2/((1-z*z)*dp*dp));
  } return [xs,ws]
 }
 function setup(n,bands){
  const [x,w]=rule(n);let lo=m*1e-12,edges=[0,...Array.from({length:bands+1},(_,i)=>i===bands?pmax:lo*Math.exp(i/bands*Math.log(pmax/lo)))],nodes=[];
  for(let j=0;j<edges.length-1;j++){let a=edges[j],b=edges[j+1];for(let i=0;i<x.length;i++){let p=(a+b)/2+(b-a)*x[i]/2,exc=p*p/(Math.hypot(p,m)+m),z=exc/(U-m),e=m+exc,weight=w[i]*(b-a)/2*p*p/(2*pi*pi);nodes.push({z,e,weight})}}
  return nodes
 }
 function sum(nodes,f){
  let s=0,c=0;for(const r of nodes){let y=f(r)-c,t=s+y;c=(t-s)-y;s=t}return s
 }
 function bisect(f,a,b){
  let fa=f(a),fb=f(b);if(fa*fb>=0)throw Error("unbracketed "+fa+" "+fb);
  for(let i=0;i<100;i++){let x=(a+b)/2;if(x===a||x===b)return x;let y=f(x);if(y===0)return x;if(y*fa>0){a=x;fa=y}else{b=x;fb=y}}
  return (a+b)/2
 }
 function replay(n,bands){
  const nodes=setup(n,bands),hat=(z,i)=>i===0?1-z:z;
  function dif(er){return [0,1].map(i=>sum(nodes,({z,e,weight})=>{
   const eta=er*z,delta=-m*(1-z)+(er-U)*z;
   const diff=-Math.exp(e)*Math.expm1(delta)/(Math.expm1(eta)*Math.expm1(e));
   return weight*hat(z,i)*diff
  }))}
  const er=bisect(x=>{let q=dif(x);return q[0]/C[0]-q[1]/C[1]},U,U+2e-6),dm=dif(er),times=dm.map((v,i)=>v/C[i]),t=(times[0]+times[1])/2;
  let gaps=[.8,1,1.1,2].map(f=>{let tau=f*t,rr=bisect(x=>dif(x)[1]-tau*C[1],U*0.9,U+2e-5),dd=dif(rr);return {f,etaR:rr,gap:tau*C[0]-dd[0],right_error:dd[1]-tau*C[1]}});
  const A=[0,1].map(i=>[0,1].map(j=>sum(nodes,({z,e,weight})=>weight*hat(z,i)*hat(z,j)/Math.expm1(e))));
  const determinant=A[0][0]*A[1][1]-A[0][1]*A[1][0],co=[(A[1][1]*C[0]-A[0][1]*C[1])/determinant,(A[0][0]*C[1]-A[1][0]*C[0])/determinant].map(v=>2*t*v);
  const mom=[0,1].map(i=>sum(nodes,({z,e,weight})=>weight*hat(z,i)/Math.expm1(e)));
  const direct=[0,1].map(i=>sum(nodes,({z,e,weight})=>weight*hat(z,i)*(co[0]*(1-z)+co[1]*z)/Math.expm1(e)));
  return {n,bands,t,er,times,relative_time_disagreement:Math.abs(times[0]-times[1])/t,gaps,A,coefficients:co,minimum_endpoint_multiplier:1+Math.min(...co),initial_M:mom,deltaM_direct:direct,relative_update_error:Math.max(...direct.map((v,i)=>Math.abs(v/(2*t*C[i])-1)))}
 }
 const a=replay(24,120),b=replay(40,160),r=arch.rows.find(x=>x.n===32);
 // Independent exact minimum of quadratic Bernstein polynomial, using archived rounded coefficients.
 const bpoly=p2.values.filter(r=>r.c.every(x=>x!==null)).map(r=>{let [c0,c1,c2]=r.c,aa=c0-2*c1+c2,bb=2*(c1-c0);let x=aa>0?Math.max(0,Math.min(1,-bb/(2*aa))):(c0<c2?0:1);let v=c0*(1-x)**2+2*c1*x*(1-x)+c2*x*x;return {P:r.P,N:r.N,x,min:v,reported:r.projected_min,abs_difference:Math.abs(v-r.projected_min),same_sign:Math.sign(v)===Math.sign(r.projected_min)}});
 const dt=strong.P2_three_Bose_grids_three_timesteps.map(r=>{let rr=(r.deltaNphi_dt10000-r.deltaNphi_dt5000)/(r.deltaNphi_dt5000-r.deltaNphi_dt2500);return {N:r.Nphi,ratio:rr,order:Math.log2(rr),richardson_dt0_from_finest:2*r.deltaNphi_dt2500-r.deltaNphi_dt5000,archived:r.richardson_ratio}});
 const cutoff=strong.cutoff_comparison_Nphi12_dt5000;const c0=cutoff[0],c1=cutoff[1],c2=cutoff[2];
 const radial=strong.P16_pair_channel_radial_plain_single_segment,graded=strong.P16_pair_channel_radial_fixed_geometric_segments_0_0p25_1_4_16;
 const comp=graded.map(g=>{let r=radial.find(x=>x.nrad===g.total_radial_nodes);return {nodes:g.total_radial_nodes,chi1_relative:g.chi1pair/r.chi1pair-1,chi2_relative:g.chi2pair/r.chi2pair-1,relative_to_plain16:[g.chi1pair/radial.at(-1).chi1pair-1,g.chi2pair/radial.at(-1).chi2pair-1]}});
 return {scope:"Independent fixed-ray moment integration and arithmetic, not a self-consistent strong collision integration or source rerun.",inputs:{m,U,C},grids:[a,b],archive_comparison:{t_rel:b.t/r.critical_t-1,er_rel:b.er/r.eta_right_at_left_zero-1,after_gap_rel:b.gaps[2].gap/r.gap_at_1p1_t-1,co_rel:b.coefficients.map((x,i)=>x/r.positive_nonaffine_coefficients_at_2t[i]-1),refinement_t_rel:a.t/b.t-1},bernstein_minima:bpoly,bernstein_incomplete_row:"P16 N12 missing two coefficients: no independent polynomial replay",timestep:dt,cutoff:{P2_over_P16:c0.deltaNphi/c2.deltaNphi,P8_over_P16:c1.deltaNphi/c2.deltaNphi},radial_comparison:comp};
}
const fs=require('node:fs'); console.log(JSON.stringify(auditBoundary(...process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')))),null,2));
