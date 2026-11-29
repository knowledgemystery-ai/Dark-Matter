function gauss(n){
 const x=[],w=[];
 for(let j=1;j<=n;j++){
  let z=Math.cos(Math.PI*(j-.25)/(n+.5)),dp=0;
  for(let i=0;i<30;i++){let p=1,q=z;for(let l=2;l<=n;l++){let r=((2*l-1)*z*q-(l-1)*p)/l;p=q;q=r}dp=n*(z*q-p)/(z*z-1);let dz=q/dp;z-=dz;if(Math.abs(dz)<2e-16)break}
  let p=1,q=z;for(let l=2;l<=n;l++){let r=((2*l-1)*z*q-(l-1)*p)/l;p=q;q=r}dp=n*(z*q-p)/(z*z-1);
  x.push(z);w.push(2/((1-z*z)*dp*dp));
 }return {x,w}
}
function integrate(fun,edges,n){
 const {x,w}=gauss(n);let s=0,c=0;
 for(let i=0;i<edges.length-1;i++){let a=edges[i],b=edges[i+1];for(let j=0;j<n;j++){let y=w[j]*(b-a)/2*fun((a+b)/2+(b-a)*x[j]/2)-c,t=s+y;c=(t-s)-y;s=t}}
 return s
}
function geom(lo,hi,n){return [0,...Array.from({length:n+1},(_,i)=>i===n?hi:lo*Math.exp(i/n*Math.log(hi/lo)))]}
function run(a){
 const m=86e-9,T=1,U=12.1,pi=Math.PI;
 function density(mm,bins,order=32){
  let h=(U-mm)/bins,nn=0,n0=0;
  for(let i=0;i<=bins;i++){let E=mm+i*h,L=Math.max(mm,E-h/2),H=Math.min(U,E+h/2),p3=e=>Math.pow(Math.max(0,(e-mm)*(e+mm)),1.5);let Ni=(p3(H)-p3(L))/(6*pi*pi*Math.expm1(E/T));nn+=Ni;if(!i)n0=Ni}
  const pmax=Math.sqrt((U-mm)*(U+mm)),pfirst=Math.sqrt(h/2*(2*mm+h/2));const int=p=>p*p/(2*pi*pi*Math.expm1(Math.hypot(p,mm)/T));
  let exact=integrate(int,geom(Math.min(mm,1e-8)*1e-4,pmax,96),order),first=integrate(int,geom(Math.min(mm,pfirst)*1e-4,pfirst,72),order);
  return {m: mm,bins,h,nodal:nn,exact,ratio:nn/exact,first_ratio:n0/first,first_sampled:n0,first_exact:first,only_first_corrected_ratio:(nn-n0+first)/exact,leading_first_bias:T*h**3/(48*pi*pi*mm)}
 }
 const replay=a.cases.map(r=>{let z=density(r.mphi,r.bins);return {...z,archived_ratio:r.false_full_thermal_number_ratio,rel_nodal:z.nodal/r.grid_phi_number-1,rel_exact:z.exact/r.direct_excited_thermal_phi_number-1,rel_first_ratio:z.first_ratio/r.false_first_cell_ratio-1}});
 const mesh=[16,64,256,1024,2048,3072,4096,8192,16384].map(n=>density(m,n));
 const first1percent=mesh.find(r=>Math.abs(r.ratio-1)<.01);
 const K=9.999751861499219e-5,pmax=Math.sqrt((K-m)*(K+m)),ds=[m,1e-10,1e-12,1e-14,1e-16,1e-18,1e-22,1e-26,1e-30,1e-34,1e-38];
 const susc=ds.map(delta=>{
  const B=p=>{let q=p*p/(Math.hypot(p,m)+m);return (1-q/(K-m))**2};
  const fun=(p,j)=>{let q=p*p/(Math.hypot(p,m)+m),b=1/Math.expm1((delta+q)/T),v=B(p);return p*p/(2*pi*pi)*(j===0?v*v*b*(1+b):v*b)};
  let c=Math.sqrt(2*m*delta),u=Math.asinh(pmax/c);
  // Independent integration in log p with explicit boundary segmentation,
  // no transformed weights used in the production discretization.
  let ref=[0,1].map(j=>integrate(p=>fun(p,j),geom(c*1e-6,pmax,180),32));
  let ref2=[0,1].map(j=>integrate(t=>fun(c*Math.sinh(t),j)*c*Math.cosh(t),Array.from({length:81},(_,i)=>u*i/80),24));
  let plain=[18,576].map(n=>[0,1].map(j=>integrate(p=>fun(p,j),[0,pmax],n)));
  let comp=[0,1].map(j=>integrate(p=>fun(p,j),geom(1e-16,pmax,20),8));
  let fine=[0,1].map(j=>integrate(p=>fun(p,j),geom(1e-16,pmax,40),12));
  let leading=T*T*(2*m)**1.5/(8*pi*Math.sqrt(delta));
  return {delta,pc:c,G00:ref[0],M0:ref[1],independent_stretch_rel:ref2.map((v,i)=>v/ref[i]-1),plain18_ratio:plain[0].map((v,i)=>v/ref[i]),plain576_ratio:plain[1].map((v,i)=>v/ref[i]),composite168_ratio:comp.map((v,i)=>v/ref[i]),composite492_ratio:fine.map((v,i)=>v/ref[i]),asymptotic_ratio:leading/ref[0]}
 });
 return {scope:"Independent numerical moment/thermodynamic checks, not microcollision solver replay, condensate or cosmology. Beyond original gap range diagnostic only; finite fixed grid cannot resolve arbitrarily small delta.",source_domain:{m,T,U,K,pmax},replay,mesh,first1percent:first1percent?.bins,asymptotic_bins_for_first_point_1percent:Math.ceil((U-m)/Math.cbrt(.01*48*pi*pi*m*replay[3].exact/T)),susc};
}
const fs=require('node:fs'); const r=run(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))); console.log(JSON.stringify(r,null,2));
