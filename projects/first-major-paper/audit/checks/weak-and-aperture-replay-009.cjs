// Round009 standalone independent arithmetic and numerical replays.
function replay(){
const m1=.1,m2=.02,m=.000000086,y=.001,g=4,T0=1;
const lam=(m1*m1-(m2+m)**2)*(m1*m1-(m2-m)**2), q=Math.sqrt(lam)/(2*m1), e=Math.hypot(q,m), width=y*y*((m1+m2)**2-m*m)*Math.sqrt(lam)/(16*Math.PI*m1**3);
function simpson(f,a,b,n){let sum=f(a)+f(b);for(let i=1;i<n;i++)sum+=(i%2?4:2)*f(a+(b-a)*i/n);return sum*(b-a)/(3*n)}
function moment(p,T1,n,k){
 if(p===0)return 0;
 const E=Math.hypot(p,m1), b=p*q/m1, hi=(E*e+p*q)/m1, lo=(p*p*m*m+m1*m1*e*e)/(m1*(E*e+p*q));
 const f1=1/(1+Math.exp(E/T1)), A=E*(1/T0-1/T1);
 const angular=simpson(z=>{const es=Math.exp(z),f2=1/(1+Math.exp((E-es)/T0)),bos=1/Math.expm1(es/T0);
 const F=f1*(1-f2)*(1+bos),R=(1-f1)*f2*bos;
 return (F-R)*es*(k===1?es:k===2?A:1);},Math.log(lo),Math.log(hi),n)/(2*b);
 return g*p*p/(2*Math.PI**2)*width*m1/E*angular;
}
const refs=[[-1.2954539554950007e-11,-2.670878687857882e-12],[-3.21201533941131e-11,-1.3941860432430647e-11],[-3.232104327008506e-11,-1.4382367979860587e-11]];
let rows=[];
for(const [i,pmax] of [2,8,16,32].entries()){let levels=[];for(const n of [256,512,1024]){const R=simpson(p=>moment(p,.9,n/2,0),0,pmax,n),Q=simpson(p=>moment(p,.9,n/2,1),0,pmax,n);levels.push({n,angular_n:n/2,R,Q,mean:Q/R})};let last=levels.at(-1);rows.push({pmax,levels,relative_to_archived:i<3?[last.R/refs[i][0]-1,last.Q/refs[i][1]-1]:null});}
const controls=[.9,1,1.1].map(T1=>({T1,R:simpson(p=>moment(p,T1,256,0),0,8,512),H:simpson(p=>moment(p,T1,256,2),0,8,512)}));
const contact=[.1,.01].map(eps=>({eps,contactDenominator:2/Math.sqrt(1/Math.sqrt(1-eps)-1),exactDenominator:2/Math.sqrt(Math.sqrt(1+eps)-1)}));
const mv=.03,mc=.01,gD=.1,eps=1e-5,alpha=1/137.035999084,partial=gD*gD*mv/(12*Math.PI)*(1+2*(mc/mv)**2)*Math.sqrt(1-4*(mc/mv)**2),electron=eps*eps*4*Math.PI*alpha*mv/(12*Math.PI);
return {scope:"Independent composite Simpson quadrature, direct FD/BE forward-minus-reverse factors; not source solver. pmax32 exploratory finite cutoff.",params:{m1,m2,m,y,g,T0,width},rows,controls,contact,nwa:{partial,electron,ratio:partial/electron}}}
function aperture(){
const q=4.1e-6,mp=Math.hypot(.05,.005/2),mb=Math.hypot(.06*.05,.005/2),es=Math.hypot(.0008672,q),T=.8;
function defects(p){let ep=Math.hypot(p,mp),a=Math.hypot(p-q,mb),b=Math.hypot(p+q,mb),n=mp*mp-mb*mb-q*q;return [(n-2*p*q)/(ep+b)-es,(n+2*p*q)/(ep+a)-es]}
function bisect(k){let a=0,b=4;for(let i=0;i<65;i++){let p=(a+b)/2;if(defects(p)[k]>0)a=p;else b=p}return (a+b)/2}
const pl=bisect(0),ph=bisect(1),pc=(pl+ph)/2,span=defects(pc)[1]-defects(pc)[0];
function simpson(f,a,b,n){if(b<=a)return 0;let sum=f(a)+f(b);for(let i=1;i<n;i++)sum+=(i%2?4:2)*f(a+(b-a)*i/n);return sum*(b-a)/(3*n)}
function fermi(x){return 1/(1+Math.exp(x))}
function base(p,d){let ep=Math.hypot(p,mp);return p/ep*fermi((ep-es)/T)*fermi(-(ep-es-d)/T)*Math.exp(d/(2*T))}
function integrals(shape,ratio,cut,N){
let w=span*ratio;
function node(p,which){let [lo,hi]=defects(p),a,b,dens,delta;
if(shape==="lorentz"){a=Math.atan(lo/w);b=Math.atan(hi/w);dens=z=>1/Math.PI;delta=z=>w*Math.tan(z)}
else {a=Math.max(-10,lo/w);b=Math.min(10,hi/w);dens=z=>Math.exp(-z*z/2)/Math.sqrt(2*Math.PI);delta=z=>w*z}
if(b<=a)return 0;
return simpson(z=>which==="aperture"?dens(z):base(p,delta(z))*dens(z),a,b,N);
}
const grid=[0,cut,.1,.3,1,3,pl,pc,ph];for(let h of [.01,.1,1,3,10,30,100])for(let p of [pl,pc,ph])for(let s of [-1,1])grid.push(p+s*h*(ph-pl)*ratio);
let points=[...new Set(grid.filter(p=>p>=0&&p<=cut))].sort((a,b)=>a-b);
let seed=0;
for(let i=1;i<points.length;i++)seed+=simpson(p=>node(p,"seed"),points[i-1],points[i],N);
return {center:node(pc,"aperture"),seed};
}
const narrow=simpson(p=>base(p,0),pl,ph,1024);
const rows=[];
for(let shape of ["gaussian","lorentz"])for(let ratio of [1,5])for(let cut of [1,4,12]){
let coarse=integrals(shape,ratio,cut,64),fine=integrals(shape,ratio,cut,128);
rows.push({shape,ratio,cut,midpoint:fine.center,relative_seed:fine.seed/narrow,relative_refinement:(fine.seed-coarse.seed)/fine.seed,coarse_seed:coarse.seed,fine_seed:fine.seed})
}
return {scope:"Independent direct probability-density Simpson quadrature, frozen toy regulator and constant common prefactors. Gaussian tails beyond |z|=10 omitted.",params:{q,mp,mb,es,T,pl,ph,pc,span,narrow},rows}
}
console.log(JSON.stringify({weak:replay(),aperture:aperture()},null,2));
