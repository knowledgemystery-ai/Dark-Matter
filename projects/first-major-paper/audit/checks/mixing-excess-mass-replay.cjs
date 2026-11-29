// Reversible direct quadrature replay of existing mixing tables; no dependencies.
function gauss(n){let x=[],w=[];for(let k=1;k<=n;k++){let z=Math.cos(Math.PI*(k-.25)/(n+.5)),dp;for(let it=0;it<30;it++){let a=1,b=z;for(let j=2;j<=n;j++){let t=((2*j-1)*z*b-(j-1)*a)/j;a=b;b=t}dp=n*(z*b-a)/(z*z-1);let h=b/dp;z-=h;if(Math.abs(h)<2e-15)break}x.push((1-z)/2);w.push(1/((1-z*z)*dp*dp))}return{x,w}}
function replay(){const zeta3=1.2020569031595943,Cm=3*Math.sqrt(3)*zeta3*Math.sqrt(Math.PI/2),rows=[];for(let [step,n] of [[.025,48],[.0125,96]]){const g=gauss(n);function quad(fun,a,b){if(b<=a)return 0;let t=0;for(let i=0;i<n;i++)t+=g.w[i]*fun(a+(b-a)*g.x[i]);return t*(b-a)}function init(eta){const c=1/Math.expm1(eta);const bose=v=>1/Math.expm1(v);const reg=v=>v<1e-3?-.5+v/12-v**3/720:bose(v)-1/v;
function localI(p){p=Math.max(0,Math.min(eta,p));const y=eta-p,Q=Math.sqrt(p);if(p<.2)return quad(q=>q*q*Math.exp(y+q*q)*Math.expm1(Math.max(0,p-q*q))/(Math.expm1(y+q*q)*Math.expm1(eta)),0,Q);return Q-Math.sqrt(y)*Math.atan(Q/Math.sqrt(y))+quad(q=>q*q*(reg(y+q*q)-c),0,Q)}
const Ic=localI(eta),a=Math.PI/(2*Ic*Math.sqrt(6)),r0=step/32;let r=r0,p=eta-r*r/6+a*r*r*r/12,Q=r*r*r/3-a*r*r*r*r/4;let rr=[0,r],pp=[eta,p],qq=[0,Q];function deriv(r,p,Q){return[-Q/(r*r),r*r*localI(p)/Ic]}
while(p>0&&r<1000){let h=Math.min(step,r/2),[a,b]=deriv(r,p,Q),[c,d]=deriv(r+h/2,p+h*a/2,Q+h*b/2),[e,f]=deriv(r+h/2,p+h*c/2,Q+h*d/2),[j,k]=deriv(r+h,p+h*e,Q+h*f);p+=h*(a+2*c+2*e+j)/6;Q+=h*(b+2*d+2*f+k)/6;r+=h;rr.push(r);pp.push(p);qq.push(Q)}if(p>0)throw Error("no edge");
function psi(t){if(t===0)return eta;let lo=0,hi=rr.length-1;while(hi-lo>1){let m=(lo+hi)>>1;if(rr[m]<=t)lo=m;else hi=m}let h=rr[hi]-rr[lo],z=(t-rr[lo])/h,dl=lo?-qq[lo]/rr[lo]**2:0,dh=-qq[hi]/rr[hi]**2;return (2*z**3-3*z*z+1)*pp[lo]+(z**3-2*z*z+z)*h*dl+(-2*z**3+3*z*z)*pp[hi]+(z**3-z*z)*h*dh}
function root(p){let lo=0,hi=rr[rr.length-1];for(let j=0;j<50;j++){let m=(lo+hi)/2;if(psi(m)>p)lo=m;else hi=m}return(lo+hi)/2}
const rt=root(0);function rad(fun,a,b){return quad(u=>{let r=a+(b-a)*u*u;return (b-a)*2*u*r*r*fun(r)},0,1)}
const N=rad(r=>localI(psi(r)),0,rt),Qt=N/Ic;
function ratio(F){const L=Math.log1p(1/F),Lf=Math.log1p(1/(F+c)),rf=root(Math.max(0,eta-Lf));let Di=quad(u=>u*u*(1/Math.expm1(u)-F),0,L)/(2*zeta3);
let Df=rad(r=>{let y=eta-psi(r),qmax=Math.sqrt(Math.max(0,Lf-y));return qmax-Math.sqrt(y)*Math.atan(qmax/Math.sqrt(y))+quad(q=>q*q*(reg(y+q*q)-(F+c)),0,qmax)},0,rf)/N;
let tail=0;for(let k=1;k<100000;k++){let term=Math.exp(-k*L)*(L*L/k+2*L/k**2+2/k**3);tail+=term;if(term<1e-19*Math.max(tail,1e-100))break}let defi=(F*L**3/3+tail)/(2*zeta3);
let deff=(rad(r=>{let p=Math.max(0,psi(r)),y=eta-p,ql=Math.sqrt(Math.max(0,Lf-y)),qh=Math.sqrt(p);return F*ql**3/3+quad(q=>q*q*Math.exp(y+q*q)*Math.expm1(Math.max(0,p-q*q))/(Math.expm1(y+q*q)*Math.expm1(eta)),ql,qh)},0,rf)+rad(r=>localI(psi(r)),rf,rt))/N;
if(F<.01){Di=1-defi;Df=1-deff}return{F,Di,Df,ratio:Df/Di,deficit_i:defi,deficit_f:deff,difference:defi-deff,complement_error_i:Di+defi-1,complement_error_f:Df+deff-1}}
return{eta,Ic,rt,Qt,leading_margin:4*Ic/Math.sqrt(Math.PI)*Qt/Cm,ratio}}
for(let eta of [.5,1,2,4,6]){let h=init(eta);let thresholds=[1e-8,1e-3,1,10,100].map(F=>h.ratio(F));rows.push({step,n,eta,Ic:h.Ic,rt:h.rt,Qt:h.Qt,leading_margin:h.leading_margin,thresholds})}}return rows}
console.log(JSON.stringify(replay(),null,2));
