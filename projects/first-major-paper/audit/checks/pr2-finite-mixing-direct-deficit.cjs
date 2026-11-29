// Independent approximate replay, no dependencies.
function gauss(n){let x=[],w=[];for(let k=1;k<=n;k++){let z=Math.cos(Math.PI*(k-.25)/(n+.5)),dp;for(let it=0;it<30;it++){let a=1,b=z;for(let j=2;j<=n;j++){let t=((2*j-1)*z*b-(j-1)*a)/j;a=b;b=t}dp=n*(z*b-a)/(z*z-1);let h=b/dp;z-=h;if(Math.abs(h)<2e-15)break}x.push((1-z)/2);w.push(1/((1-z*z)*dp*dp))}return{x,w}}
function run(){const rows=[];for(let [dt,nq,nrad] of [[.025,48,160],[.0125,96,320]]){let Q=gauss(nq),G=gauss(12);function integ(g,fn,a,b){if(!(b>a))return 0;let s=0;for(let i=0;i<g.x.length;i++)s+=g.w[i]*fn(a+(b-a)*g.x[i]);return s*(b-a)}
const eps=.045,aa=Math.exp(-1/eps),logistic=u=>(1+aa)/(1+Math.exp((u-1)/eps)),Nprim=integ(Q,u=>u*u*logistic(u),0,1)+integ(Q,u=>u*u*logistic(u),1,5);
function pdef(tau){const qmax=1+eps*Math.log((1+aa-tau)/tau);return (tau*qmax**3/3+integ(Q,u=>u*u*logistic(u),qmax,5))/Nprim}
for(let [F,W] of [[.512,5],[7000,2],[7000,5],[7000,8]]){let lo=1e-12,hi=4;for(let i=0;i<60;i++){let d=(lo+hi)/2;if(1/Math.expm1(d)-1/Math.expm1(d+W)>F)lo=d;else hi=d}let d=(lo+hi)/2,h=1/Math.expm1(d+W),cut=d+W;
function occ(y,q){let e=y+q*q;return Math.exp(d+e)*Math.expm1(Math.max(0,W-e))/(Math.expm1(cut)*Math.expm1(d+e))}
function rho(y){y=Math.min(W,Math.max(0,y));let b=Math.sqrt(W-y);return 2*integ(Q,q=>q*q*occ(y,q),0,b)}
let n=rho(0),l=-18,y=Math.exp(2*l)/6,v=Math.exp(2*l)/3,L=[l],Y=[y],V=[v];
function rhs(l,y,v){return [v,Math.exp(2*l)*rho(y)/n-v]}
while(y<W&&l<20){let [a,b]=rhs(l,y,v),[c,e]=rhs(l+dt/2,y+dt*a/2,v+dt*b/2),[f,g]=rhs(l+dt/2,y+dt*c/2,v+dt*e/2),[j,k]=rhs(l+dt,y+dt*f,v+dt*g);y+=dt*(a+2*c+2*f+j)/6;v+=dt*(b+2*e+2*g+k)/6;l+=dt;L.push(l);Y.push(y);V.push(v)}if(y<W)throw Error("no edge");
function pot(t){let i=Math.min(L.length-2,Math.max(0,Math.floor((t-L[0])/dt))),s=(t-L[i])/(L[i+1]-L[i]),h=L[i+1]-L[i];return (2*s**3-3*s*s+1)*Y[i]+(s**3-2*s*s+s)*h*V[i]+(-2*s**3+3*s*s)*Y[i+1]+(s**3-s*s)*h*V[i+1]}
function root(e){let a=L[0],b=L[L.length-1];for(let i=0;i<55;i++){let m=(a+b)/2;if(pot(m)<e)a=m;else b=m}return (a+b)/2}
let edge=root(W);function rad(fn,a,b){let s=0,parts=Math.max(1,Math.ceil(nrad*(b-a)/(edge+18)));for(let j=0;j<parts;j++)s+=integ(G,t=>Math.exp(3*t)*fn(Math.min(W,Math.max(0,pot(t)))),a+(b-a)*j/parts,a+(b-a)*(j+1)/parts);return s}
let N=rad(rho,-18,edge),Vh=rad(y=>2/3*(W-y)**1.5,-18,edge),qneed=Math.cbrt(3*Nprim*F*Vh/N),logthr=Math.log1p(aa)-(qneed-1)/eps-Math.log1p(Math.exp(-(qneed-1)/eps));
const tests=[];for(let tau of [1e-10,1e-7,1e-4,.01,.1,.5,.9]){let level=F*tau,emax=Math.log1p(1/(level+h))-d,rootL=root(emax);
let deficit=(rad(y=>{let ql=Math.sqrt(Math.max(0,emax-y)),qh=Math.sqrt(Math.max(0,W-y));return 2/3*level*ql**3+2*integ(Q,q=>q*q*occ(y,q),ql,qh)},-18,rootL)+rad(rho,rootL,edge))/N;
let Ddirect=rad(y=>{let qh=Math.sqrt(Math.max(0,emax-y));return 2*integ(Q,q=>q*q*Math.max(0,occ(y,q)-level),0,qh)},-18,rootL)/N;
let di=pdef(tau),Df=tau<.01?1-deficit:Ddirect;
tests.push({tau,halo_deficit:deficit,initial_deficit:di,upper:level*Vh/N,deficit_bound_pass:deficit<=level*Vh/N+1e-13,halo_excess:Df,direct_excess:Ddirect,direct_complement_error:Ddirect+deficit-1,retention:(1-di)/Df});
}
rows.push({dt,nq,nrad,F,W,d,rt:Math.exp(edge),N,VoverN:Vh/N,log_threshold:logthr,tests});
}}return rows}
console.log(JSON.stringify(run(),null,2));
