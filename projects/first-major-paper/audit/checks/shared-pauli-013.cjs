function replay(){
const pi=Math.PI, pref=16/(512*pi**5), sigmoid=x=>1/(1+Math.exp(-x));
function gl(n,a,b){let z=[];for(let i=0;i<Math.ceil(n/2);i++){let x=Math.cos(pi*(i+.75)/(n+.5)),d;for(let j=0;j<30;j++){let p=1,q=0;for(let k=1;k<=n;k++){let t=q;q=p;p=((2*k-1)*x*q-(k-1)*t)/k}d=n*(x*p-q)/(x*x-1);let dx=p/d;x-=dx;if(Math.abs(dx)<2e-16)break}let w=(b-a)/((1-x*x)*d*d);z.push([(a+b+(b-a)*x)/2,w]);if(i*2!==n-1)z.push([(a+b-(b-a)*x)/2,w])}return z.sort((x,y)=>x[0]-y[0])}
function radial(m,cut,n,seg){let a=[];for(let j=0;j<seg;j++){let L=cut*j/seg,U=cut*(j+1)/seg;a.push(...gl(n,Math.sqrt(L*(L+2*m)),Math.sqrt(U*(U+2*m))))}return a}
function grid(lo,hi,n,fun){const step=(hi-lo)/n,l=Array.from({length:n+1},(_,i)=>fun(lo+i*step));return {lo,hi,n,step,l,d:Array(n+1).fill(0)}}
function idx(g,E){let z=Math.max(0,Math.min(g.n,(E-g.lo)/g.step)),i=Math.min(g.n-1,Math.floor(z));return [i,z-i]}
function val(g,E){let [i,f]=idx(g,E);return g.l[i]*(1-f)+g.l[i+1]*f}
function dep(g,E,J){let [i,f]=idx(g,E);g.d[i]+=J*(1-f);g.d[i+1]+=J*f}
function ledger(g){return {N:g.d.reduce((a,x)=>a+x,0),Q:g.d.reduce((a,x,i)=>a+x*(g.lo+i*g.step),0),S:g.d.reduce((a,x,i)=>a-x*g.l[i],0)}}
function integral({M=.1,m=0,G=.001,mv=.1,cut=12,nr=4,seg=1,nmu=4,nc=12,nphi=12,log=false},lchi,llep,gc=null,glp=null){
 let Q=0,S=0,events=0,maxE=0,minH=0, maxAff=0;let angles=gl(nc,-1,1),mu=gl(nmu,-1,1),phis=Array.from({length:nphi},(_,i)=>Math.cos(2*pi*i/nphi));
 for(let [p,wp] of radial(M,cut,nr,seg))for(let [k,wk] of radial(m,cut,nr,seg))for(let [u,wu] of mu){
  let E=Math.hypot(p,M),o=Math.hypot(k,m),tot=E+o,D=2*(E*o-p*k*u),s=M*M+m*m+D,P2=p*p+k*k+2*p*k*u,ps2=(s-(M+m)**2)*(s-(M-m)**2)/(4*s),A=2*ps2/(mv*mv);
  let ebar=tot*(s+M*M-m*m)/(2*s),long=E-ebar,trans=Math.sqrt(Math.max(0,P2*ps2/s-long*long));
  let vin=Math.sqrt(Math.max(0,D*D/4-M*M*m*m))/(E*o),rad=pref*wp*p*p*wk*k*k*wu*vin/s;
  let l1=lchi(E),l2=llep(o),f=sigmoid(l1),h=sigmoid(l2);
  for(let [x,w] of angles){let y=(x+1)*Math.log1p(2*A)/2,cm=log?1-Math.expm1(y)/A:x,t=-2*ps2*(1-cm),U=-D-t;
   let amp=2*G*G*(D*D+U*U+2*(M*M+m*m)*t);
   let aw=log?w*Math.log1p(2*A)/(2*A)*Math.exp(-y):w*(mv*mv/(mv*mv-t))**2;
   let scale=rad*aw*amp/nphi,perp=trans*Math.sqrt(Math.max(0,1-cm*cm));
   for(let cp of phis){let de=(cm-1)*long+perp*cp,Ep=E+de,op=o-de,l3=lchi(Ep),l4=llep(op),fp=sigmoid(l3),hp=sigmoid(l4);
    let affinity=l1+l2-l3-l4,F=f*h*(1-fp)*(1-hp),R=fp*hp*(1-f)*(1-h),J=affinity>=0?-F*Math.expm1(-affinity):R*Math.expm1(affinity),r=scale*J;
    Q+=r*de;S+=r*affinity;events++;maxE=Math.max(maxE,Math.abs(Ep+op-tot));minH=Math.min(minH,r*affinity);maxAff=Math.max(maxAff,Math.abs(affinity));
    if(gc){dep(gc,E,-r);dep(gc,Ep,r);dep(glp,o,-r);dep(glp,op,r)}
   }
  }
 }return {Q,S,events,maxE,minH,maxAff}
}
let rows=[],fCold=E=>-E/.9,fWarm=E=>-E,fNon=E=>-E/.9+.15*Math.exp(-E/.9),lNon=E=>-E+.05*Math.exp(-E),fHot=E=>-E/1.1;
for(let m of [0,.5]){rows.push({type:"weak_fd",M:.1,m,...integral({m},fCold,fWarm)});for(let M of [.1,.02])rows.push({type:"weak_nonthermal",M,m,...integral({M,m},fNon,lNon)});rows.push({type:"equilibrium_separate_mu",M:.1,m,...integral({m},E=>.2-E,E=>-.1-E)})}
function shared(m,bins,cut,nr,seg,nmu,nc,nphi,G,f1,f2,l){let g1=grid(.1,.1+m+2*cut,bins,f1),g2=grid(.02,.1+m+2*cut,bins,f2),gL=grid(m,.1+m+2*cut,bins,l);let opt={m,G,cut,nr,seg,nmu,nc,nphi,log:true};
let v1=integral({...opt,M:.1},E=>val(g1,E),E=>val(gL,E),g1,gL),v2=integral({...opt,M:.02},E=>val(g2,E),E=>val(gL,E),g2,gL),led=[ledger(g1),ledger(g2),ledger(gL)];return {v1,v2,ledger:led,energy_residual:led.reduce((a,b)=>a+b.Q,0),entropy_node:led.reduce((a,b)=>a+b.S,0),entropy_event:v1.S+v2.S}}
rows.push({type:"shared",...shared(0,10,12,4,1,4,8,8,.001,fNon,E=>-E/.8-.1*Math.exp(-E/.5),lNon)});
rows.push({type:"shared_equilibrium",...shared(.5,10,12,4,1,4,8,8,.001,E=>.1-E,E=>-.05-E,E=>-.08-E)});
for(let [cut,nr] of [[6,3],[6,4],[6,5],[6,6],[8,4],[10,4]])rows.push({type:"segmented_fd",cut,nr,...shared(0,24,cut,nr,cut,8,16,16,.01,fHot,fWarm,fWarm)});
for(let [nr,seg] of [[4,1],[3,6],[4,6],[5,6]])rows.push({type:"oscillatory",nr,seg,...shared(0,64,6,nr,seg,8,16,16,.01,E=>-E+.3*Math.sin(4*E),fWarm,E=>-E+.3*Math.cos(4*E))});
return rows
}
console.log(JSON.stringify(replay(),null,2));
