// Independent approximate arithmetic replay of existing Paper 15. Node.js, no dependencies.
function gauss(n) {
 const x=[],w=[];for(let k=1;k<=n;k++){let z=Math.cos(Math.PI*(k-.25)/(n+.5)),p,dp;for(let it=0;it<20;it++){let a=1,b=z;for(let j=2;j<=n;j++){let t=((2*j-1)*z*b-(j-1)*a)/j;a=b;b=t;}p=b;dp=n*(z*p-a)/(z*z-1);let h=p/dp;z-=h;if(Math.abs(h)<2e-15)break;}x.push((1-z)/2);w.push(1/((1-z*z)*dp*dp));}return {x,w};
}

function halo(model,step=.025,nq=96,eta=4) {
 const {x,w}=gauss(nq),c=1/Math.expm1(eta),d=c*(1+c),quad=model==="quadratic";
 function eos(p){p=Math.max(0,Math.min(p,eta));const y=eta-p,sq=Math.sqrt(p);let I=0,W=0;
  if(p<.2){for(let i=0;i<nq;i++){let s=p*(1-x[i]*x[i]);let f=Math.exp(eta-s)*Math.expm1(s)/(Math.expm1(eta-s)*Math.expm1(eta));if(quad)f=s<1e-5?d*(1+2*c)*s*s/2+d*(1+6*c+6*c*c)*s*s*s/6:f-d*s;I+=w[i]*x[i]*x[i]*f;W+=w[i]*f;}return [p*sq*I,sq*W/2];}
  for(let i=0;i<nq;i++){let v=y+p*x[i]*x[i],s=p-p*x[i]*x[i];let reg=v<1e-3?-.5+v/12-v*v*v/720:1/Math.expm1(v)-1/v;reg-=c+(quad?d*s:0);I+=w[i]*x[i]*x[i]*reg;W+=w[i]*reg;}
  let at=Math.atan(sq/Math.sqrt(y));return [sq-Math.sqrt(y)*at+p*sq*I,.5*(at/Math.sqrt(y)+sq*W)];
 }
 const Ic=eos(eta)[0],a=Math.PI/(2*Ic*Math.sqrt(6));const r0=step/16;let r=r0,p=eta-r*r/6+a*r*r*r/12,Q=r*r*r/3-a*r*r*r*r/4;
 const rr=[0,r],pp=[eta,p],qq=[0,Q];function deriv(r,p,Q){return [-Q/(r*r),r*r*eos(p)[0]/Ic];}
 while(p>0&&r<1000){let h=Math.min(step,r/2);let [a,b]=deriv(r,p,Q),[c,d]=deriv(r+h/2,p+h*a/2,Q+h*b/2),[e,f]=deriv(r+h/2,p+h*c/2,Q+h*d/2),[g,j]=deriv(r+h,p+h*e,Q+h*f);p+=h*(a+2*c+2*e+g)/6;Q+=h*(b+2*d+2*f+j)/6;r+=h;rr.push(r);pp.push(p);qq.push(Q);}
 if(!(p<=0&&r<1000))throw Error("edge not found");
 function interval(arr,t,descending=false){let lo=0,hi=arr.length-1;while(hi-lo>1){let m=(hi+lo)>>1;if(descending?arr[m]>t:arr[m]<t)lo=m;else hi=m;}return lo;}
 function psi(t){if(t<=0)return eta;let i=interval(rr,t),h=rr[i+1]-rr[i],z=(t-rr[i])/h,dp0=i? -qq[i]/rr[i]**2:0,dp1=-qq[i+1]/rr[i+1]**2;return (2*z**3-3*z*z+1)*pp[i]+(z**3-2*z*z+z)*h*dp0+(-2*z**3+3*z*z)*pp[i+1]+(z**3-z*z)*h*dp1;}
 function radius(s){let i=interval(pp,s,true),lo=rr[i],hi=rr[i+1];for(let k=0;k<43;k++){let m=(lo+hi)/2;if(psi(m)>s)lo=m;else hi=m;}return (lo+hi)/2;}
 const rt=radius(0);
 function Fp(s){let f=1/Math.expm1(eta-s);return f*(1+f)-(quad?d:0);}
 return {Ic,rt,Qt:qq[qq.length-1],psi,W:r=>eos(psi(r))[1]/Ic,Fp,eta,step,nq};
}

function form(H,n,ne,ng=12){
 const nodes=Array.from({length:n+1},(_,i)=>H.rt*(i/n)**2),N=n+1,A=Array.from({length:N},()=>Array(N).fill(0)),B=A.map(r=>r.slice()),Bl=A.map(r=>r.slice()),M=A.map(r=>r.slice());const G=gauss(ng),E=gauss(ne);
 for(let i=0;i<n;i++){
  let a=nodes[i],b=nodes[i+1],h=b-a,k=(b*b*b-a*a*a)/(3*h*h);A[i][i]+=k;A[i+1][i+1]+=k;A[i][i+1]-=k;A[i+1][i]-=k;
  for(let j=0;j<ng;j++){let u=G.x[j],r=a+h*u,w=h*G.w[j],v=[1-u,u],W=H.W(r);for(let l=0;l<2;l++)for(let m=0;m<2;m++){Bl[i+l][i+m]+=w*r*r*W*v[l]*v[m];M[i+l][i+m]+=w*v[l]*v[m];}}
 }
 A[n][n]+=H.rt;
 for(let k=0;k<ne;k++){let u=E.x[k],s=H.eta*(1-u*u),wE=E.w[k]*2*H.eta*u*H.Fp(s)/(2*H.Ic);
  let lo=0,hi=H.rt;for(let j=0;j<43;j++){let m=(lo+hi)/2;if(H.psi(m)>s)lo=m;else hi=m;}let rs=(hi+lo)/2;
  let mean=Array(N).fill(0),total=0;for(let i=0;i<n&&nodes[i]<rs;i++){let a=nodes[i],b=Math.min(rs,nodes[i+1]),h=b-a;for(let j=0;j<ng;j++){// transform last segment to resolve sqrt turning-point weight
   let u=G.x[j],r,w;if(b===rs){r=b-h*u*u;w=G.w[j]*2*h*u;}else{r=a+h*u;w=G.w[j]*h;}
   let t=(r-a)/(nodes[i+1]-a),v=[1-t,t],fac=w*r*r*Math.sqrt(Math.max(0,H.psi(r)-s));total+=fac;for(let l=0;l<2;l++){mean[i+l]+=fac*v[l];for(let m=0;m<2;m++)B[i+l][i+m]+=wE*fac*v[l]*v[m];}
  }}
  if(!(total>0))throw Error("empty energy shell");
  for(let i=0;i<N;i++)if(mean[i]!==0)for(let j=0;j<N;j++)if(mean[j]!==0)B[i][j]-=wE*mean[i]*mean[j]/total;
 }
 function largest(a,b,drop=0){
  let A=a.slice(drop).map(r=>r.slice(drop)),B=b.slice(drop).map(r=>r.slice(drop)),N=A.length,diag=[],sub=[];diag[0]=Math.sqrt(A[0][0]);for(let i=1;i<N;i++){sub[i]=A[i][i-1]/diag[i-1];diag[i]=Math.sqrt(A[i][i]-sub[i]**2);}
  function mul(m,x){return m.map(r=>r.reduce((s,v,i)=>s+v*x[i],0));}
  function dot(a,b){return a.reduce((s,v,i)=>s+v*b[i],0);}
  function solve(y){let z=[y[0]/diag[0]];for(let i=1;i<N;i++)z[i]=(y[i]-sub[i]*z[i-1])/diag[i];let x=Array(N);x[N-1]=z[N-1]/diag[N-1];for(let i=N-2;i>=0;i--)x[i]=(z[i]-sub[i+1]*x[i+1])/diag[i];return x;}
  let x=Array.from({length:N},(_,i)=>Math.cos(i*.19)+.3*Math.sin(i*.73)),q=0,prev=Infinity,iter=0;
  for(;iter<1500;iter++){let y=solve(mul(B,x)),norm=Math.sqrt(dot(y,mul(A,y)));x=y.map(v=>v/norm);q=dot(x,mul(B,x))/dot(x,mul(A,x));if(Math.abs(q-prev)<1e-13)break;prev=q;}
  let bx=mul(B,x),ax=mul(A,x),res=bx.map((v,i)=>v-q*ax[i]);let dual=Math.sqrt(Math.max(0,dot(res,solve(res))));
  return {quotient:q,iterations:iter+1,dual_residual:dual};
 }
 const radial=largest(A,B),unprojected=largest(A,Bl);
 function sector(l){let Al=A.map((r,i)=>r.map((v,j)=>v+l*(l+1)*M[i][j]));Al[n][n]+=l*H.rt;return largest(Al,Bl,1);}
 return {n,ne,ng,radial,unprojected,l1:sector(1),l2:sector(2),partition_constant_projection_residual:Math.max(...B.map(r=>Math.abs(r.reduce((a,b)=>a+b,0))))};
}

function replay(){let rows=[];for(let [model,step,n,ne] of [["linear",.025,48,128],["linear",.0125,96,256],["quadratic",.025,48,128],["quadratic",.0125,96,256]]){let H=halo(model,step,96);rows.push({model,step,Ic:H.Ic,rt:H.rt,...form(H,n,ne)});}return rows;}
console.log(JSON.stringify(replay(),null,2));
