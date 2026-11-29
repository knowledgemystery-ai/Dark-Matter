// Usage: node replay.cjs <directory containing eight pinned source JSON files>
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const pinned=[
  {
    "name": "native-fine-transfer-azimuth-alias-bound-2026-11-28.json",
    "blob": "144d2b86b737bf4e3eead5ab69d26cb09ccb5af2"
  },
  {
    "name": "native-fine-transfer-quadratic-azimuth-bound-2026-11-28.json",
    "blob": "c285f84d7470e7e7930ae15ddb843dd595e0ecd2"
  },
  {
    "name": "native-fine-transfer-azimuth-interpolation-2026-11-28.json",
    "blob": "0dec64aab943d4534235d31fc09db6f415be43c3"
  },
  {
    "name": "transfer-p2-az34-q4-2026-11-28.json",
    "blob": "62aa0c50773ec5b3faa903ab59719e6d08dce9ab"
  },
  {
    "name": "transfer-p227-az34-q4-2026-11-28.json",
    "blob": "41ea5145d3bc3c80a8e0b9fed5e159ec5765b866"
  },
  {
    "name": "native-fine-transfer-continuous-azimuth-panel-2-2026-11-28.json",
    "blob": "e78dc2c435ca065894eec3fab11286a81c998ea3"
  },
  {
    "name": "native-fine-transfer-continuous-azimuth-panel-227-2026-11-28.json",
    "blob": "618f50c58bd882bcf493eb20598af1c3d20e8ded"
  },
  {
    "name": "fine-native-three-node-az34-angle-budget-2026-11-28.json",
    "blob": "c4f6fdef4550c3570b71542c229964912c50ea1a"
  }
];
function verify(files){
 const [old,quad,can,st2,st227,co2,co227,budget]=files.map(x=>x.data);
 const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
 function q(a,b=1n){a=BigInt(a);b=BigInt(b);let d=gcd(a,b);return [a/d,b/d]}
 const add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
 function num(a){let v=a[0].toString(),w=a[1].toString();return Number(v.slice(0,16))/Number(w.slice(0,16))*10**(Math.max(0,v.length-16)-Math.max(0,w.length-16))}
 const one=q(1),rr=q(77,200),rb=q(30800,45929),j=32;
 const klo=q(1499999,1000000000),khi=q(1500001,1000000000),wlo=q(230419,100000000),whi=q(230421,100000000),mlo=q(2999999,1000000000);
 const C=div(add(pow(whi,2),neg(pow(klo,2))),q(2)),D=add(pow(wlo,2),neg(pow(div(C,mlo),2)));
 if(!(lt(C,mul(wlo,mlo))&&lt(q(0),D)&&lt(pow(khi,2),mul(pow(rb,2),D))&&lt(pow(khi,2),mul(pow(rb,2),pow(wlo,2)))))throw Error("rational box");
 const ratios=[num(div(khi,wlo)),num(khi)/Math.sqrt(num(D))],rbar=num(rb);
 if(!(old.k>=num(klo)&&old.k<=num(khi)&&old.omega>=num(wlo)&&old.omega<=num(whi)&&old.daughter_mass>=num(mlo)))throw Error("pole");
 const comb=n=>BigInt(n*(n-1)*(n-2)/6);
 function bound(n,d){let l=n-d;const term=k=>mul(q(comb(k+l+3)*comb(k+3)),pow(rr,2*k+l));let s=q(0);for(let k=0;k<j;k++)s=add(s,term(k));let tk=mul(pow(rr,2),mul(q(j+l+4,j+l+1),q(j+4,j+1))),tl=mul(rr,q(l+4,l+1));if(!lt(tk,one)||!lt(tl,one))throw Error("tail");s=add(s,div(term(j),add(one,neg(tk))));return div(mul(mul(q(2),pow(add(one,rb),4)),mul(pow(add(one,pow(rr,2)),4),s)),add(one,neg(tl)))}
 const rows=[...old.rows.map(x=>[x.azimuth_order,8,x.upper_relative_alias_bound,x.certifies_azimuth_below_3e_minus_5]),...quad.rows.map(x=>[x.full_azimuth_order,2,x.bound,x.certifies_3e_minus_5_azimuth_only])].map(([n,d,arch,pass])=>{let z=bound(n,d),a=num(z),gate=lt(z,q(3,100000));if(a>arch*(1+1e-13)||gate!==pass)throw Error("bound");return {n,d,arch,recomputed_upper_approx:a,pass:gate}});
 const rel=(a,b)=>Math.abs(a-b)/Math.max(Math.abs(a),Math.abs(b),1e-65),maxRel=(a,b)=>Math.max(...a.flat().map((x,i)=>rel(x,b.flat()[i]))),sum=a=>Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>a.reduce((s,b)=>s+b[i][j],0)));
 const panels=[[st2,co2],[st227,co227]].map(([s,c])=>{if(JSON.stringify(s.span)!==JSON.stringify(c.q)||JSON.stringify(s.order.slice(0,3))!==JSON.stringify(c.outer_orders)||s.node_terms.some((x,i)=>x.q!==c.node_terms[i].q||x.q_weight!==c.node_terms[i].weight))throw Error("coordinates");let S=sum(s.node_terms.map(x=>x.q_node_coefficients)),C=sum(c.node_terms.map(x=>x.coefficients)),charged=t=>t[0].map((x,i)=>(s.omega-s.mass)*x-t[2][i]),a=maxRel(S,s.number_scalar_and_centered_coefficients),b=maxRel(C,c.coefficients),m=maxRel(S,C),ch=maxRel(charged(S),charged(C));if(Math.max(a,b)>1e-14||m>3e-5||ch>3e-5||rel(m,c.maximum_moment_relative_difference)>1e-10||rel(ch,c.maximum_charged_relative_difference)>1e-10)throw Error("panel");return {panel:s.panel,stock_sum_defect:a,continuous_sum_defect:b,between_moments:m,between_charged:ch,node_count:s.node_terms.length}});
 const harmonics=can.map(x=>{let z=x.extended.denominator_cleared_coefficients;return z.slice(3).reduce((s,v)=>s+Math.abs(v),0)/Math.abs(z[0])});if(harmonics.some((x,i)=>rel(x,quad.extended_canary_high_harmonic_residues_normalized_to_constant[i])>1e-12))throw Error("harmonics");
 function moments(r,s){let u=Math.sqrt((1-r)*(1+r)),v=Math.sqrt((1-s)*(1+s)),du=-r/u,dv=-s/v,A=1+u*v+r*s,H=u+v,G=A/(u*v*H),ar=du*v+s,as=u*dv+r,gr=ar/A-du/u-du/H,gs=as/A-dv/v-dv/H,crs=(du*dv+1)/A-ar*as/(A*A)+du*dv/(H*H),m2=G*(gr*gs+crs),m1=-G*(gr+gs)/2-(r+s)*m2/2,m0=G-(r+s)*m1-r*s*m2;return [m0,m1,m2]}
 let mx=0,mx34=0,controls=0;
 for(let r of [-rbar,-.6,-.2,0,.2,.6,rbar])for(let s of [-rbar,-.6,-.2,0,.2,.6,rbar,r+1e-12].filter(x=>Math.abs(x)<=rbar)){let M=moments(r,s),direct=[0,0,0],sample=[0,0,0];for(let [n,out] of [[8192,direct],[34,sample]])for(let k=0;k<n;k++){let t=Math.cos(2*Math.PI*(k+.5)/n),w=1/((1+r*t)**2*(1+s*t)**2);out[0]+=w/n;out[1]+=t*w/n;out[2]+=t*t*w/n}for(let [a,c] of [[-1,0],[0,0],[1,0],[.37,.01],[-.4,2]]){let f=v=>v[2]-2*a*v[1]+(a*a+c)*v[0],x=f(M),y=f(direct),z=f(sample);mx=Math.max(mx,rel(x,y));mx34=Math.max(mx34,Math.abs(z-y)/y);controls++}}
 if(mx>1e-11||mx34>quad.rows.find(x=>x.full_azimuth_order===34).bound)throw Error("continuous");
 const signed=budget.signed_ledger_by_candidate_order.map(x=>Object.fromEntries(Object.entries(x).map(([k,z])=>{let [lo,hi]=z.azimuth_only_interval;if(!(lo<=z.estimate&&z.estimate<=hi&&Math.sign(lo)===Math.sign(hi)&&Math.sign(lo)===z.sign_from_bound))throw Error("sign");return [k,{sign:z.sign_from_bound,interval:[lo,hi],relative:z.upper_relative_error_to_exact_signed_value}]})));
 const sigma=[1e-200,2,1e200].map(s=>({sigma:s,old_loglike:String(-.5*Math.log(2*Math.PI*s*s)),stable_loglike:-.5*Math.log(2*Math.PI)-Math.log(s)}));
 return {ratio_limits:ratios,rbar,exact_rational_box:true,tail_k_cutoff:j,rows,harmonics,panels,synthetic_quadratic_controls:controls,maximum_closed_vs_8192:mx,maximum_n34_vs_8192:mx34,signed_receipt_intervals:signed,sigma_zero_residual_control:sigma,source:files.map(x=>({name:x.name,blob:x.sha})),limits:"Exact rational majorant and stored panel arithmetic; synthetic direct angular integration. No physical spinor/outer-grid rerun, raw full candidate archive replay or independent reviewer acceptance."};
}
const root=process.argv[2];if(!root)throw Error('Provide source directory');const files=pinned.map(x=>{const b=fs.readFileSync(path.join(root,x.name));const h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(h!==x.blob)throw Error('Wrong Git blob: '+x.name);return {name:x.name,sha:h,data:JSON.parse(b)}});console.log(JSON.stringify(verify(files),null,2));
