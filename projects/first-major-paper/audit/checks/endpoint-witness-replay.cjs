// Reproduce in Node.js: node endpoint-witness-replay.cjs /path/to/kinetics/results
// Standalone, no npm dependencies. Read existing pinned source files, no network.
function decode64(s){
 const a="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/",map=Object.fromEntries([...a].map((c,i)=>[c,i])),out=[];let n=0,v=0;
 for(const c of s.replace(/\s/g,"").replace(/=+$/,"")){if(map[c]===undefined)throw Error("base64");v=(v<<6)|map[c];n+=6;if(n>=8){n-=8;out.push((v>>>n)&255);}}
 return Uint8Array.from(out);
}

function crc32(a){let crc=~0;for(const v of a){crc^=v;for(let k=0;k<8;k++)crc=(crc>>>1)^((crc&1)?0xedb88320:0);}return (~crc)>>>0;}

function sha256(a){
 const K=[0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2];
 const h=[0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19], n=Math.ceil((a.length+9)/64)*64, p=new Uint8Array(n),dv=new DataView(p.buffer);p.set(a);p[a.length]=128;dv.setUint32(n-8,Math.floor(a.length*8/4294967296));dv.setUint32(n-4,a.length*8);const rr=(x,n)=>(x>>>n)|(x<<(32-n));const w=new Uint32Array(64);
 for(let i=0;i<n;i+=64){for(let j=0;j<16;j++)w[j]=dv.getUint32(i+4*j);for(let j=16;j<64;j++){let x=w[j-15],y=w[j-2];w[j]=(w[j-16]+(rr(x,7)^rr(x,18)^(x>>>3))+w[j-7]+(rr(y,17)^rr(y,19)^(y>>>10)))>>>0;}let [A,B,C,D,E,F,G,H]=h;for(let j=0;j<64;j++){let t1=(H+(rr(E,6)^rr(E,11)^rr(E,25))+((E&F)^(~E&G))+K[j]+w[j])>>>0,t2=((rr(A,2)^rr(A,13)^rr(A,22))+((A&B)^(A&C)^(B&C)))>>>0;H=G;G=F;F=E;E=(D+t1)>>>0;D=C;C=B;B=A;A=(t1+t2)>>>0;}[A,B,C,D,E,F,G,H].forEach((x,j)=>h[j]=(h[j]+x)>>>0);}
 return h.map(x=>x.toString(16).padStart(8,"0")).join("");
}

function gunzip(a){
 if(a[0]!==31||a[1]!==139||a[2]!==8||a[3]!==0)throw Error("expected single standard gzip member, flags 0");
 const footer=new DataView(a.buffer,a.byteOffset+a.length-8,8),expected=footer.getUint32(4,true);
 if(expected>20e6)throw Error("size cap");
 const out=new Uint8Array(expected);let pos=10*8,k=0;
 function bits(n){if(pos+n>(a.length-8)*8)throw Error("truncated deflate");let v=0;for(let i=0;i<n;i++,pos++)v|=((a[pos>>3]>>(pos&7))&1)<<i;return v;}
 function huff(lens){let counts=Array(16).fill(0),next=Array(16).fill(0),tables=Array.from({length:16},()=>new Map());for(const l of lens){if(l>15)throw Error("huff length");if(l)counts[l]++;}let code=0;for(let l=1;l<=15;l++){code=(code+counts[l-1])*2;next[l]=code;if(code+counts[l]>(1<<l))throw Error("oversubscribed tree");}for(let i=0;i<lens.length;i++){let l=lens[i];if(l)tables[l].set(next[l]++,i);}return tables;}
 function symbol(h){let c=0;for(let l=1;l<=15;l++){c=2*c+bits(1);if(h[l].has(c))return h[l].get(c);}throw Error("bad symbol");}
 function put(v){if(k>=out.length)throw Error("output overflow");out[k++]=v;}
 const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
 let final=0;while(!final){final=bits(1);let ty=bits(2);if(ty===0){pos=(pos+7)&~7;const len=bits(16);if((len^bits(16))!==65535)throw Error("stored length");for(let i=0;i<len;i++)put(bits(8));continue;}
 let lh,dh;
 if(ty===1){lh=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));dh=huff(Array(32).fill(5));}
 else if(ty===2){let nl=bits(5)+257,nd=bits(5)+1,nc=bits(4)+4;const order=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15],cl=Array(19).fill(0);for(let i=0;i<nc;i++)cl[order[i]]=bits(3);const ch=huff(cl),lens=[];while(lens.length<nl+nd){let t=symbol(ch);if(t<16)lens.push(t);else {if(t===16&&!lens.length)throw Error("no previous code");let count=t===16?bits(2)+3:t===17?bits(3)+3:bits(7)+11;let value=t===16?lens[lens.length-1]:0;for(let i=0;i<count;i++)lens.push(value);}if(lens.length>nl+nd)throw Error("code length overflow");}lh=huff(lens.slice(0,nl));dh=huff(lens.slice(nl));}else throw Error("reserved block");
 while(true){let s=symbol(lh);if(s<256){put(s);continue;}if(s===256)break;let j=s-257;if(j>=lb.length)throw Error("length symbol");let len=lb[j]+bits(le[j]),d=symbol(dh);if(d>=db.length)throw Error("distance symbol");let dist=db[d]+bits(de[d]);if(dist>k)throw Error("invalid backref");for(let i=0;i<len;i++)put(out[k-dist]);}
 }
 if(k!==expected||crc32(out)!==footer.getUint32(0,true))throw Error("gzip integrity");
 let s="";for(let i=0;i<out.length;i+=16384)s+=String.fromCharCode(...out.subarray(i,i+16384));return JSON.parse(s);
}

function sum(xs){let s=0,c=0;for(const x of xs){let y=x-c,t=s+y;c=(t-s)-y;s=t;}return s;}

function solvePivot(a,b){let m=a.map((r,i)=>[...r,b[i]]),n=b.length;for(let k=0;k<n;k++){let j=k;for(let i=k+1;i<n;i++)if(Math.abs(m[i][k])>Math.abs(m[j][k]))j=i;[m[k],m[j]]=[m[j],m[k]];if(Math.abs(m[k][k])<1e-16)throw Error("singular");for(let i=k+1;i<n;i++){let f=m[i][k]/m[k][k];for(let t=k;t<=n;t++)m[i][t]-=f*m[k][t];}}let x=Array(n).fill(0);for(let i=n-1;i>=0;i--)x[i]=(m[i][n]-sum(x.slice(i+1).map((v,j)=>v*m[i][i+1+j])))/m[i][i];return x;}

function analyze(x,radial,orig){
 const e=x.endpoint_profile,q=e.comoving_pivots,v=e.control_volume,free=e.reference_grid_occupation,live=free.map((f,i)=>f+e.trajectories[0].cell_number_increment[i]/v[i]),frozen=free.map((f,i)=>f+e.frozen_trajectory.cell_number_increment[i]/v[i]),m=e.fermion_mass, p=q.map(q=>e.dark_chart_D0*q*Math.exp(-e.terminal_expansion)),E=p.map(p=>Math.hypot(m,p)),A=[p.map(()=>1),p.map((p,i)=>p*p/(E[i]+m)),p.map((p,i)=>p*p/E[i]),p.map((p,i)=>p*p/(E[i]*E[i]))];
 if(x.radial!==radial||x.q_max!==64||x.channels!=="both"||JSON.stringify(x.multipliers)!=="[1]"||!live.every((f,i)=>f>0&&f<1&&(i===0||q[i]>q[i-1])&&v[i]>0))throw Error("profile identity/positivity");
 const bands=[[.7,1.5],[1.8,3],[3.4,4.8],[5.5,8.5],[16,38]];
 const B=bands.map(([a,b])=>q.map((q,i)=>{let u=Math.max(0,Math.min(1,(q-a)/(b-a)));return live[i]*16*(u*(1-u))**2;}));
 const dot=(a,b)=>sum(a.map((x,i)=>x*b[i]*v[i]));
 const L=A.map(a=>B.map(b=>dot(a,b))),rowScale=L.map(r=>Math.max(...r.map(Math.abs))),colScale=B.map((_,j)=>Math.max(...L.map((r,i)=>Math.abs(r[j]/rowScale[i]))));
 const M=L.map((r,i)=>r.map((x,j)=>x/rowScale[i]/colScale[j]));
 const z=solvePivot(M.map(r=>r.slice(0,4)),M.map(r=>-r[4]));z.push(1);let d=z.map((z,i)=>z/colScale[i]);const sc=.05/Math.max(...d.map(Math.abs));d=d.map(x=>sc*x);
 const delta=q.map((_,i)=>sum(B.map((b,j)=>d[j]*b[i]))),minus=live.map((f,i)=>f-delta[i]),plus=live.map((f,i)=>f+delta[i]);
 const valid=[minus,plus].every(w=>w.every((f,i)=>f>0&&f<1&&(i===0||f<w[i-1])));
 const residual=Math.max(...A.map(a=>Math.abs(dot(a,delta))/sum(a.map((x,i)=>Math.abs(x*delta[i]*v[i])))));
 const relMoment=Math.max(...A.flatMap(a=>[minus,plus].map(w=>Math.abs(dot(a,w)-dot(a,live))/Math.abs(dot(a,live)))));
 const amplitude=Math.max(...delta.map((x,i)=>Math.abs(x/live[i])));
 const warm=q.map(q=>{let o=e.dark_chart_D0*q*Math.exp(-e.observable_expansion);return o*o/(Math.hypot(m,o)+m)/(1+Math.exp(-Math.log(Math.max(q,1e-200)/32)/.18));});
 const half=dot(warm,delta),incr=dot(warm,live.map((f,i)=>f-free[i])),fb=dot(warm,live.map((f,i)=>f-frozen[i])),ab=dot(warm,live),computed=[half,half/incr,half/Math.abs(fb),half/ab],reference=[orig.warm_half_spread,orig.warm_half_spread_over_live_increment,orig.warm_half_spread_over_abs_live_minus_frozen,orig.warm_half_spread_over_absolute_warm],reldiff=computed.map((v,i)=>Math.abs(v/reference[i]-1));
 const maxCoeffDiff=Math.max(...d.map((v,i)=>Math.abs(v-orig.coefficients[i])));
 if(!valid||amplitude>0.05*(1+2e-13)||residual>=2e-12||relMoment>=3e-15||Math.max(...reldiff)>1e-8||maxCoeffDiff>1e-10)throw Error("witness replay acceptance: "+JSON.stringify({valid,amplitude,residual,relMoment,reldiff,maxCoeffDiff}));
 return {radial,nodes:q.length,coefficients:d,max_abs_coefficient_difference:maxCoeffDiff,monotone_interior:valid,maximum_relative_nodal_perturbation:amplitude,maximum_relative_full_moment_residual:relMoment,maximum_scaled_null_residual:residual,warm_half_spread:half,warm_half_spread_over_live_increment:computed[1],warm_half_spread_over_abs_live_minus_frozen:computed[2],warm_half_spread_over_absolute_warm:computed[3],relative_difference_from_archived_four_warm_metrics:reldiff,denominators:{live_increment:incr,live_minus_frozen:fb,absolute_warm:ab}};
}
const fs=require("node:fs"),path=require("node:path");
const dir=process.argv[2];if(!dir)throw Error("Supply pinned kinetics/results directory");
if(sha256(Uint8Array.from([97,98,99]))!=="ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")throw Error("SHA256 known vector");
const receipt=JSON.parse(fs.readFileSync(path.join(dir,"fd-portal-endpoint-moment-null-witness-2026-11-29.json"),"utf8"));
const rows=[512,1024].map((n,i)=>{const raw=new Uint8Array(fs.readFileSync(path.join(dir,"fd-portal-nonthermal-endpoint-profile-"+n+"-32-2026-11-29.json.gz")));const hash=sha256(raw);if(hash!==receipt.rows[i].input_sha256)throw Error("SHA256 mismatch");return {...analyze(gunzip(raw),n,receipt.rows[i]),input_sha256:hash};});
console.log(JSON.stringify({rows},null,2));
