// Independent archive replay. Usage: node replay.cjs /path/to/pinned/kinetics/results
const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");
function gunzip64(s){
 const abc="ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/", bytes=[];let acc=0,nb=0;
 for(const c of s){if(c==="=")break;const v=abc.indexOf(c);if(v<0)continue;acc=(acc<<6)|v;nb+=6;if(nb>=8){nb-=8;bytes.push((acc>>nb)&255);}}
 const b=Uint8Array.from(bytes);if(b[0]!==31||b[1]!==139||b[2]!==8)throw Error("not gzip");
 let p=10;const fl=b[3];if(fl&4){const n=b[p]+256*b[p+1];p+=2+n;}for(const flag of [8,16])if(fl&flag){while(b[p++]!==0){if(p>=b.length)throw Error("header");}}if(fl&2)p+=2;
 let bit=p*8;const out=[];function bits(n){let v=0;for(let i=0;i<n;i++,bit++){if(bit>=(b.length-8)*8)throw Error("truncated deflate");v|=((b[bit>>3]>>(bit&7))&1)<<i;}return v;}
 function huff(lens){const counts=Array(16).fill(0),next=Array(16).fill(0),maps=Array.from({length:16},()=>new Map());for(const l of lens)if(l)counts[l]++;let c=0;for(let i=1;i<=15;i++){c=(c+counts[i-1])<<1;next[i]=c;}for(let i=0;i<lens.length;i++){const n=lens[i];if(n){let a=next[n]++,rev=0;for(let j=0;j<n;j++)rev=(rev<<1)|((a>>j)&1);maps[n].set(rev,i);}}return maps;}
 function sym(h){let v=0;for(let i=1;i<=15;i++){v|=bits(1)<<(i-1);if(h[i].has(v))return h[i].get(v);}throw Error("huffman symbol");}
 const lb=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258],le=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0],db=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577],de=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13];
 let final;do{final=bits(1);const type=bits(2);if(type===0){bit=(bit+7)&~7;const len=bits(16),nlen=bits(16);if((len^nlen)!==65535)throw Error("stored LEN");for(let i=0;i<len;i++)out.push(bits(8));continue;}let hl,hd;
 if(type===1){hl=huff(Array.from({length:288},(_,i)=>i<144?8:i<256?9:i<280?7:8));hd=huff(Array(32).fill(5));}
 else if(type===2){const nl=bits(5)+257,nd=bits(5)+1,nc=bits(4)+4,cl=Array(19).fill(0),ord=[16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15];for(let i=0;i<nc;i++)cl[ord[i]]=bits(3);const hc=huff(cl),ll=[];while(ll.length<nl+nd){const k=sym(hc);if(k<16)ll.push(k);else{const n=k===16?bits(2)+3:k===17?bits(3)+3:bits(7)+11,v=k===16?ll[ll.length-1]:0;if(v===undefined)throw Error("repeat");for(let j=0;j<n;j++)ll.push(v);}}if(ll.length!==nl+nd)throw Error("lengths");hl=huff(ll.slice(0,nl));hd=huff(ll.slice(nl));}
 else throw Error("reserved block");
 for(;;){const k=sym(hl);if(k<256)out.push(k);else if(k===256)break;else{const i=k-257;if(i>=lb.length)throw Error("length");const n=lb[i]+bits(le[i]),j=sym(hd);if(j>=db.length)throw Error("distance");const d=db[j]+bits(de[j]);if(d>out.length)throw Error("history");for(let z=0;z<n;z++)out.push(out[out.length-d]);}if(out.length>10000000)throw Error("size cap");}}
 while(!final);
 const u32=(i)=>(b[i]|(b[i+1]<<8)|(b[i+2]<<16)|(b[i+3]<<24))>>>0;let crc=0xffffffff;for(const v of out){crc^=v;for(let j=0;j<8;j++)crc=(crc>>>1)^((crc&1)?0xedb88320:0);}crc=(crc^0xffffffff)>>>0;if(crc!==u32(b.length-8)||out.length!==u32(b.length-4))throw Error("gzip trailer");
 let raw="";for(let i=0;i<out.length;i+=8192)raw+=String.fromCharCode(...out.slice(i,i+8192));return {s:raw,compressed_bytes:b.length,uncompressed_bytes:out.length,crc32:crc.toString(16).padStart(8,"0")};
}
function replay(raw,P){
 const must=(v,s)=>{if(!v)throw Error(s)}, [newR,matched,joined,older,lower,canary,stock,...canRows]=P,top=JSON.parse(raw[2]),card=JSON.parse(raw[3]);
 const gcd=(a,b)=>{if(a<0n)a=-a;while(b){let x=a%b;a=b;b=x}return a};
 function R(a,b=1n){let g=gcd(a,b);return[a/g,b/g]}
 function F(x){if(typeof x==="string"){let a=x.split("/");return R(BigInt(a[0]),a.length===2?BigInt(a[1]):1n)}must(Number.isFinite(x),"finite");if(x===0)return[0n,1n];const b=new DataView(new ArrayBuffer(8));b.setFloat64(0,x);let u=b.getBigUint64(0),e=Number((u>>52n)&2047n),m=u&((1n<<52n)-1n);if(e)m+=1n<<52n;let s=e?e-1023-52:-1074;if(u>>63n)m=-m;return s>=0?R(m<<BigInt(s)):R(m,1n<<BigInt(-s))}
 const add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),eq=(a,b)=>a[0]*b[1]===b[0]*a[1],cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,ss=a=>a[0]+"/"+a[1],num=a=>Number(a[0])/Number(a[1]),rel=(a,b)=>Math.abs(a/b-1),sum=a=>{let s=0,c=0;for(const x of a){const y=x-c,t=s+y;c=t-s-y;s=t}return s};
 const donor=card.endpoint_occupation[26], mass=canary.contract.scalar_mass, target=newR.n;
 must(donor>0&&eq(F(donor),F(matched.by_mesh[0].D8.constant_native_donor))&&eq(F(donor),F(matched.by_mesh[1].D8.constant_native_donor)),"raw D8 state donor");
 const mat=r=>{const c=r.record.contract,[a,b,d]=r.record.angle,q=c.q,E=Math.hypot(q,mass),x=c.weight*q*q/E;must(c.scalar_mass===mass&&q>c.bounds[0]&&q<c.bounds[1]&&c.weight>0&&[a,b,d].every(x=>Number.isFinite(x)&&x>0),"node");return [1,E,q*q/(E+mass)].map(v=>[(1+donor)*a,donor*b,a+donor*d].map(z=>x*v*z))};
 const reduce=rows=>{let v=rows.map(mat);return Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>sum(v.map(r=>r[i][j]))))};
 const diff=(a,b)=>Math.max(...a.flat().map((x,i)=>rel(x,b.flat()[i])));
 const can=reduce(canRows);must(canRows.every((r,i)=>r.record.contract.panel===152&&r.record.contract.node===i),"canary ids");
 let canErr=diff(can,stock.coeff),canReceiptErr=diff(can,canary.real_pauli_coefficients),stockErr=diff(stock.coeff,canary.independent_stock_coefficients);must(canErr<2e-12&&canReceiptErr<2e-12&&stockErr===0,"canary");
 const meshes=[],all=[];
 for(let m=0;m<2;m++){
  let rows=raw[m].trim().split("\n").map(JSON.parse),n=4*(m+1),groups=Array.from({length:8},()=>[]);must(rows.length===8*n,"row count");
  for(let i=0;i<rows.length;i++){let c=rows[i].record.contract;must(c.panel===149+Math.floor(i/n)&&c.node===i%n&&c.mesh[0]===n,"identity");groups[Math.floor(i/n)].push(rows[i])}
  const panels=groups.map(reduce),tot=reduce(rows);all.push([...panels,tot]);must(diff(tot,newR.weighted_totals[m])<1e-12,"weighted totals");
  let means=[0,1].map(j=>{let weights=rows.map(r=>{let c=r.record.contract;return c.weight*c.q*c.q/Math.hypot(c.q,mass)*r.record.angle[j]});return sum(weights.map((w,i)=>w*rows[i].record.contract.q))/sum(weights)});
  let meanErr=Math.max(...means.map((x,j)=>rel(x,(matched.by_mesh[m].D8.first_q_for_raw_and_weighted[j][0]+matched.by_mesh[m].D8.first_q_for_raw_and_weighted[j][1])/2)));must(meanErr<5e-14,"first moment");
  let net=tot.map(r=>target*r[2]-r[1]),margin=net.map((x,j)=>x/(target*tot[j][2]+tot[j][1]));must(net.every((x,j)=>x>0&&rel(x,(newR.held_weighted_observed_net_bound_by_moment[j].enclosure[0]+newR.held_weighted_observed_net_bound_by_moment[j].enclosure[1])/2)<1e-10),"held sign");
  let shapes=matched.by_mesh[m].gross_first_q_shape_intervals.flat().map(s=>[s.D4[0]-s.D2[1],s.D8[0]-s.D4[1]]);must(shapes.every(x=>x.every(y=>y>0)),"shape ordered");
  meshes.push({mesh:m+1,node_count:rows.length,weighted_totals:tot,weighted_total_max_relative_error:diff(tot,newR.weighted_totals[m]),raw_first_q:means,first_q_max_relative_error:meanErr,held_net:net,relative_cancellation_margin:margin,minimum_interval_mean_separation:Math.min(...shapes.flat())});
 }
 const drift=Math.max(...all[0].map((a,i)=>diff(a,all[1][i])));must(drift<6e-5,"paired drift");
 must(lower.contiguous_union[0]===3e-6&&lower.contiguous_union[1]===older.aperture[0]&&older.aperture[0]===newR.q[0]&&older.aperture[1]===newR.q[1]&&lower.fixed_occupation===target&&top.held_n===target&&older.charts.every(c=>c.held_occupation===target),"aperture or n");
 const upper=top.paths.filter(p=>p.q[0]===newR.q[1]);must(upper.length===3&&upper.every(p=>p.q[1]===1.5e-5),"upper coverage");
 let exact=[];for(const l of lower.levels){
  let k=l.level,old=older.charts.find(c=>c.level===k),z=upper.find(c=>c.level===k),expected=joined.by_level.find(c=>c.level===k);
  const a=l.contiguous_3to10_net_boxes,b=k===8?newR.held_weighted_observed_net_bound_by_moment.map(x=>x.exact_observed_bounds):old.weighted_held_per_moment.map(x=>x.observed_held_net),c=z.observed_moments.map(x=>x.summed_exact_rational_bounds);
  must(a.length===(k===2?1:3)&&b.length===3&&c.length===3,"moment count");
  const moments=a.map((box,j)=>{const lo=add(add(F(box[0]),F(b[j][0])),F(c[j][0])),hi=add(add(F(box[1]),F(b[j][1])),F(c[j][1]));must(cmp(lo,hi)<=0,"range ordering");let e=expected.joined[j],sign=lo[0]>0n?1:hi[0]<0n?-1:0;must(eq(lo,F(e.exact_accumulated_inputs[0]))&&eq(hi,F(e.exact_accumulated_inputs[1]))&&sign===e.strict_sign&&cmp(F(e.observed_held_box[0]),lo)<=0&&cmp(F(e.observed_held_box[1]),hi)>=0,"exact union");return{sign,exact:[ss(lo),ss(hi)],rounded:[num(lo),num(hi)],gap_relative_to_join:Math.abs((num(F(b[j][0]))+num(F(b[j][1])))/(num(lo)+num(hi)))}});
  exact.push({level:k,moments});
 }
 return {donor_from_actual_state:donor,scalar_mass_fixed:mass,common_held_n:target,canary:{direct_coefficients:can,relative_to_stock:canErr,relative_to_receipt:canReceiptErr,stock_receipt_match:stockErr},meshes,paired_weighted_drift:drift,archived_weighted_drift:newR.weighted_and_raw_max_observed_paired_drifts[0],exact_join:exact,scope:"Actual archived radial node coefficients and actual state bin 26; independent weighted reduction and exact rational receipt union. No angular integration, independent gap root or continuum/physical evolution."}
}
const provenance=[
  {
    "name": "fine-d8-last-upper-gap-nodes-mesh1-2026-11-28.jsonl.gz",
    "git_blob": "1dec7b9e40e5b30812cf972d7d6368bba82d7ec1",
    "uncompressed_bytes": 68448,
    "crc32": "a879036a"
  },
  {
    "name": "fine-d8-last-upper-gap-nodes-mesh2-2026-11-28.jsonl.gz",
    "git_blob": "b3c1243470ca8dee27398538e1637013c4fec4f4",
    "uncompressed_bytes": 136979,
    "crc32": "4444ff76"
  },
  {
    "name": "early-pole-native-d8-panel-sign-ledger-2026-11-28.json.gz",
    "git_blob": "67bef27b4f7f51bab26eeb9e82eade71abb51a41",
    "uncompressed_bytes": 49473,
    "crc32": "66207568"
  },
  {
    "name": "early-pole-cell-endpoint-fine-d8-x05-state-2026-11-28.json.gz",
    "git_blob": "a49b0f55c1cc2fa417523c92fef63747eead3f7e",
    "uncompressed_bytes": 100155,
    "crc32": "a182134f"
  },
  {
    "name": "early-pole-native-d8-last-upper-gap-only-2026-11-28.json",
    "git_blob": "36a98b3de0ef8c8790a29749e1e3916bb82bfacc"
  },
  {
    "name": "early-pole-native-d8-last-upper-gap-matched-2026-11-28.json",
    "git_blob": "1feb2e969cc3ffe9920adfb9aaa7395ea6e22f8d"
  },
  {
    "name": "early-pole-native-d8-complete-upper-union-2026-11-28.json",
    "git_blob": "0773d3f3c3163b9dee83c215333410ac6a0f1588"
  },
  {
    "name": "early-pole-native-d8-last-upper-gap-older-ledger-2026-11-28.json",
    "git_blob": "92f46a4b4714af1e54a4a25c500cc8a8ab85122f"
  },
  {
    "name": "early-pole-native-d8-8to10-joined-companion-2026-11-28.json",
    "git_blob": "52c10d1ccbcb95e057e4974a64aae5a57a6d63e2"
  },
  {
    "name": "early-pole-native-d8-last-upper-gap-canary-2026-11-28.json",
    "git_blob": "328d3f5fa5fcc06c8c0c6abd4e3564b3c8e7be57"
  },
  {
    "name": "d8-last-upper-gap-canary-nodes-2026-11-28/stock-linear.jsonl",
    "git_blob": "3a3e25d68fbb3138148bc3d5d998891ed3afedff"
  },
  {
    "name": "d8-last-upper-gap-canary-nodes-2026-11-28/upper-152-00.json",
    "git_blob": "b2d93ca89446354beff556d2a8820df894799975"
  },
  {
    "name": "d8-last-upper-gap-canary-nodes-2026-11-28/upper-152-01.json",
    "git_blob": "8da5cda170861a67820a4b21770cce032b0f882e"
  },
  {
    "name": "d8-last-upper-gap-canary-nodes-2026-11-28/upper-152-02.json",
    "git_blob": "7dfac31bad04fe0549c2e9e3b5e3aaa23cb2edda"
  },
  {
    "name": "d8-last-upper-gap-canary-nodes-2026-11-28/upper-152-03.json",
    "git_blob": "208e0b4d570059755f6848a48808cab70320d976"
  }
];
const files=provenance.map(x=>{const b=fs.readFileSync(path.join(process.argv[2],x.name));if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==x.git_blob)throw Error("blob "+x.name);return b;});
const raw=files.slice(0,4).map(b=>gunzip64(b.toString("base64")));console.log(JSON.stringify(replay(raw.map(x=>x.s),files.slice(4).map(b=>JSON.parse(b.toString("utf8")))),null,2));
