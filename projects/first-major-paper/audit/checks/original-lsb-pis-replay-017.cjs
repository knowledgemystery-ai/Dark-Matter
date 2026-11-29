// Round017 replay. Usage: node original-lsb-pis-replay-017.cjs RCsmooth.0701.dat
// Obtain original bytes from https://astroweb.case.edu/ssm/data/RCsmooth.0701.dat.
// Source contains a commented '# F583-1' group header, deliberately recognized.
const fs=require('node:fs');
const src=fs.readFileSync(process.argv[2],'utf8');
const ids=["F563-1","F568-3","F571-8","F579-V1","F583-1","F583-4","F730-V1","UGC-4115","UGC-5750","UGC-11454","UGC-11557","UGC-11583","UGC-11616","UGC-11648","UGC-11819","ESO-0840411","ESO-1870510","ESO-2060140","ESO-3020120","ESO-3050090","ESO-4250180","ESO-4880049"];
const expected=[{"name":"F563-1","N":10,"red":0.08562773450966385},{"name":"F568-3","N":11,"red":0.5234292412344517},{"name":"F571-8","N":13,"red":1.5180830961856513},{"name":"F579-V1","N":14,"red":0.026351489787502073},{"name":"F583-1","N":17,"red":0.03696128697605592},{"name":"F583-4","N":9,"red":0.330196399210021},{"name":"F730-V1","N":8,"red":0.097996513078713},{"name":"UGC-4115","N":13,"red":0.0036556433813166034},{"name":"UGC-5750","N":11,"red":0.15564190632245312},{"name":"UGC-11454","N":12,"red":0.42282413100078936},{"name":"UGC-11557","N":10,"red":0.05246525537557981},{"name":"UGC-11583","N":10,"red":0.10510716961168609},{"name":"UGC-11616","N":13,"red":0.13998825368576429},{"name":"UGC-11648","N":22,"red":3.809180439134187},{"name":"UGC-11819","N":15,"red":0.3045327153759643},{"name":"ESO-0840411","N":9,"red":0.06781132045577636},{"name":"ESO-1870510","N":11,"red":0.028547619694307167},{"name":"ESO-2060140","N":15,"red":0.1065939446135877},{"name":"ESO-3020120","N":11,"red":0.03485496893317579},{"name":"ESO-3050090","N":16,"red":0.04928537586266104},{"name":"ESO-4250180","N":8,"red":0.08801486548523861},{"name":"ESO-4880049","N":11,"red":0.016541110251979844}];
const groups={};let current;
for(const line of src.split(/\r?\n/)){
 const t=line.trim();const header=t.replace(/^#\s*/,'');
 if(/^(F\d+[-]?(?:\d+|V\d+)|U\d+|ESO\d+)$/i.test(header)){current=header.replace(/^U(\d+)$/,'UGC-$1').replace(/^ESO(\d+)$/,'ESO-$1');groups[current]=[];continue;}
 if(!t||t.startsWith('#')||!current)continue;
 const v=t.split(/\s+/).map(Number);
 if(v.length===7&&v.every(Number.isFinite)&&v[0]>0&&v[6]>0)groups[current].push([v[0],v[5],v[6]]);
}
function fit(rows,step=.05){
 const g=x=>x<.001?x*Math.sqrt(1/3-x*x/5+x**4/7):Math.sqrt(1-Math.atan(x)/x);
 function f(l){let R=Math.exp(l),num=0,den=0;for(const [r,v,s] of rows){let h=g(r/R);num+=h*v/s**2;den+=h*h/s**2}let A=num/den;return [rows.reduce((z,[r,v,s])=>z+((A*g(r/R)-v)/s)**2,0),R,A]}
 let best=[Infinity],L;for(let l=-12;l<=18;l+=step){let a=f(l);if(a[0]<best[0]){best=a;L=l}}
 let a=L-step,b=L+step;for(let i=0;i<100;i++){let l=(2*a+b)/3,r=(a+2*b)/3;if(f(l)[0]<f(r)[0])b=r;else a=l;}return f((a+b)/2)
}
const results=ids.map((name,i)=>{const rows=groups[name];if(!rows||rows.length!==expected[i].N)throw Error('Missing or changed source group '+name);const [chi2,R,A]=fit(rows);const reduced=chi2/(rows.length-2);return {name,N:rows.length,chi2,reduced,R,A,receipt_error:reduced-expected[i].red,grid_delta:Math.abs(chi2-fit(rows,.025)[0])}});
console.log(JSON.stringify(results,null,2));if(results.some(r=>Math.abs(r.receipt_error)>1e-10))process.exitCode=1;
