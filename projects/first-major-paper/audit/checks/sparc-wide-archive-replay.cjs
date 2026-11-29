// node script archived-fit.json MassModels.mrt SPARC.mrt
function auditArchive(raw,massText,metaText){
 const o=JSON.parse(raw),data={},metadata={},sum=x=>x.reduce((s,v)=>s+v,0),label=c=>c.kind+(c.mass_eV===null?"":"_"+c.mass_eV);
 for(const l of massText.split(/\r?\n/)){let a=l.trim().split(/\s+/);if(a.length===10&&a.slice(1).every(v=>Number.isFinite(Number(v))))(data[a[0]]??=[]).push(a.slice(1).map(Number))}
 for(const v of Object.values(data))v.sort((a,b)=>a[1]-b[1]);
 for(const l of metaText.split(/\r?\n/)){let a=l.trim().split(/\s+/);if(!data[a[0]]||a.length<19)continue;let n=a.slice(1,18).map(Number);if(n.every(Number.isFinite))metadata[a[0]]={distance:n[1],de:n[2],inc:n[4],ie:n[5],Q:n[16]}}
 if(Object.keys(data).length!==175||sum(Object.values(data).map(v=>v.length))!==3391||Object.keys(metadata).length!==175)throw Error("parse mismatch");
 const keys=Object.keys(data).sort(),qual=keys.filter(k=>metadata[k].Q<=2&&metadata[k].inc>=30),pilot=keys.slice().sort((a,b)=>a.toLowerCase()<b.toLowerCase()?-1:a.toLowerCase()>b.toLowerCase()?1:0).filter(k=>{let v=data[k],fr=v.map(a=>1-(a[4]*Math.abs(a[4])+.5*a[5]**2+.7*a[6]**2)/a[2]**2).sort((a,b)=>a-b);return v.length>=15&&fr[Math.floor(v.length/2)]>.7&&fr.every(x=>x>=0)}).slice(0,20);
 let rows=[],max={row_score_abs:0,objective_abs:0,prior_abs:0,aggregate_abs:0,analytic_model_prediction_abs_kms:0},fitCount=0,predCount=0,invalid=[],analyticCount=0,caseCount=0;
 for(const [group,g] of Object.entries(o)){if(!g.cases)continue;let sample=g.sample==="quality"?qual:pilot;
  if(JSON.stringify(sample)!==JSON.stringify(g.galaxies))throw Error("selection mismatch "+group+" "+JSON.stringify([sample,g.galaxies]));
  let cs=[];for(const c of g.cases){let rr=[],caseMax=0;caseCount++;if(Object.keys(c.rows).length!==sample.length)throw Error("galaxy count");
   for(const k of sample){let a=data[k],m=metadata[k],v=c.rows[k];if(!v.success||v.Vpred.length!==a.length)throw Error("missing fit "+k);
    fitCount++;predCount+=a.length;let train=0,test=0,nt=0,nh=0;for(let i=0;i<a.length;i++){let z=((v.Vpred[i]-a[i][2])/a[i][3])**2;if(i%4){train+=z;nt++}else{test+=z;nh++}}
    let err=Math.max(Math.abs(train-v.train),Math.abs(test-v.test));max.row_score_abs=Math.max(max.row_score_abs,err);caseMax=Math.max(caseMax,err);
    if(nt!==v.num_train||nh!==v.num_test||err>1e-8||v.Vpred.some(x=>!Number.isFinite(x)||x<=0))invalid.push([group,label(c),k,err,nt,nh]);
    let p=v.params,ml=g.prior?p[2]:.5,mb=g.prior?p[3]:.7,sd=g.prior?p[4]:0,si=g.prior?p[5]:0,pen=g.prior?((ml-.5)/.1)**2+((mb-.7)/.14)**2+sd**2+si**2:0;
    max.prior_abs=Math.max(max.prior_abs,Math.abs(pen-v.prior_penalty));max.objective_abs=Math.max(max.objective_abs,Math.abs(train+pen-v.train_objective));
    let inc=m.inc+si*m.ie,ds=1+sd*m.de/m.distance,incl=Math.sin(inc*Math.PI/180)/Math.sin(m.inc*Math.PI/180);if(ds<=.05||inc<5||inc>90+1e-9)invalid.push([group,label(c),k,"nuisance-domain",inc,ds]);
    if(c.kind==="pis"||c.kind==="burkert"){for(let i=0;i<a.length;i++){let x=a[i][1]*ds/v.R_kpc,z=c.kind==="pis"?(x<.001?x*x/3:1-Math.atan(x)/x):(x<.001?4*x*x/3-x**3:(2*Math.log1p(x)+Math.log1p(x*x)-2*Math.atan(x))/x);let velocity=Math.sqrt(v.V0_kms**2*z+ds*(a[i][4]*Math.abs(a[i][4])+ml*a[i][5]**2+mb*a[i][6]**2))*incl;max.analytic_model_prediction_abs_kms=Math.max(max.analytic_model_prediction_abs_kms,Math.abs(velocity-v.Vpred[i]));analyticCount++}}
    rr.push({k,train,test,nt,nh,pen,objective:train+pen,boundary:!!v.fit_boundary});}
   let agg={label:label(c),kind:c.kind,mass_eV:c.mass_eV,train:sum(rr.map(x=>x.train)),test:sum(rr.map(x=>x.test)),objective:sum(rr.map(x=>x.objective)),nt:sum(rr.map(x=>x.nt)),nh:sum(rr.map(x=>x.nh)),boundary:sum(rr.map(x=>+x.boundary)),row_score_max_abs:caseMax};
   max.aggregate_abs=Math.max(max.aggregate_abs,...[[agg.train,c.train_chi2],[agg.test,c.test_chi2],[agg.objective,c.objective]].map(([a,b])=>Math.abs(a-b)));
   if(agg.nt!==c.num_train||agg.nh!==c.num_test||agg.boundary!==c.boundary_count||rr.length!==c.success_count)invalid.push([group,label(c),"aggregate counts"]);cs.push({...agg,rr});}
  rows.push({group,prior:g.prior,galaxy_count:sample.length,cases:cs});
 }
 function rng(seed){return()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)/4294967296}}
 function paired(A,B){let a=A.rr,b=B.rr,d=a.map((v,i)=>{if(v.k!==b[i].k||v.nh!==b[i].nh)throw Error("paired sample");return{k:v.k,d:v.test-b[i].test,n:v.nh}}),s=sum(d.map(v=>v.d)),n=sum(d.map(v=>v.n)),rand=rng(20261129),boot=[];
  for(let j=0;j<10000;j++){let dd=0,nn=0;for(let i=0;i<d.length;i++){let v=d[Math.floor(rand()*d.length)];dd+=v.d;nn+=v.n}boot.push(dd/nn)}boot.sort((a,b)=>a-b);let q=p=>{let i=(boot.length-1)*p,j=Math.floor(i);return boot[j]+(i-j)*(boot[Math.ceil(i)]-boot[j])};
  let influence=d.slice().sort((a,b)=>Math.abs(b.d)-Math.abs(a.d)).slice(0,5);
  return{A:A.label,B:B.label,delta:s,per_point:s/n,A_wins:d.filter(v=>v.d<0).length,B_wins:d.filter(v=>v.d>0).length,tie:d.filter(v=>v.d===0).length,bootstrap_95:[q(.025),q(.975)],leave_one_galaxy_out_fixed_fit_delta:[Math.min(...d.map(v=>s-v.d)),Math.max(...d.map(v=>s-v.d))],five_largest_absolute:influence,remaining_delta_excluding_five:s-sum(influence.map(v=>v.d))}}
 let comparisons=[];for(const g of rows.filter(v=>["sparc_two_state_quality","sparc_two_state_pilot20_robust","sparc_two_state_pilot20_fine_prior"].includes(v.group))){let cs=g.cases.slice(),extra=rows.find(r=>r.group===(g.group==="sparc_two_state_quality"?"sparc_classical_quality":g.prior?"sparc_classical_pilot_prior":""));if(extra)cs.push(...extra.cases);let get=(k,m=null)=>cs.find(c=>c.kind===k&&c.mass_eV===m),best=k=>cs.filter(c=>c.kind===k).sort((a,b)=>a.objective-b.objective)[0],A=best("one"),B=best("two"),P=get("pis"),C=get("classical"),pairs=[[get("two",86),get("one",86)],[get("two",74),get("one",86)],[B,A],[A,P],[B,P],[get("burkert"),P]];if(C)pairs.push([A,C],[B,C],[C,P]);
  let loo={};for(let k of ["one","two"]){let choices=cs.filter(c=>c.kind===k),counts={};for(let i=0;i<g.galaxy_count;i++){let b=choices.slice().sort((a,b)=>(a.objective-a.rr[i].objective)-(b.objective-b.rr[i].objective))[0];counts[b.mass_eV]=(counts[b.mass_eV]||0)+1}loo[k]=counts}
  comparisons.push({group:g.group,train_selected:[A.label,B.label],paired:pairs.map(([a,b])=>paired(a,b)),leave_one_galaxy_out_train_mass_choice_counts:loo});
 }
 let pairsCheck=[];for(const g of comparisons){let orig=o.sparc_paired_diagnostic_classical.find(x=>x.sample===(g.group==="sparc_two_state_quality"?"quality":"pilot")&&x.prior===g.group.endsWith("fine_prior"));if(!orig)continue;for(const p of g.paired){let r=orig.paired.find(z=>label({kind:z.A[0],mass_eV:z.A[1]})===p.A&&label({kind:z.B[0],mass_eV:z.B[1]})===p.B);if(r)pairsCheck.push({group:g.group,A:p.A,B:p.B,delta_difference:p.delta-r.total_test_delta,win_counts_match:p.A_wins===r.A_wins&&p.B_wins===r.B_wins&&p.tie===r.tie,independent_bootstrap:p.bootstrap_95,stored_bootstrap:r.paired_galaxy_bootstrap_95pct})}}
 return{scope:"Postprocessing stored fit predictions and fixed analytic baselines, not optimization or new observational inference",data:{galaxies:Object.keys(data).length,points:sum(Object.values(data).map(v=>v.length)),quality:qual.length,pilot:pilot.length},counts:{cases:caseCount,fit_rows:fitCount,predicted_points:predCount,analytic_prediction_points:analyticCount},max_abs:max,invalid,groups:rows.map(g=>({...g,cases:g.cases.map(({rr,...c})=>c)})),comparisons,paired_checks:pairsCheck};
}
const fs=require('node:fs'); console.log(JSON.stringify(auditArchive(...process.argv.slice(2).map(p=>fs.readFileSync(p,'utf8'))),null,2));
