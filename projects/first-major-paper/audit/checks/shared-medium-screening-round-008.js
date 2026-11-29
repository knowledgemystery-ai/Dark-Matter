// Node.js: node shared-medium-screening-round-008.js shared.json certificate.json parallel.json nonparallel.json screening.json partition.json
// Exact input paths and Git blob SHAs in accompanying JSON receipt.
const fs = require('node:fs');
function replay(ds,partData){
const [shared,certificate,parallel,nonparallel,screen]=ds;
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0), add=(a,b)=>a.map((x,i)=>x+b[i]), scale=(a,s)=>a.map(x=>x*s), mat=(A,x)=>A.map(r=>dot(r,x));
const [e,m,b,P,g]=[.046,.002,.007,.36,.012],M=e+m+b,ep=Math.hypot(M,P),q2=e*(2*(m+b)+e)*(2*m+e)*(2*b+e)/(4*M*M),q=Math.sqrt(q2);
function energies(mu){let S=ep/M*q*mu+P/M*Math.hypot(m,q),F=-ep/M*q*mu+P/M*Math.hypot(b,q),t=q2*(1-mu*mu);return [Math.hypot(m,Math.sqrt(S*S+t)),Math.hypot(b,Math.sqrt(F*F+t))]}
const ee=[energies(-.38),energies(-.31)],bare=[ep,Math.min(...ee.map(r=>r[1]))*.94,Math.max(...ee.map(r=>r[1]))*1.06,...ee.map(r=>r[0])],B=[[Math.PI**2/(2*ep),0,0,0,0],[0,Math.PI**2/(2*bare[1]),Math.PI**2/(2*bare[2]),0,0]],gam=g*g/Math.PI**4, H=bare.map((_,i)=>bare.map((_,j)=>gam*B.reduce((s,r)=>s+r[i]*r[j],0)));
const cap=[.9,.8,.9,1,1],n=cap.map((v,i)=>v*[.16,.29,.31,.005,1.1][i]),a=[[-1,1,0,1,0],[-1,1,0,0,1]],d=[0,-1,1,0,0],J0=[.89,.59],grad=z=>bare.map((v,i)=>v+gam*B.reduce((s,r,k)=>s+r[i]*(J0[k]+dot(r,z)),0)),gn=grad(n),center=a.map(r=>-dot(r,gn)/dot(d,gn));
const cases=certificate.rows.map(r=>{
const xi=shared.rows.find(x=>x.step===r.step).extents,lo=r.half_width===null?[0,0]:center.map(c=>c-r.half_width),hi=r.half_width===null?[1,1]:center.map(c=>c+r.half_width);
const v=(j,w)=>add(a[j],scale(d,w)),state=w=>add(n,add(scale(v(0,w[0]),xi[0]),scale(v(1,w[1]),xi[1])));
const corners=lo.flatMap((_,i)=>i===0?[ [lo[0],lo[1]],[lo[0],hi[1]],[hi[0],lo[1]],[hi[0],hi[1]] ]:[]);
const states=corners.map(state),gs=states.map(z=>grad(scale(add(n,z),.5)));
const low=a.map((_,j)=>gs.map(x=>dot(v(j,lo[j]),x))),high=a.map((_,j)=>gs.map(x=>dot(v(j,hi[j]),x)));
const slope=Math.min(...gs.map(x=>dot(d,x))),mapMargin=Math.min(...low.map(z=>-Math.max(...z)),...high.map(z=>Math.min(...z))),exclude=Math.max(...low.map(z=>Math.min(...z)),...high.map(z=>-Math.max(...z)));
const qbound=Math.max(...a.map((_,j)=>xi.reduce((s,x)=>s+Math.abs(x)*Math.max(Math.abs(dot(v(j,lo[j]),mat(H,d))),Math.abs(dot(v(j,hi[j]),mat(H,d))))/(2*slope),0)));
const occupancy=Math.min(...states.flatMap(z=>[...z,...z.slice(0,3).map((x,i)=>cap[i]-x)]));
const certified=mapMargin>1e-14&&qbound<1&&slope>0&&occupancy>0,excluded=exclude>1e-14&&slope>0;
return {step:r.step,half_width:r.half_width,certified,excluded,map_margin:mapMargin,exclusion_margin:exclude,contraction_bound:qbound,occupancy_margin:occupancy,flags_agree:certified===r.fixed_extent_common_root_certified&&excluded===r.fixed_extent_common_root_excluded,margin_abs_error:Math.abs(mapMargin-r.signed_map_margin),exclusion_abs_error:Math.abs(exclude-r.exclusion_margin),contraction_abs_error:Math.abs(qbound-r.maximum_contraction_bound),occupancy_abs_error:Math.abs(occupancy-r.minimum_occupation_margin)};
});
const orders=rows=>rows.slice(1).map((r,i)=>Math.log2(rows[i].maximum_count_error/r.maximum_count_error));
const early=partData.records.early.rows,late=partData.records.late.rows;
return {scope:"Independent binary64 arithmetic and direct corner enumeration; not a rerun of kinetic/CLASS solvers or independent human review.",source_case_count:cases.length,cases,all_flags_agree:cases.every(x=>x.flags_agree),max_margin_error:Math.max(...cases.flatMap(x=>[x.margin_abs_error,x.exclusion_abs_error])),max_contraction_error:Math.max(...cases.map(x=>x.contraction_abs_error)),max_occupancy_error:Math.max(...cases.map(x=>x.occupancy_abs_error)),mixed_energy_drift_max_absolute_mismatch:Math.max(...shared.rows.map(r=>Math.abs(r.separate_weight_energy_drift-r.mixed_term))),parallel_orders:orders(parallel.trajectory.steps),nonparallel_orders:orders(nonparallel.time_mesh.mesh),screening:Object.fromEntries(Object.entries(screen).map(([k,r])=>[k,{full_shift_ppm:1e6*(r.compared.full.mean_rate/r.compared.frozen.mean_rate-1),debye_shift_ppm:1e6*(r.compared.debye.mean_rate/r.compared.frozen.mean_rate-1),full_minus_debye_over_held:(r.compared.full.mean_rate-r.compared.debye.mean_rate)/r.compared.frozen.mean_rate}])),class_partition:{early_minimum:Math.min(...early.flatMap(r=>[r.min_nominal,r.min_alternate])),early_max_drift:Math.max(...early.map(r=>r.new_full_grid_drift)),all_early_censored:early.every(r=>r.half_nominal===null&&r.half_alternate===null),late_max_recomputed_shift:Math.max(...late.map(r=>Math.abs(r.half_nominal/r.half_alternate-1))),late_max_drift:Math.max(...late.map(r=>r.partition_drift))},quadratic_counterexample:{initial:[3,4],v:[1,-1],w:[-3,1],energy_initial:12.5,energy_v:12.5,energy_w:12.5,energy_both:8.5,mixed_term:-4,scope:"Synthetic Euclidean quadratic illustration, not a physical event or new theorem."}};
}
const files=process.argv.slice(2); if(files.length!==6) throw new Error('Six JSON inputs required'); const x=files.map(p=>JSON.parse(fs.readFileSync(p,'utf8'))); console.log(JSON.stringify(replay(x.slice(0,5),x[5]),null,2));
