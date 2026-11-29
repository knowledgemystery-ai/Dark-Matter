// node script near-rest-receipt.json entropy-split-receipt.json
function irAudit(receipt){
 const m=receipt.model,M=m.m1_GeV,m2=m.m2_GeV,b=m.mphi_GeV,g=m.g1,y=m.yukawa,T1=m.T1_GeV,T2=m.T2_GeV,Tb=m.Tphi_GeV,ln10=Math.log(10);
 const E=(M*M-m2*m2+b*b)/(2*M),p=Math.sqrt((E-b)*(E+b)),width=y*y*((M+m2)**2-b*b)*p/(8*Math.PI*M*M),Y=Math.asinh(p/b);
 const logsum=(a,b)=>Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b))),bmax=1/Math.expm1((b-m.muphi_GeV)/Tb),C=g*width*M*M/(4*Math.PI**2*p),D=g*width*M**3/(2*Math.PI**2*b*b);
 let maxWidthError=0,maxSupportError=0;let rows=receipt.rows.map(r=>{
  let K=r.K_GeV,d=K-b,z=Math.asinh(Math.sqrt(d*(K+b))/b),pa=M*Math.sinh(Y-z),pb=M*Math.sinh(Y+z),Ea=Math.hypot(M,pa),Eb=Math.hypot(M,pb);
  const oldpref=g*width*M*(pb-pa)*(pb+pa)/(4*Math.PI**2),old=(Math.log(oldpref)+logsum(-(pa-m.mu1_GeV)/T1+Math.log1p(bmax),-(pa-K-m.mu2_GeV)/T2+Math.log(bmax)))/ln10;
  // Enclose actual support by the rectangle [m_phi,K] x [Ea(K),Eb(K)],
  // integrating the exact lab angle Jacobian and exponential parent envelope.
  const intExp=(T,mu)=>Math.log(T)-(Ea-mu)/T+Math.log(-Math.expm1(-(Eb-Ea)/T));
  const sub=(Math.log(C*d)+logsum(intExp(T1,m.mu1_GeV)+Math.log1p(bmax),intExp(T2,K+m.mu2_GeV)+Math.log(bmax)))/ln10;
  // For all thermal mu_phi<=m_phi, including the critical continuous BE
  // profile: f_BE(k) <= Tb/(k-m_phi).  Exact E-width is 2 M p*/m_phi^2
  // times sqrt(k^2-m_phi^2); integrate its elementary upper envelope.
  const I0=Math.sqrt(K+b)*(2/3)*d**1.5,I1=2*Tb*Math.sqrt((K+b)*d);
  const crit=(Math.log(D)+logsum(-(Ea-m.mu1_GeV)/T1+Math.log(I0+I1),-(Ea-K-m.mu2_GeV)/T2+Math.log(I1)))/ln10;
  for(let j=1;j<=64;j++){let k=b+d*(j/64)**2,q=Math.sqrt((k-b)*(k+b)),w=Math.asinh(q/b),lo=M*Math.cosh(Y-w),hi=M*Math.cosh(Y+w),exactWidth=2*M*p*q/(b*b);maxWidthError=Math.max(maxWidthError,Math.abs((hi-lo)/exactWidth-1));for(let ep of [lo,hi]){let pp=Math.sqrt((ep-M)*(ep+M)),minimum=(E*E+(pp*b/M)**2)/((ep*E+pp*p)/M);maxSupportError=Math.max(maxSupportError,Math.abs(minimum/k-1))}}
  return{K_GeV:K,rest_parent_p_GeV:M*p/b,pa,pb,Ea,Eb,old_log10:old,archived_log10:r.log10_rate_upper_GeV4,old_log_abs_error:Math.abs(old-r.log10_rate_upper_GeV4),tight_subcritical_log10:sub,critical_continuous_log10:crit,subcritical_improvement_log10:old-sub,critical_heat_log10:crit+Math.log10(K),scope:"Pointwise FD thermal parents and thermal BE excited-state distribution; finite near-rest energy interval; no delta mode or in-medium occupation/width."};
 });return{scope:"Preliminary independent analytic audit, not a frozen paper method or a dynamical rate. Critical BE integrable bound only for the continuum excited state and fixed thermal FD parents in vacuum, mu_phi<=m_phi. Not an exclusion of nonthermal BEC or other processes.",width_GeV:width,rest_energy_GeV:E,rows,checks:{max_relative_energy_width_identity_error:maxWidthError,max_relative_boost_edge_error:maxSupportError,max_old_log10_abs_error:Math.max(...rows.map(r=>r.old_log_abs_error))}};
}
function entropyAudit(receipt){let rows=[];for(let n of [4096,8192]){function fd(a){let s=0;for(let i=0;i<=n;i++){let q=60*i/n,E=Math.hypot(q,a),v=q*q*(E+q*q/(3*E))/(Math.exp(E)+1);s+=(i===0||i===n?1:i%2?4:2)*v}return 45*4/(4*Math.PI**4)*s*60/(3*n)}
 let T=receipt.vector_e_MB_transport_crossing_external_gstar61p75_T_GeV,a=fd(.1/T),b=fd(.02/T),gd=1+a+b,rr=receipt.SM_gstar_s_after_illustrative/receipt.SM_gstar_s_before_illustrative;rows.push({panels:n,gfd1:a,gfd2:b,gd,xi_no_transfer:Math.cbrt(rr),xi_all_to_scalar:Math.cbrt(rr*8),xi_all_to_scalar_finite_initial:Math.cbrt(rr*gd),massless_error:8/gd-1})}
 return{scope:"Fixed equilibrium entropy integral, not actual decoupling or cosmology",rows,reported_xi:[receipt.conditional_no_dark_entropy_transfer_gdark_after8_temperature_ratio,receipt.conditional_complete_dark_entropy_into_only_phi_gdark_after1_temperature_ratio]};
}
const fs=require('node:fs');let [a,b]=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,'utf8')));console.log(JSON.stringify({ir:irAudit(a),entropy:entropyAudit(b)},null,2));
