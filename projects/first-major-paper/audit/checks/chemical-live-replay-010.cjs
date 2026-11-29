// Node.js standalone replay of the same functions executed in the connector runtime. Inputs are transcribed pinned receipts, not regenerated trajectories.
function gl(n){const out=[];for(let i=1;i<=n;i++){let x=Math.cos(Math.PI*(i-.25)/(n+.5)),d=0;for(let j=0;j<30;j++){let p=1,q=0;for(let k=1;k<=n;k++){const z=((2*k-1)*x*p-(k-1)*q)/k;q=p;p=z}d=n*(x*p-q)/(x*x-1);let dx=p/d;x-=dx;if(Math.abs(dx)<2e-16)break}let p=1,q=0;for(let k=1;k<=n;k++){const z=((2*k-1)*x*p-(k-1)*q)/k;q=p;p=z}d=n*(x*p-q)/(x*x-1);out.push([x,2/((1-x*x)*d*d)])}return out}
function chemical(n,m,pmax,T1,mu1){const M1=.1,M2=.02,mp=86e-9,y=.001,g=4,mu2=.05,mup=-.2,T0=1;const lam=(M1*M1-(M2+mp)**2)*(M1*M1-(M2-mp)**2),q=Math.sqrt(lam)/(2*M1),es=Math.hypot(q,mp),width=y*y*((M1+M2)**2-mp**2)*Math.sqrt(lam)/(16*Math.PI*M1**3);const f=x=>1/(1+Math.exp(x));let R=0,Q=0,Q1=0,Q2=0,S=0;const angular=gl(m);for(const [x,w] of gl(n)){const p=pmax*(1+x)/2,dp=pmax*w/2,E=Math.hypot(p,M1),b=p*q/M1,lo=(p*p*mp*mp+M1*M1*es*es)/(M1*(E*es+p*q)),hi=E*es/M1+b;const l=Math.log(hi/lo),f1=f((E-mu1)/T1),pref=g*p*p*dp/(2*Math.PI**2)*width*M1/E;for(const [z,v] of angular){const k=lo*Math.exp((1+z)*l/2),E2=E-k,f2=f((E2-mu2)/T0),B=1/Math.expm1((k-mup)/T0),F=f1*(1-f2)*(1+B),I=(1-f1)*f2*B,J=F-I,W=pref*v*k*l/(4*b);R+=W*J;Q+=W*J*k;Q1-=W*J*E;Q2+=W*J*E2;S+=W*J*Math.log(F/I)}}return{R,Q,Q1,Q2,energy_residual:Q1+Q2+Q,entropy:S}}
function run(input){const rows=input.chemical_cases.flatMap(([label,T,mu,refs])=>[2,8,16].map((p,i)=>{let a=chemical(80,64,p,T,mu),b=chemical(120,96,p,T,mu);return{label,T,mu,pmax:p,grid_80_64:a,grid_120_96:b,relative_to_printed:refs?{R:b.R/refs[i][0]-1,Q:b.Q/refs[i][1]-1}:null}}));return{chemical_rows:rows,chemical_summary:{max_rel_printed:Math.max(...rows.filter(x=>x.relative_to_printed).flatMap(x=>Object.values(x.relative_to_printed).map(Math.abs))),max_energy:Math.max(...rows.map(x=>Math.abs(x.grid_120_96.energy_residual))),max_eq_R:Math.max(...rows.filter(x=>x.label==="equilibrium").map(x=>Math.abs(x.grid_120_96.R))),max_eq_Q:Math.max(...rows.filter(x=>x.label==="equilibrium").map(x=>Math.abs(x.grid_120_96.Q))),max_grid_rel:Math.max(...rows.filter(x=>x.label!=="equilibrium").flatMap(x=>[Math.abs(x.grid_120_96.R/x.grid_80_64.R-1),Math.abs(x.grid_120_96.Q/x.grid_80_64.Q-1)])),forward_cutoff_2_to_16:rows[2].grid_120_96.R/rows[0].grid_120_96.R-1},split:input.split.map(([mV,e,nu,et,nut])=>({mV,total:e+nu,total_transfer:et+nut,channel_relative:[et/e-1,nut/nu-1],net_relative:(et+nut)/(e+nu)-1,cancellation_condition:(Math.abs(e)+Math.abs(nu))/Math.abs(e+nu),absolute_channel_discrepancy_over_abs_net:(Math.abs(et-e)+Math.abs(nut-nu))/Math.abs(e+nu)})),split_refinement_net_relative:input.split_refined.reduce((a,b)=>a+b,0)/(input.split[0][1]+input.split[0][2])-1,nonthermal:input.nonthermal.map(([M,m,fd,nt])=>({M,m,relative:nt/fd-1})),clock:input.clock.map(({x,matrix:a})=>({x,decompositions:[[0,1],[1,2]].map(([i,j])=>{const total=a[j][j]-a[i][i],charge=a[j][i]-a[i][i],scalar=a[i][j]-a[i][i],interaction=total-charge-scalar;return{from_to:[2**i,2**j],total,charge,scalar,interaction,cancellation_amplification:(Math.abs(charge)+Math.abs(scalar)+Math.abs(interaction))/Math.abs(total)}})})),width:input.width.map(({grid,increments:a})=>({grid,narrow_regular:a[1][2]/a[0][2],relative_time_changes:a.map(x=>Math.abs(x[2]/x[1]-1)),relative_width_change:a[1][2]/a[0][2]-1})),transport:input.transport.map(([w,t,a,b])=>({w,t,transport_over_old_mean:w/a,absolute_mean_shift_over_transport:Math.abs(b-a)/w,mean_difference_bound_satisfied:Math.abs(b-a)<=w})),nwa:[.041,10].map(mV=>{let z=(.00051099895/mV)**2,F=(1+2*z)*Math.sqrt(1-4*z);return{mV,finite_e_factor:F,old_over_corrected_relative:1/F-1}})}}
const input={
  "chemical_cases": [
    [
      "forward",
      1,
      -0.09,
      [
        [
          1.9897147452e-12,
          7.7311510048e-13
        ],
        [
          3.4645263493e-12,
          2.4128996922e-12
        ],
        [
          3.4746649796e-12,
          2.448885323e-12
        ]
      ]
    ],
    [
      "reverse",
      1,
      -0.21,
      [
        [
          -1.9264518526e-12,
          -7.4543230743e-13
        ],
        [
          -3.32302426e-12,
          -2.2963619899e-12
        ],
        [
          -3.3325726197e-12,
          -2.3302524978e-12
        ]
      ]
    ],
    [
      "temperature_split",
      0.9,
      -0.15,
      [
        [
          -4.3665885859e-12,
          -1.9455914217e-12
        ],
        [
          -1.1899779971e-11,
          -1.1109348106e-11
        ],
        [
          -1.2004664881e-11,
          -1.1484757414e-11
        ]
      ]
    ],
    [
      "equilibrium",
      1,
      -0.15,
      null
    ]
  ],
  "split": [
    [
      0.03,
      6.98337798519656e-16,
      -9.046849634243926e-16,
      6.235700986596881e-16,
      -8.360300889878613e-16
    ],
    [
      0.1,
      5.815267784862657e-14,
      -7.214694853581474e-14,
      5.756992582556513e-14,
      -7.174202611532874e-14
    ],
    [
      0.3,
      2.7372770462538316e-12,
      -3.159808644096743e-12,
      2.7362213114899214e-12,
      -3.159080071090068e-12
    ]
  ],
  "split_refined": [
    6.991621482186392e-16,
    -9.044413708490734e-16
  ],
  "nonthermal": [
    [
      0.1,
      0,
      6.935904667187969e-14,
      7.725499230256873e-14
    ],
    [
      0.1,
      0.5,
      6.088215657717978e-14,
      6.839775254822521e-14
    ]
  ],
  "clock": [
    {
      "x": 0.04,
      "matrix": [
        [
          3.4935048600021337,
          4.486258013614667,
          5.107328197093564
        ],
        [
          1.3296706625953651,
          4.040876270913051,
          6.288072092217176
        ],
        [
          1.0110541255066745,
          1.8293159337081744,
          3.344132582168841
        ]
      ]
    },
    {
      "x": 0.05,
      "matrix": [
        [
          3.686701242698809,
          7.262569262122109,
          8.268140674896724
        ],
        [
          0.48741210429113174,
          3.365765938585114,
          7.124035227491358
        ],
        [
          0.14676259815463877,
          0.1935608539940893,
          3.246070660091231
        ]
      ]
    }
  ],
  "width": [
    {
      "grid": "fine",
      "increments": [
        [
          8.221822354238335e-7,
          8.221861652704777e-7,
          8.221871302087587e-7
        ],
        [
          3.049339273781818e-7,
          3.0494391580917316e-7,
          3.0494640173690443e-7
        ]
      ]
    },
    {
      "grid": "third",
      "increments": [
        [
          5.360047481810274e-7,
          5.360063012463024e-7,
          5.360066877181579e-7
        ],
        [
          9.343138007007787e-8,
          9.343140301902313e-8,
          9.343142061847945e-8
        ]
      ]
    }
  ],
  "transport": [
    [
      2.591430771173985e-7,
      0.34703399669528795,
      0.000003859243126783027,
      0.0000036484038006256917
    ],
    [
      3.8728969121708744e-8,
      0.14218965124165645,
      0.0000036484038006256917,
      0.0000036217500951798887
    ]
  ]
};
console.log(JSON.stringify(run(input),null,2));
