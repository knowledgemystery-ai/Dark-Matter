"""Contrast identical CLASS runs changing only the perturbation derivative."""
import argparse
import json
from pathlib import Path
import re

import numpy as np

from archived_class_pressure_balanced_reference import read,at
from archived_class_manual_momentum_gate_reference import audit


def difference(out,raw,patched,*,expected_nodes=None):
    markers=[line.strip() for line in (out/(patched+".log")).read_text().splitlines()
             if "DILATION_DIAGNOSTIC" in line]
    check=(re.fullmatch(r'DILATION_DIAGNOSTIC n=(\d+) raw_residual=(\S+) factor=(\S+)',markers[0])
           if len(markers)==1 else None)
    if not check:
        raise ValueError("Expected exactly one unambiguous DILATION_DIAGNOSTIC marker")
    n,d,c=check.groups()
    n,d,c=int(n),float(d),float(c)
    if n<=0 or (expected_nodes is not None and n!=expected_nodes):
        raise ValueError("Diagnostic momentum node count does not match requested case")
    if (not np.isfinite(d) or not np.isfinite(c) or d<=-1. or c<=0.
            or not abs((1+d)*c-1.)<2e-13):
        raise ValueError("Invalid diagnostic derivative rescaling factor")
    bg0=np.loadtxt(out/(raw+"_00_background.dat"),ndmin=2)
    bg1=np.loadtxt(out/(patched+"_00_background.dat"),ndmin=2)
    if bg0.size==0 or not np.all(np.isfinite(bg0)) or not np.array_equal(bg0,bg1):
        raise ValueError("Expected identical finite nonempty background tables")
    rows=[]
    for i,z in enumerate((0,5),1):
        A=read(out,raw,i)
        B=read(out,patched,i)
        C=read(out,"cdm_balanced_grid_sync",i)
        if not np.array_equal(A[:,0],B[:,0]):
            raise ValueError("Raw and diagnostic power grids differ")
        mask=(C[:,0]>=.012)&(C[:,0]<=2.9)
        k=C[mask,0]
        if k.size==0:
            raise ValueError("No CDM modes in the comparison interval")
        P0=at(A,k)/C[mask,1]
        P1=at(B,k)/C[mask,1]
        if (not np.all(np.isfinite(P0)) or not np.all(np.isfinite(P1))
                or np.any(P0<=0.) or np.any(P1<=0.)):
            raise ValueError("Expected finite positive power ratios")
        rows.append(dict(z=z,mode_count=len(k),k_bounds_h_per_Mpc=[k[0],k[-1]],
            raw_max_CDM_departure=float(np.max(np.abs(P0-1.))),
            diagnostic_max_CDM_departure=float(np.max(np.abs(P1-1.))),
            max_paired_change=float(np.max(np.abs(P0-P1))),
            grid_h_per_Mpc=k.tolist(),raw_over_CDM=P0.tolist(),
            derivative_rescaled_over_CDM=P1.tolist()))
    return dict(nodes=n,native_number_dilation_residual=d,applied_derivative_factor=c,
                identical_background_array=True,rows=rows)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("fine_table",type=Path)
    p.add_argument("--nodes",nargs="+",type=int,default=[64,128])
    a=p.parse_args()
    cases=[difference(a.out,f"psd_raw{n}_matched_sync",f"psd_dilation{n}_sync",expected_nodes=n) for n in a.nodes]
    r=audit(a.fine_table,a.nodes,20.)["results"]
    for case,z in zip(cases,r,strict=True):
        d=z["dilation_integral_by_parts_residual"][0]
        if case["nodes"]!=z["momentum_bins"] or not abs(case["native_number_dilation_residual"]-d)<1e-6:
            raise ValueError("Native marker disagrees with matching independent quadrature row")
        case["independent_cubic_spline_number_dilation_residual"]=d
    print(json.dumps(dict(restricted_cases=cases,
        scope="Native-control differencing with a diagnostic-only change to the weighted derivative. Not a physical transfer, replacement CLASS algorithm, upstream correction or validation of the modified solver."),
        indent=2,allow_nan=False))
