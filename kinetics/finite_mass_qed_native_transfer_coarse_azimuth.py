"""Hold medium cosine/radial rules and restore the original coarse azimuth order."""
from pathlib import Path
import argparse
import json

import finite_mass_qed_native_transfer_axis_probe as probe


def run(root, panel):
    # This optional row is a targeted follow-up, not a substitute for the
    # preregistered seven-rule probe. Do not mutate the original source or run.
    old=probe.PLAN
    try:
        probe.PLAN=old+(('coarse_azimuth_with_medium_rest',8,8,12,True),)
        return probe.row(root,panel,len(old))
    finally:
        probe.PLAN=old


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('panel',type=int,choices=(2,227))
    a=p.parse_args()
    print(json.dumps(run(a.root,a.panel),indent=2,allow_nan=False))
