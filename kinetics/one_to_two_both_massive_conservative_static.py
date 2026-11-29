"""Cross positive dual-mass event representations with two quadrature orders."""
import argparse
import json

from one_to_two_both_massive_conservative import BothMassive,admit


def run():
    out=[]
    for u in (.001,.05):
        rows=[dict(qE_order=o,**admit(BothMassive(u,o))) for o in (2,3)]
        out.append(dict(scalar_over_M=u,rows=rows))
    return dict(scope='Static hold-parent admissibility for a finite scalar and finite fermion; no evolved result.',
                fermion_over_M=.9,receiver_shells=240,cases=out)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
