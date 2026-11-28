# First complete dense-order continuous-angle control

The original stock azimuth 24 and three-node output azimuth 34
calculations have both completed original panels 2 and 3, with the
same outer rule (scalar q6, cosine-12, charged radial-12) and exact
native fine topology. Their local maximum moment differences are
1.0412 × 10⁻¹⁰ and 1.4162 × 10⁻¹⁰ respectively. This describes those
fully completed original local panels only.

For panel 3, independently repeat all six scalar nodes using the
closed-form continuous azimuth calculation. The six-node panel
is exact q=[0.0017038809443140233,0.0017328621078878657].
Its maximum scalar/number/centered and charged differences are:

| Against the continuous result | Scalar/number/centered | Charged |
|---|---:|---:|
| Original stock azimuth 24 | 1.4162 × 10⁻¹⁰ | 1.4143 × 10⁻¹⁰ |
| Three-node output azimuth 34 | 4.076 × 10⁻¹⁵ | 3.624 × 10⁻¹⁵ |

The charged result is recomputed from the same frozen pole and
centered ledger, and all six original node identities close.
The recorded four-line stock source only preserves the original
row indexing; this receipt does not aggregate any stock prefix
or infer the whole transfer, an outer error bound, or physical rates.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error finite_mass_qed_native_transfer_continuous_dense_control.py results results/native-fine-dense-continuous-control-inputs |
      cmp - "results/native-fine-dense-continuous-control-p3-$d.json"
    python -W error -m unittest test_finite_mass_qed_native_transfer_continuous_dense_control
