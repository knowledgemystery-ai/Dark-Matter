# Native third chart: matched past bridge [0.0003, 0.0015]

This completes the original stock `third / past_bridge` calculation, not the independent N34 third transfer candidate. Both native meshes (order indices 0 and 1) supply all 158 matched panels for the fixed pole, with no change of topology. All 158 satisfy (E_\phi-\omega<0), with no mixed-sign crossing. The original cold receipt fixes (m=0.0008672414471781534) and (\omega=0.002305223782122649).

The maximum observed relative mesh drift over number, scalar energy and centered scalar energy is **7.21654 × 10⁻⁶**; for charged energy it is **4.94991 × 10⁻⁶**. Both pass the unchanged **3 × 10⁻⁵** gate. Number, scalar-energy and charged-energy neutral occupations are respectively 0.20113082, 0.20258759 and 0.19847927; the signed moment ledgers are not interchangeable. The validator independently closes the centered scalar and charged-energy transfer identities on every accepted panel. No result for the third transfer scope, the fine dense third order, an evolving distribution or a continuum/CLASS solution is claimed here.

From `kinetics/`:

    python -W error finite_mass_qed_native_scalar_bridge_receipt.py past-bridge \
      --grids third --root results/native-third-past-bridge-2026-11-28 |
      cmp - results/native-third-past-bridge-2026-11-28/receipt.json

The canonical output was compared byte-for-byte against the raw, uncompressed inputs. SHA-256:

    89281c9bcc87432c2f2d84da53a709fedcb6454266adf1bf4b72033ae85ccd70  third-past-bridge-0.jsonl.gz
    14181406745b9883fe5350c68db8d3b416893c2aa1d294a53e82d5051d197d80  third-past-bridge-1.jsonl.gz
    5dc82f286c93221448d41a3234a9092df88bdf4e71027c3def71a7c725d706ad  receipt.json
