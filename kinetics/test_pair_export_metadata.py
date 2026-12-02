"""The pair PSD exporter selects the producer's scalar and fine mode, not arbitrary labels."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import export_finite_cooling_pair_mixture_reference as export
from test_finite_cooling_pair_mixture_history_pairing import history


def modes(b):
    return b['episodes'][-1]['modes']


def fine(b):
    return modes(b)[-1]


def species(a):
    return a['cases'][-1]['species']


def swap_species(a,b):
    a['species_order'].reverse()
    for row in a['cases']:
        row['species'].reverse()
        for key in ('count_fraction_per_epoch_species_bin','p_over_T_squared_fractional_number_moment_per_epoch_species_bin'):
            for epoch in row[key]:
                epoch.reverse()


MUTATIONS={
    'anchor_missing':lambda a,b:a.pop('anchor_temperature_GeV'),
    'anchor_wrong':lambda a,b:a.update(anchor_temperature_GeV=.002),
    'anchor_string':lambda a,b:a.update(anchor_temperature_GeV='.001'),
    'anchor_bool':lambda a,b:a.update(anchor_temperature_GeV=True),
    'species_order_missing':lambda a,b:a.pop('species_order'),
    'species_order_swapped':lambda a,b:a['species_order'].reverse(),
    'species_order_duplicates':lambda a,b:a.update(species_order=['86 eV scalar']*2),
    'species_payload_and_label_swap':swap_species,
    'species_list_short':lambda a,b:species(a).pop(),
    'species_list_extra':lambda a,b:species(a).append({'Omega_h2':0.}),
    'species_second_not_object':lambda a,b:species(a).__setitem__(1,False),
    'coarse_only':lambda a,b:modes(b).pop(),
    'fine_only':lambda a,b:modes(b).pop(0),
    'mode_swap':lambda a,b:modes(b).reverse(),
    'mode_duplicate':lambda a,b:modes(b).__setitem__(0,copy.deepcopy(fine(b))),
    'mode_extra':lambda a,b:modes(b).append(copy.deepcopy(fine(b))),
    'coarse_not_object':lambda a,b:modes(b).__setitem__(0,False),
    'mode_steps_missing':lambda a,b:fine(b).pop('steps'),
    'mode_steps_float':lambda a,b:fine(b).update(steps=64.),
    'mode_steps_wrong':lambda a,b:fine(b).update(steps=32),
    'mode_bins_wrong':lambda a,b:fine(b).update(incoming_momentum_bins=42),
    'mode_bins_string':lambda a,b:fine(b).update(incoming_momentum_bins='56'),
    'mode_epochs_swapped':lambda a,b:fine(b)['epoch_order'].reverse(),
    'mode_epochs_missing':lambda a,b:fine(b).pop('epoch_order'),
}


class ExportMetadata(unittest.TestCase):
    def test_reject_before_background_or_publication(self):
        for name,mutate in MUTATIONS.items():
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                root=Path(tmp)
                eos,pa,pb,out=[root/name for name in ('eos','prompt','pairs','out')]
                eos.write_text('0 3.93 3.38\n1e-5 3.93 3.38\n1e-4 4.8 4.3\n1e-3 10.5 10.5\n')
                p,q=history(.01,.01)
                r,s=history(.05,.01)
                esh=export.sha(eos)
                a=dict(eos_sha256=esh,reference_sha256='a'*64,anchor_temperature_GeV=export.TF,
                       species_order=['86 eV scalar','stable fermion'],cases=[p,r])
                b=dict(eos_sha256=esh,reference_sha256='a'*64,episodes=[q,s])
                mutate(a,b)
                pa.write_text(json.dumps(a,allow_nan=False))
                pb.write_text(json.dumps(b,allow_nan=False))
                out.mkdir()
                sentinel=out/'instant-scalar-pair-mix-sigma0.10.dat'
                sentinel.write_bytes(b'unchanged')
                with patch.object(export,'Background') as background:
                    with self.assertRaises(ValueError):
                        export.run(eos,pa,pb,out,5200)
                    background.assert_not_called()
                self.assertEqual({p.name:p.read_bytes() for p in out.iterdir()},{sentinel.name:b'unchanged'})


if __name__ == '__main__':
    unittest.main()
