"""Verify the power-crossing guard without needing the CLASS runtime."""
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cosmology"))
from energy_closed_class import partition_comparison


K = np.array([1., 10., 20.])


def spectrum(values, half=None):
    return dict(half_power_k_per_Mpc=half, power_ratio=values,
                P_ratio_k1=values[0], P_ratio_k10=values[1])


def test_alternate_crossing_after_k10_is_not_right_censored():
    nominal = spectrum([.51, .51, .501])
    alternate = spectrum([.51, .51, .499], half=19.9)
    with pytest.raises(ValueError, match="Partitions disagree"):
        partition_comparison(K, nominal, alternate)


@pytest.mark.parametrize("tail", [.5, .49])
def test_no_crossing_requires_strictly_above_half_at_every_sample(tail):
    with pytest.raises(ValueError, match="does not stay above half"):
        partition_comparison(K, spectrum([.53] * 3), spectrum([.53, .53, tail]))


def test_censored_comparison_checks_full_grid():
    nominal = spectrum([.64, .63, .62])
    good = spectrum([.64, .63, .61])
    bad = spectrum([.64, .63, .54])
    actual = partition_comparison(K, nominal, good)
    assert actual["partition_drift_before_half"] == pytest.approx(1 - .61 / .62)
    with pytest.raises(ValueError, match="Partition drift"):
        partition_comparison(K, nominal, bad)


def test_two_crossings_compare_only_common_pre_crossing_grid():
    nominal = spectrum([.85, .60, .35], half=13.)
    alternate = spectrum([.84, .59, .23], half=12.6)
    actual = partition_comparison(K, nominal, alternate)
    assert actual["partition_drift_before_half"] == pytest.approx(1 - .59 / .60)


def test_displaced_crossings_fail_even_when_pre_crossing_drift_is_small():
    k = np.array([1., 10., 11., 20., 21.])
    nominal = spectrum([.52, .51, .51, .51, .49], half=20.49)
    alternate = spectrum([.52, .51, .49, .49, .49], half=10.49)
    with pytest.raises(ValueError, match="Partition half-power shift"):
        partition_comparison(k, nominal, alternate)
