"""Finite normal-temperature thermal heat receipt regression."""
import math
from decimal import Decimal, localcontext
import pytest
from resonant_on_shell_energy_exchange_reference import thermal_heat, thermal_entropy_density_per_time


@pytest.mark.parametrize('tc', [.01,.018,.02,.045,.09,.1,.3,.95])
@pytest.mark.parametrize('direction', [-1,1])
@pytest.mark.parametrize('steps', [1,2,8,64])
def test_adjacent_temperatures(tc,direction,steps):
    tp=tc
    for _ in range(steps):
        tp=math.nextafter(tp,math.inf if direction>0 else 0.)
    q=float(thermal_heat(tp,tc,-8.,-9.))
    with localcontext() as ctx:
        ctx.prec=90
        Q,TP,TC=map(Decimal.from_float,(q,tp,tc))
        expected=float(Q*(TC-TP)/(TP*TC))
    assert expected>0.
    assert thermal_entropy_density_per_time(q,tp,tc)==pytest.approx(expected,rel=2e-15,abs=0.)


@pytest.mark.parametrize('tc', [.018,.045,.09])
@pytest.mark.parametrize('ratio', [.65,.93,1.,1.0000001,1.12,1.5])
def test_archival_protocol(tc,ratio):
    tp=tc*ratio
    q=float(thermal_heat(tp,tc,-8.,-9.))
    with localcontext() as ctx:
        ctx.prec=90
        Q,TP,TC=map(Decimal.from_float,(q,tp,tc))
        expected=float(Q*(TC-TP)/(TP*TC))
    assert thermal_entropy_density_per_time(q,tp,tc)==pytest.approx(expected,rel=2e-15,abs=0.)
