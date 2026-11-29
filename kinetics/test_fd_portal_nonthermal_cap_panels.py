from unittest import TestCase
import numpy as np

from positive_fd_portal_quadrature_reference import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons
from fd_portal_nonthermal_cap_panels import ExtraPairBoostPanel,elastic_panel


class TestCapPanels(TestCase):
    def test_elastic_original_rectangle_is_same_measure(self):
        T,D=.0477,.0301
        for m in leptons:
            a=elastic_rows(T,D,m,7,42.)
            b=elastic_panel(T,D,m,7,(0.,42.),(0.,42.))
            for x,y in zip(a,b,strict=True):
                for i,j in zip(x,y,strict=True):
                    np.testing.assert_array_equal(i,j)

    def test_pair_tail_stays_beyond_the_original_nodes(self):
        T=.0477
        orders=(7,9,10)
        m,e,_,w,v=ExtraPairBoostPanel(orders,75.,90.).geometry(T)
        base=PositivePortal(orders,75.).geometry(T)
        np.testing.assert_array_equal(m,base[0])
        np.testing.assert_array_equal(v,base[4])
        self.assertTrue(np.all(e>base[1][:,-1:]))
        self.assertTrue(np.all((e-m[:,None])/T>75.))
        self.assertTrue(np.all((e-m[:,None])/T<90.))
        self.assertTrue(np.all(w>0.))
