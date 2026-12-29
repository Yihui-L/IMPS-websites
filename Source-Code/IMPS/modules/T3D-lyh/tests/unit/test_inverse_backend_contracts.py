"""Backend input/output checks with no external physics executables."""
from pathlib import Path
import tempfile
from types import SimpleNamespace as NS
import unittest
from unittest.mock import Mock, patch

import numpy as np
from scipy.constants import proton_mass

from t3d.Grid import Grid
from t3d.Import import Import
from t3d.Geometry import Geometry
from t3d.TrinityIO import Input
from t3d.Profiles import GridProfile
from t3d.flux_models.KNOSOS import KNOSOS_FluxModel
from t3d.flux_models.neo import neo_FluxModel
from t3d.inverse import InverseSettings, _covers
from t3d.source_models.BEAMS3D import BEAMS3D_SourceModel
from t3d.Time import Time
from tests.unit.test_discrete_jacobian import fixture


class TestInverseBackendContracts(unittest.TestCase):
    def test_miller_neo_shears_from_transp(self):
        tests = Path(__file__).resolve().parents[1]
        inputs = Input(tests/'unit/test-geometry-miller.in').input_dict
        inputs['import']['file'] = str(tests/'data/pr08_jet_42982_2d.dat')
        g = Grid(inputs)
        imp = Import(inputs,g)
        geo = Geometry(inputs,g,imported=imp)
        raw = imp.imported
        r = raw.data['RMINOR']/raw.data['AMIN']
        u = raw.meta['RMINOR'].rho
        k = raw.data['KAPPAR']
        tri = raw.data['DELTAR']
        for key, val in [('tri',tri),('s_delta',r*np.gradient(tri,u)/np.gradient(r,u)),
                         ('s_kappa',r*np.gradient(k,u)/np.gradient(r,u)/k)]:
            np.testing.assert_allclose(getattr(geo,key).profile, np.interp(g.midpoints,r,val),atol=1e-13)
        m=neo_FluxModel.__new__(neo_FluxModel)
        m.rho,m.N_fluxtubes=g.midpoints,len(g.midpoints)
        m.compute_bunit(geo)
        self.assertTrue(np.all(np.isfinite(m.bunit_over_b0)))
        self.assertTrue(np.all(imp.get_Zeff()>0.))

    def test_knosos_nonuniform_surface_normalization(self):
        g = Grid({'grid':{'N_radial':5, 'rho_edge':.9}})
        m = KNOSOS_FluxModel.__new__(KNOSOS_FluxModel)
        m.__dict__.update(info=Mock(),log=Mock(),rho=g.midpoints,N_fluxtubes=4,label="KNOSOS")
        n=GridProfile(1.-.6*g.rho**2,g)
        T=GridProfile(3.-2.4*g.rho**2,g)
        ref=NS(type='hydrogen',n=lambda:n,T=lambda:T)
        e=NS(type='electron')
        sp=NS(N_species=2,ref_species=ref,bulk_ion=ref,other_ions_dict={},
              get_species_list=lambda:[ref,e])
        with tempfile.TemporaryDirectory() as directory:
            paths=[]
            for j,r in enumerate(g.midpoints):
                f=Path(directory)/str(j)
                f.write_text(f'rho Er Qi Qe Gi Ge\n{r} 0 1 2 3 4\n')
                paths.append(f)
            pn,q=m.read_knosos_fluxes(paths,sp,NS(Btor=1.,a_minor=1.),NS(P_ref_MWm3=1e-6,Sn_ref_SI20=1e-20))
        q0=(n*T).toFluxProfile().profile**2.5/n.toFluxProfile().profile**1.5
        np.testing.assert_allclose(q[0]*q0,1.,atol=1e-13,rtol=0)
        np.testing.assert_allclose(pn[0]*(n*T**1.5).toFluxProfile().profile,3.,atol=1e-13,rtol=0)

    def test_unsupported_geometry_and_trace_closure(self):
        for label,geom in [('neo','vmec'),('GS2-QL','vmec'),('KNOSOS','basic'),('ChangHinton','vmec')]:
            with self.assertRaises(ValueError):
                InverseSettings.check_backends(dict(model=[dict(model=label)],geometry=dict(geo_option=geom)),
                                               NS(N_species=2))
        with self.assertRaisesRegex(ValueError,'trace'):
            InverseSettings.check_backends(dict(model=dict(model='KNOSOS'),
                                               geometry=dict(geo_option='vmec',geo_file='wout.nc')),
                                           NS(N_species=3))
        m=KNOSOS_FluxModel.__new__(KNOSOS_FluxModel)
        m.__dict__.update(adiabatic_electrons=True,log=Mock())
        for q in ('power','particle'):
            self.assertFalse(_covers(m,NS(),q,'electron'))
            self.assertTrue(_covers(m,NS(),q,'deuterium'))

    def test_same_mass_wrong_nuclear_charge_rejected_before_beam_job(self):
        sp,_,_,_=fixture(ions=['tritium'])
        n,T,_=sp.get_profiles_on_grid()
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            (root/'xbeams3d').touch(mode=0o700)
            wout=root/'wout_test.nc'
            wout.touch()
            for power,charge in [('power_beams','zatom_beams=2'),('p_beams','charge_beams=3.204e-19')]:
                template=root/'beam.in'
                template.write_text(f'&beams3d_input\n {power}=1.e6\n mass_beams={3*proton_mass}\n {charge}\n /\n')
                m=BEAMS3D_SourceModel(dict(beams3d_template=str(template),beams3d_path=str(root),
                                          beams3d_outputs=str(root/'beams'),particle_source=True),
                                     sp.grid,Time({}))
                with patch('subprocess.run',side_effect=AssertionError), self.assertRaisesRegex(ValueError,'charge'):
                    m.run_beams3d(n,T,sp,NS(geo_file=str(wout)))
