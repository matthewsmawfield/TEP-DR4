import copy
import json
import unittest
import numpy as np
from scripts.verify_release import ROOT, verify_framework
from scripts.steps.step_040_framework_controls import DrawStats, height_only, planar, RHO_ANCHOR, RHO


class FrameworkTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = json.loads(next((ROOT/"validation").glob("step_038*json")).read_text())
        cls.control = json.loads((ROOT/"validation/step_040_framework_controls.json").read_text())

    def test_cap_retains_acceptance_probability(self):
        # Pair 1 passes the tighter cut half the time, pair 2 always passes.
        trace = DrawStats({"sig_vt":np.zeros(2)})
        empty = np.zeros(2,dtype=bool)
        for v in ([1.,.5],[2.,.5]):
            trace(np.array(v),~empty,empty,empty)
        self.assertAlmostEqual(trace.rms(3,~empty,np.ones(2)),np.sqrt(.5))

    def test_height_projector_removes_shared_shape(self):
        y = np.arange(12.)/10
        z = np.tile([.4,.6,1.,2.],3)
        cov = np.diag(1+np.arange(12.))
        self.assertAlmostEqual(height_only(y,z,cov),height_only(y,0.,cov))
        self.assertGreater(height_only(y,0.,cov),0.)

    def test_planar_anchor(self):
        z = np.linspace(0,45,400)
        self.assertAlmostEqual(np.mean(planar(z)**2),.18**2)
        self.assertAlmostEqual(planar(47.),.1694194664)
        self.assertLess(RHO(47.),RHO_ANCHOR)

    def test_reject_corrupt_solar_and_height(self):
        for key in ("solar","height8","cut_predictions"):
            c = copy.deepcopy(self.control)
            if key=="solar":
                c[key] = .20
            elif key=="height8":
                c["models"]["solar"][key] += 1.
            else:
                c["models"]["newton_35_first"][key]["1.5"] += .01
            with self.assertRaises(AssertionError):
                verify_framework(self.d,c)
