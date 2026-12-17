import json
import unittest
import numpy as np
from bs4 import BeautifulSoup
from scripts.verify_release import ROOT
from scripts.steps.step_031_embedded_response_forward import EmbeddedResponse
from scripts.utils.conditional_draws import equal_weights, matrix_summary
from scripts.utils.release_claims import export_errors


class ResponseTests(unittest.TestCase):
    def test_binary_weight(self):
        idx = np.array([0,0,0,1])
        np.testing.assert_allclose(np.bincount(idx, weights=equal_weights(idx,2)),[1,1])
        draws = np.array([[1.,2.],[1.,np.nan],[1.,np.nan]])
        self.assertAlmostEqual(matrix_summary(draws,np.zeros(2))["rms_noise_corrected"],np.sqrt(2.5))
        with self.assertRaises(ValueError):
            equal_weights(idx,3)

    def test_screened_grid(self):
        response = EmbeddedResponse()
        force = response.y_oriented_screened_vector
        x = np.geomspace(.001,10,101)
        for u in (.02,.075,.35,.4):
            np.testing.assert_allclose(force(x,u*(1-1e-9)),force(x,u*(1+1e-9)),rtol=1e-6)
            self.assertAlmostEqual(force(.002,u)/force(.001,u),2**(4/3),places=7)
        _,_,_,parallel = response._screened
        for u,(r,y) in response.pair_stack.items():
            np.testing.assert_allclose(parallel[u](np.asarray(r)),y,rtol=1e-8)
            edge = np.min(r)*np.array([1-1e-9,1+1e-9])
            np.testing.assert_allclose(*parallel[u](edge),rtol=1e-6)

    def test_stale_abstract(self):
        def load(n):
            return json.loads(next((ROOT/"validation").glob(f"step_0{n}*.json")).read_text())
        text = (ROOT/"site/components/1_abstract.html").read_text().replace("6,228","6,240")
        soup = BeautifulSoup(text,"html.parser")
        self.assertIn("HTML",export_errors(ROOT,load(38),load(37),soup,next(ROOT.glob("G35*.md")).read_text()))
