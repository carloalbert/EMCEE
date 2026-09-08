import sys
import unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from analyze_figure1 import coordinate_acf,mean_se,window

class FigureAnalysisTests(unittest.TestCase):
    def test_fft_matches_direct_population_mean_covariance(self):
        rng=np.random.default_rng(731)
        x=rng.normal(size=(31,11))+0.7  # Do not subtract a sample mean.
        direct=np.array([7*np.mean(x[:31-k]*x[k:]) for k in range(16)])
        np.testing.assert_allclose(coordinate_acf(x,7,15),direct,atol=1e-14)

    def test_duplicate_coordinates_do_not_reduce_replica_errors(self):
        rng=np.random.default_rng(73)
        one=[]; duplicated=[]
        for i in range(24):
            x=rng.normal(size=(128,1))
            one.append(coordinate_acf(x,5,12).sum())
            duplicated.append(coordinate_acf(np.repeat(x,9,axis=1),5,12).sum())
        np.testing.assert_allclose(mean_se(one),mean_se(duplicated),atol=1e-13)

    def test_window_for_known_exponential(self):
        acf=0.9**np.arange(1000)
        lag=window(acf,8)
        self.assertAlmostEqual(1+2*acf[1:lag+1].sum(),19,places=5)
        self.assertIsNone(window(np.ones(128),8))

if __name__=='__main__': unittest.main()
