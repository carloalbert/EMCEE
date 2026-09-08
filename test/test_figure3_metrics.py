import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import numpy as np
from figure3_metrics import directions,normal_reference,empirical_reference,sliced_w2,ridge_coordinates,physical_coordinates

class Metrics(unittest.TestCase):
 def test_point_mass(self):
  d=directions();x=np.zeros((3,4,2));v,_=sliced_w2(x,normal_reference(12),d)
  self.assertAlmostEqual(v,1,places=12)
  x+=np.array([2.,-1.]);v,_=sliced_w2(x,normal_reference(12),d)
  self.assertAlmostEqual(v*v,3.5,places=12)
 def test_cluster_bootstrap(self):
  rng=np.random.default_rng(213);x=rng.normal(size=(3,4,2));d=directions(8);counts=np.array([[2],[0],[1]])
  _,b=sliced_w2(x,normal_reference(12,8),d,counts)
  v,_=sliced_w2(x[[0,0,2]],normal_reference(12,8),d)
  self.assertAlmostEqual(b[0],v,places=12)
 def test_empirical_reference(self):
  rng=np.random.default_rng(514);x=rng.normal(size=(3,4,2));y=rng.normal(size=(120,2));d=directions(8)
  v,_=sliced_w2(x,empirical_reference(y,12,d),d)
  brute=np.mean((np.repeat(np.sort(x.reshape(12,2)@d.T,axis=0),10,axis=0)-np.sort(y@d.T,axis=0))**2)
  self.assertAlmostEqual(v*v,brute,places=12)
 def test_coordinate_inverse(self):
  z=np.random.default_rng(78).normal(size=(5,10,2))
  np.testing.assert_allclose(ridge_coordinates(physical_coordinates(z,.03),.03),z,atol=1e-12)

if __name__=='__main__':unittest.main()
