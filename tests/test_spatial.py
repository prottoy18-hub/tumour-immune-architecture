import unittest
import numpy as np
import pandas as pd
from tumourimmune import analyze, analyze_table

class SpatialTests(unittest.TestCase):
    def test_complete(self):
        r=analyze([[0,0],[0,1],[1,0],[1,1]],["immune","immune","tumour","tumour"],[2],permutations=10).iloc[0]
        self.assertEqual(r.cross,4); self.assertEqual(r.expected,4); self.assertEqual(r.oe,1)
        self.assertEqual(r.p_lower,1)
    def test_other(self):
        r=analyze([[0,0],[1,0],[0,1]],["immune","tumour","other"],[2]).iloc[0]
        self.assertEqual(r.edges,1); self.assertEqual(r.oe,1); self.assertAlmostEqual(r.immune_fraction,1/3)
    def test_no_edges(self):
        r=analyze([[0,0],[3,0]],["immune","tumour"],[1]).iloc[0]
        self.assertTrue(np.isnan(r.oe)); self.assertEqual(r.nearest_median,3)
    def test_single_population(self):
        r=analyze([[0,0],[1,0]],["other","other"],[1]).iloc[0]
        self.assertTrue(np.isnan(r.oe)); self.assertTrue(np.isnan(r.nearest_median))
    def test_separate(self):
        r=analyze([[0,0],[0,1],[5,0],[5,1]],["immune","immune","tumour","tumour"],[1,10])
        self.assertEqual(r.oe.tolist(),[0,1])
    def test_invariance(self):
        xy=np.array([[0,0],[1,0],[2,0],[3,0]]); labels=["immune","tumour","immune","tumour"]
        a=analyze(xy,labels,[1.5,4]); b=analyze(xy*2+8,labels,[3,8])
        np.testing.assert_allclose(a.oe,b.oe); np.testing.assert_allclose(a.nearest_median*2,b.nearest_median)
    def test_invalid(self):
        for xy,lab,r in [([[0,0]],["x"],[1]),([[np.nan,0]],["immune"],[1]),([[0,0]],["immune"],[0]),([[0,0]],["immune"],[1,1])]:
            with self.assertRaises(ValueError): analyze(xy,lab,r)
    def test_cap(self):
        with self.assertRaises(ValueError): analyze([[0,0],[0,1],[1,1]],["immune","tumour","tumour"],[2],max_edges=1)
    def test_images(self):
        d=pd.DataFrame(dict(image_id=["a","b"],cell_id=[1,1],x=[0,0],y=[0,0],phenotype=["immune","tumour"]))
        r=analyze_table(d,[1]); self.assertEqual(len(r),2); self.assertEqual(r.edges.sum(),0)
        with self.assertRaises(ValueError): analyze_table(pd.concat([d,d]),[1])
    def test_seed(self):
        x=[[0,0],[0,1],[1,0],[2,0]]; lab=["immune","tumour","immune","tumour"]
        a=analyze(x,lab,[1],permutations=20); b=analyze(x,lab,[1],permutations=20)
        pd.testing.assert_frame_equal(a,b)
    def test_unused_categories(self):
        d=pd.DataFrame(dict(image_id=pd.Categorical(["a","a"],categories=["a","unused"]),
                            cell_id=[1,2],x=[0,1],y=[0,0],phenotype=["immune","tumour"]))
        r=analyze_table(d,[2])
        self.assertEqual(r.image_id.tolist(),["a"])
        self.assertEqual(r.cross.tolist(),[1])

    def test_invalid_edge_limits(self):
        for cap in (float("nan"), float("inf"), 1.5, True, 0):
            with self.subTest(cap=cap):
                with self.assertRaises(ValueError):
                    analyze([[0,0],[1,0]],["immune","tumour"],[2],max_edges=cap)

if __name__=="__main__": unittest.main()
