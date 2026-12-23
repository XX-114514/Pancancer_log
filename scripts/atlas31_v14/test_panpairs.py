import unittest
import numpy as np
import pandas as pd
from panpairs import evaluate, holm, strata


def data():
    x = np.arange(45)
    return pd.DataFrame(dict(source=np.where(x<15,"a","b"), oncotree=np.where(x<15,"A","B"),
                            site="primary_organ_site", depth=25, patient=x.astype(str),
                            x=x, y=np.where(x<15,x,-x)))


class TestPairs(unittest.TestCase):
    def test_equal_weight(self):
        a, details = evaluate(data(),"main",1)
        self.assertAlmostEqual(a["mean"],0)
        self.assertAlmostEqual(a["omit_min"],-1)
        self.assertAlmostEqual(a["p"],1)
        self.assertEqual([r["n"] for r in details],[15,30])

    def test_mask(self):
        t = data()
        t.loc[1,"y"] = np.nan
        self.assertEqual(list(strata(t,"main")),["B"])
        for mode in ["depth50","multi"]:
            self.assertEqual(strata(t,mode),{})

    def test_aggregate(self):
        t = data().iloc[:15]
        more = t.assign(depth=20,y=-t.x)
        z = pd.concat([t, more], ignore_index=True)
        self.assertEqual(strata(z,"main"),{})
        a,_ = evaluate(z,"one",1)
        self.assertEqual(a["n"],15)
        self.assertAlmostEqual(a["mean"],1)

    def test_holm(self):
        np.testing.assert_allclose(holm([.4,.02,.01,.99]),[.8,.06,.04,.99])

    def test_permutation(self):
        a,_ = evaluate(data().iloc[:15],"main",1)
        self.assertAlmostEqual(a["p"],.0001)


if __name__ == "__main__":
    unittest.main()
