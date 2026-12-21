import numpy as np
import pandas as pd
import pytest
from variants import variants
from retention import match


def fixture():
    x = pd.DataFrame(dict(group=list("AAAABB"), cluster=[0,1,2,3,0,1],
                          state=["ISG","ISG","ISG?","-","ISG","-"],
                          grade=list("ABACCQ"), needs_review=[False,True,False,False,False,True]))
    f = pd.DataFrame({"group": x.group.values, "sample":[.2,.3,.4,.1,.6,.4]},
                     index=x.group+":"+x.cluster.astype(str))
    return x, f


def test_state_and_fixed_denominator():
    x, f = fixture()
    out = variants(x.iloc[::-1], f)
    assert len(out["state"]) == 5
    assert out["state"].loc["A:state_ISG","sample"] == .5
    assert out["state"].loc["B:state_ISG","sample"] == .6
    assert out["ab"].index.tolist() == ["A:0","A:2"]
    np.testing.assert_allclose(out["ab"]["sample"], [.2,.4])


def test_incomplete_input():
    x, f = fixture()
    with pytest.raises(ValueError):
        variants(x.iloc[:-1], f)
    x["needs_review"] = x.needs_review.astype(object)
    x.loc[0,"needs_review"] = None
    with pytest.raises(ValueError):
        variants(x, f)


def test_one_to_one():
    y = pd.DataFrame(np.eye(5))
    assert match(y, y.iloc[:,::-1]).equals(y)
    with pytest.raises(ValueError):
        match(y, y.iloc[::-1])
