"""Run with python scripts/check_ici_l4_next_run.py."""
import numpy as np
import pandas as pd
import ici_l4_next_run as run

a = pd.DataFrame({"M":[.7,.29,.005,.005]})
b = a.iloc[2:]
assert np.isclose(run.w_cosine_match(a,b)[1],.00933194816)
vectors = [pd.DataFrame({"M":[np.cos(t),np.sin(t)]}) for t in np.deg2rad([45,65,25])]
assert not run.aligned_oof(*vectors)
assert run.aligned_oof(a,a,a) == ["M"]
jobs = {f"3v_draw{i:02d}":1 for i in range(1,11)}
jobs.update({f"3v_loso_minus_{s}":1 for s in run.SOURCES})
assert run.core3_status(jobs) == "incomplete"
jobs.update({f"3v_seed{i}":1 for i in range(1,4)})
assert run.core3_status(jobs) == "pass"
jobs.update({f"3v_draw{i:02d}":0 for i in range(1,4)})
assert run.core3_status(jobs) == "unstable"
q = run.joint_bh([.01,.04,.001],[.02,.01,np.nan])
assert np.allclose(q[:2],[.06,.06]) and np.isnan(q[2])
for gate, gene, expected in [("failed",.01,"exploratory"),("robust_candidate",np.nan,"incomplete"),
                              ("robust_candidate",.01,"associated")]:
    assert run.clinical_label("DIALOGUE","evaluable_multi_source",gate,.01,gene) == expected
df = pd.DataFrame([("A",1,"pre",1),("A",1,"post",1.1),("A",2,"pre",2),("A",2,"post",2.1),
                   ("B",1,"pre",1),("B",1,"post",1.2),("B",1,"post",1.4)],
                  columns=["source","pat_uid","phase_harmonised","score"])
out = run.raw_cd8(df)
assert out["n"] == 3 and np.isclose(out["equal_source_delta"],.2)
assert np.isclose(out["effects"]["A"],.1)
print("PASS cosine, OOF, scheduled fits, joint BH, clinical labels, paired raw CD8")
