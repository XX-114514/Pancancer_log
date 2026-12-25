"""Synthetic counterexamples for audited source fragments; no patient data."""
import ast
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import norm, rankdata
ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "inventories/analysis/2026-12-25/ici_l4_gemini_execution_review_v1"
tree = ast.parse((ART / "source_excerpts.py.txt").read_text())
env = dict(np=np, pd=pd, linear_sum_assignment=linear_sum_assignment, norm=norm, rankdata=rankdata)
exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n, ast.FunctionDef)], type_ignores=[]), "audited_fragments", "exec"), env)
a = pd.DataFrame({"M": [.70,.29,.005,.005]}, index=["lost_A","lost_B","shared_A","shared_B"])
b = pd.DataFrame({"M": [.5,.5]}, index=["shared_A","shared_B"])
_, reported = env["w_cosine_match"](a,b)
b_full = b.reindex(a.index, fill_value=0).to_numpy().ravel()
union_cos = float(a.to_numpy().ravel() @ b_full / (np.linalg.norm(a)*np.linalg.norm(b_full)))
df = pd.DataFrame({"source": ["synthetic"]*10, "pat_uid": np.repeat(np.arange(5),2), "phase_harmonised": ["pre","post"]*5})
vals=np.array([[1+i,1.1+i] for i in range(5)]).ravel()
rank_delta=float(env["build_paired_deltas"](df,vals)["delta"].mean())
clin=pd.DataFrame({"status":["evaluable_multi_source"]*2,"q_perm":[.01,.01],"q_gene_null":[np.nan,.01],"gate_status":["failed:unstable"]*2})
env["CLIN"]=clin
exec(compile(ast.Module(body=[n for n in tree.body if isinstance(n, ast.Assign)], type_ignores=[]),"audited_verdict","exec"),env)
env.update(g2i={f"g{i}":i for i in range(10)}, U=[0], unit_meas_strict=np.ones((1,10),dtype=bool))
signed=float(env["score_unit_signed_masked"](np.arange(10,dtype=float)[None,:], np.array([20]),[f"g{i}" for i in range(8)],["g8","g9"])[0])
power=pd.read_csv(ROOT/"inventories/analysis/2026-12-25/ici_atlas_v2_L4_niche_v1/power_mde_simulation.tsv",sep="\t")
s=power["mde_80pct_alpha05"]
try:
    s[s.ne("NA")].str.replace(">", "", regex=False)
    plot_error=None
except AttributeError as e:
    plot_error=str(e)
out={"synthetic_only":True,"cosine_intersection_reported":reported,"cosine_union":union_cos,"raw_paired_delta":.1,"implemented_rank_delta":rank_delta,"failed_structure_verdicts":clin.verdict.tolist(),"two_gene_negative_side_score":signed,"power_dtype":str(s.dtype),"missing_MDE_retained_by_string_filter":int(s[s.ne("NA")].isna().sum()),"plot_error":plot_error,"OOF_reference_cosines":[float(np.cos(np.deg2rad(20)))]*2,"OOF_other_pair_cosine":float(np.cos(np.deg2rad(40)))}
assert reported > .999 and union_cos < .01
assert all(v=="confirmed_candidate_q_lt_0.05" for v in clin.verdict)
assert abs(rank_delta-.1)>.2 and np.isfinite(signed) and plot_error
(ART/"counterexamples.json").write_text(json.dumps(out,ensure_ascii=False,indent=2)+"\n")
print(json.dumps(out,ensure_ascii=False,indent=2))
