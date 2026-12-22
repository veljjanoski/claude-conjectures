"""Sanity checks for ta_scan.py on tiny hand-made sequences."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
import ta_scan as s

def codes(seq):
    return s.LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]

# 1) counts on a known window: "TATATATANN" + lowercase handled
seq = "TATAtataNN" + "ACGTACGTAC"
t = s.scan([("x", codes(seq))], 10)
assert t["base"].tolist() == [[4, 0, 0, 4], [3, 3, 2, 2]], t["base"]
assert t["dinuc"][0, s.T * 4 + s.A] == 4          # TA x4 in window 1
assert t["dinuc"][0, s.A * 4 + s.T] == 3          # AT x3
assert t["pairs"].tolist() == [7, 9]              # pairs touching N excluded; no pair spans windows
assert t["dinuc"][1, s.T * 4 + s.A] == 2          # gTAc x2 in ACGTACGTAC
# 2) trailing partial window dropped
assert len(s.scan([("x", codes("ACGT" * 6))], 10)["start"]) == 2
# 3) distinct 10-mer fraction: pure tandem repeat vs. brute force on random
rng = np.random.default_rng(1)
rand = "".join(rng.choice(list("ACGT"), 2000))
rep = "ACGTTGCA" * 250
withn = rand[:500] + "N" * 30 + rand[530:]
for q in (rand, rep, withn):
    got = s.distinct_kmer_fraction(codes(q).reshape(1, -1))[0]
    kms = [q[i:i + 10] for i in range(len(q) - 9) if "N" not in q[i:i + 10]]
    want = len(set(kms)) / len(kms)
    assert abs(got - want) < 1e-12, (got, want)
assert np.isnan(s.distinct_kmer_fraction(codes("N" * 50).reshape(1, -1))[0])
# 4) random sequence has TA ratio ~1; TA->TG-mutated sequence ~0
t = s.scan([("r", codes(rand * 50))], 2000)
f = t["base"] / t["base"].sum(1)[:, None]
r = t["dinuc"][:, 12] / (f[:, 3] * f[:, 0] * t["pairs"])
assert 0.8 < r.mean() < 1.2, r.mean()
mut = (rand * 50).replace("TA", "TG")
t = s.scan([("m", codes(mut))], 2000)
assert t["dinuc"][:, 12].sum() == 0
print("all checks passed")
