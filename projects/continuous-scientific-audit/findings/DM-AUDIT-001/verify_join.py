"""Independent receipt-level replay; no imports from research solver."""
from fractions import Fraction as F
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

ROOT = Path(sys.argv[1])
NAMES = [
    "early-pole-native-cold-lowest-signed-moments-2026-11-28.json",
    "early-pole-native-d8-lowest-complete-2026-11-28.json.gz",
    "early-pole-native-d8-complete-upper-union-2026-11-28.json",
    "early-pole-native-full-cold-support-2026-11-28.json",
]
HASHES = [
    "987ae6727957c1acd5e595ef1b9d24f74885d82246b6c305a1b9de631bf96104",
    "37723fe26fda39ab498f600fd618daf2150a16639670db68eb2c36ce2b41a29d",
    "5716987fcea786b92fcbb72b434a482603b9c1212fafa9d30cf911fa7a2dfaeb",
    "0bc0e13498d51a399a2d2d81e35808a8f7a4b7b6f9cf747458d7291deb813000",
]

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

raw = [(gzip.decompress((ROOT / n).read_bytes()) if n.endswith(".gz")
        else (ROOT / n).read_bytes()) for n in NAMES]
require([sha256(x).hexdigest() for x in raw] == HASHES, "receipt SHA mismatch")
low, d8, upper, final = map(json.loads, raw)
require(final["input_sha256"] == HASHES[:3], "input SHA mismatch")
require(low["q"] == d8["q"] == [1e-6, 3e-6] and
        upper["exact_joined_q"] == [3e-6, 1.5e-5] and
        final["q"] == [1e-6, 1.5e-5] and final["exact_shared_cut"] == 3e-6, "domain")
require(low["held_n"] == d8["held_n"] == upper["common_held_n"] == final["held_n"] > 0, "occupation")
require(d8["strict_gate"] == 6e-5 and d8["exact_ids"] == list(range(36)) and
        len(d8["weighted_and_raw_max_drift"]) == 2 and
        all(0 <= x <= 6e-5 for x in d8["weighted_and_raw_max_drift"]), "gate")
require(len(d8["node_hashes"]) == 2, "meshes")
for k, mesh in enumerate(d8["node_hashes"]):
    require(set(mesh) == {f"upper-{j:03d}-{i:02d}.json" for j in range(36)
                          for i in range(2**(k+2))} and
            all(len(h) == 64 and all(c in "0123456789abcdef" for c in h)
                for h in mesh.values()), "node manifest")
for i, (level, count) in enumerate(zip((2, 4, 8), (1, 3, 3))):
    if i < 2:
        a = low["charts"][i]
        require(a["level"] == level and a["moment_count"] == count, "low chart")
        l = [x["exact_accumulated_inputs"] for x in a["observed"]]
    else:
        l = [x["exact"] for x in d8["net_weighted"]]
    u, f = upper["by_level"][i], final["by_level"][i]
    require(u["level"] == f["level"] == level and u["moment_count"] == f["moment_count"] == count
            and len(l) == len(u["joined"]) == len(f["observed"]) == count, "chart")
    for j, (a, b, row) in enumerate(zip(l, u["joined"], f["observed"])):
        x = list(map(F, a))
        y = list(map(F, b["exact_accumulated_inputs"]))
        z = list(map(F, row["exact_accumulated_inputs"]))
        require(x[0] <= x[1] and y[0] <= y[1], "input ordering")
        require([x, y] == [list(map(F, q)) for q in row["support_parts_exact"]], "parts")
        require([x[k] + y[k] for k in (0, 1)] == z, "sum")
        require(int(z[0] > 0)-int(z[1] < 0) == row["strict_sign"], "sign")
        w = row["observed_held_box"]
        require(F(w[0]) <= z[0] and F(w[1]) >= z[1], "outward rounding")
        print(level, ("number", "energy", "centered_energy")[j], row["strict_sign"], w)
