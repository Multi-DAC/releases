"""Control for verify7.py: tamper one hit (Z, primitive flag, or a representation exponent) in a copy of a result JSON;
verify7 must reject each. Usage: python -I tamper7.py Z|prim|rep OUT_JSON [SRC_JSON]"""
import json, sys
src = sys.argv[3] if len(sys.argv) > 3 else "ctl_N70.json"
R = json.load(open(src))
mode = sys.argv[1]
h = R["hits"][5]
if mode == "Z":
    h["Z"][0] += 1
elif mode == "prim":
    h["primitive"] = not h["primitive"]
elif mode == "rep":
    b, m = h["repX"][0]
    if m:
        h["repX"][0] = [b, 6]
    else:
        h["repX"][0] = [[2, 0], 0]
json.dump(R, open(sys.argv[2], "w"))
