"""Compare a checks4 plant run with the production run run_N147_final.json: real hits (kind, i, j, X, Y, Z) and family
counts must be unchanged. Usage: python -I compare_real.py RUN.json [REF.json]"""
import sys, json, os
here = os.path.dirname(os.path.abspath(__file__))
run = json.load(open(sys.argv[1]))
ref = json.load(open(sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(here), "run_N147_final.json")))
key = lambda h: (h["kind"], h["i"], h["j"], tuple(h["X"]), tuple(h["Y"]), tuple(h["Z"]))
a = {key(h) for h in run["hits"]}; b = {key(h) for h in ref["hits"]}
print(f"real exact hits: run {run['exact_hits']} ({len(a)} distinct), ref {ref['exact_hits']} ({len(b)} distinct); "
      f"run-ref {len(a - b)}, ref-run {len(b - a)}; {'SAME' if a == b else 'DIFFERENT'}")
for h in sorted(b - a)[:10]:
    print("  lost real hit:", h[:3])
fk, fr = run["family_kernel"], ref["family_kernel"]
print(f"family kernel counts: run {fk}, ref {fr}, expected {run['family_expected']}; "
      f"{'SAME' if fk == fr else 'DIFFERENT'}; run matches its expected: {fk == run['family_expected']}")
print(f"primitive non-unit: run {run['hits_primitive_nonunit']}, ref {ref['hits_primitive_nonunit']}; "
      f"survivors run {run['survivors']}, ref {ref['survivors']}; |P| run {run['P']} ref {ref['P']}")
p = run.get("plant")
if p:
    print(f"plant: n {p['n']}, found exactly once {p['found_exactly_once']}, missing {p['missing']}, duplicates "
          f"{p['duplicates']}, extra hits on planted sums {p['extra_hits_on_planted_sums']}; missing by kind "
          f"{p['missing_by_kind']}; by tag {p['missing_by_tag']}")
