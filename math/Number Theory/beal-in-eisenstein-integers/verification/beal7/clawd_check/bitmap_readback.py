"""Clawd 2026-12-15: read the search's four bitmaps back from the GPU and check that every value of P has its bit set.

Closes the gap lane beal7chk left open (its hash check rebuilt the bitmaps on the host only). The bitmaps are built
and uploaded exactly as search7.main does (core7.build_P, core7.hashes, search7.bitmap, torch .to(cuda) of the int32
view), for hash family 0 at 2^147. Then:
  1. the device copy is read back and compared word for word with the host bitmap;
  2. for every value v = A + B*w of P and every k, the residue (A + B*R_k) mod Q_k is computed here in Python ints
     (not with core7.hashes) and its bit is tested in the READ-BACK copy.
Mutant (--mutant clearbit): after upload, clear on the device the k=3 bit of one omega-bearing value with norm above
2^110; check 2 must then report at least one missing bit, and check 1 a mismatch.
Usage: python -I bitmap_readback.py [--mutant clearbit]
"""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np
import torch
import core7 as C
import search7 as S

mutant = "--mutant" in sys.argv and sys.argv[sys.argv.index("--mutant") + 1] == "clearbit"
t0 = time.time()
vals, info = C.build_P(147, verbose=False)
allv = list(vals.keys())
print(f"|P| = {len(allv)}; build {time.time()-t0:.0f}s", flush=True)
Qs = [C.prev_prime((1 << 28) - 1), C.prev_prime((1 << 31) - 1), C.prev_prime((1 << 31) - 2 - 1000),
      C.prev_prime((1 << 31) - 1 - 200000)]
Rs = [1234567891 % Qs[0], 987654321, 1597334677 % Qs[2], 1103515245]
print("Q", Qs, "R", Rs, flush=True)
BM = [S.bitmap(C.hashes(allv, Q, R), Q) for Q, R in zip(Qs, Rs)]
dev = torch.device("cuda")
g = lambda a: torch.from_numpy(np.ascontiguousarray(a)).to(dev)
Bg = [g(b.view(np.int32)) for b in BM]
torch.cuda.synchronize()

victim = None
if mutant:
    for v in allv:
        if v[1] != 0 and C.enorm(v) > (1 << 110):
            victim = v
            break
    h = (victim[0] + victim[1] * Rs[2]) % Qs[2]
    w = Bg[2][h >> 5].item()
    Bg[2][h >> 5] = int(np.int32(np.uint32(w & 0xFFFFFFFF) & ~np.uint32(1 << (h & 31))))
    torch.cuda.synchronize()
    print(f"MUTANT clearbit: cleared k=3 bit {h} of value {victim} (norm 2^{C.enorm(victim).bit_length()-1})", flush=True)

total_bad = 0
for k in range(4):
    back = Bg[k].cpu().numpy().view(np.uint32)
    words_diff = int((back != BM[k]).sum())
    Q, R = Qs[k], Rs[k]
    missing = 0
    for a, b in allv:
        h = (a + b * R) % Q
        if not (int(back[h >> 5]) >> (h & 31)) & 1:
            missing += 1
    print(f"hash k={k+1}: device words differing from host {words_diff}; values of P whose bit is unset in the "
          f"read-back copy {missing} of {len(allv)}", flush=True)
    total_bad += words_diff + missing
# 3. the row/column hash arrays the kernel reads (Hpos, Hconj, Hzero), uploaded as search7 does, read back and compared
#    with residues computed here in Python ints.
pos, zero, nneg = C.split_parts(vals)
conjpos = [C.conj(v) for v in pos]
Hpos, Hconj, Hzero = [], [], []
for Q, R in zip(Qs, Rs):
    Hpos.append(C.hashes(pos, Q, R)); Hconj.append(C.hashes(conjpos, Q, R)); Hzero.append(C.hashes(zero, Q, R))
Hg = {"pos": g(np.stack(Hpos).view(np.int32)), "conj": g(np.stack(Hconj).view(np.int32)),
      "zero": g(np.stack(Hzero).view(np.int32))}
torch.cuda.synchronize()
for name, seq in (("pos", pos), ("conj", conjpos), ("zero", zero)):
    back = Hg[name].cpu().numpy().view(np.uint32)
    bad = 0
    for k in range(4):
        Q, R = Qs[k], Rs[k]
        mine = np.fromiter(((a + b * R) % Q for a, b in seq), dtype=np.int64, count=len(seq))
        bad += int((back[k].astype(np.int64) != mine).sum())
    print(f"row/column hashes {name}: {len(seq)} values x 4 hashes, read-back entries differing from my residues {bad}",
          flush=True)
    total_bad += bad
print(f"{'MUTANT clearbit' if mutant else 'BASE'}: total {total_bad} -> {'FAIL' if total_bad else 'PASS'}  "
      f"{time.time()-t0:.0f}s", flush=True)
