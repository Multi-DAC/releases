"""Build the REPORT table from out/*.log (frozen-script logs only) and recheck the Eisenstein controls vs ref/."""
import re

A, B = {}, {}
for line in open('out/gauss-A.log'):
    m = re.match(r'A ring=gauss p=(\d+) L=192 N_max=(\d+) pis=(\[.*?\]) \|S\|=(\d+) S_indep=(\S+) hits=(\d+) '
                 r'primitive=(\d+).*zero-control: trivial=(\d+) expected=(\d+) nonzero=(\d+) (\w+) time=([\d.]+)s', line)
    if m:
        A[int(m[1])] = m.groups()[1:]
for line in open('out/gauss-B.log'):
    m = re.match(r'B ring=gauss p=(\d+) L=192 N_max=(\d+) E=(\d+) .*trivial=(\d+) \(expected (\d+) = 3E\+1 (\w+)\) '
                 r'nontrivial=(\d+) primitive=(\d+) time=([\d.]+)s', line)
    if m:
        B[int(m[1])] = m.groups()[1:]
b13 = []
for k in range(3):
    for line in open('out/gauss-B13-part%dof3.log' % k):
        m = re.match(r'B ring=gauss p=13 L=192 N_max=(\d+) E=(\d+) xpart=\d/3 \(x count (\d+)\) trivial=(\d+) '
                     r'\(expected (\d+) (\w+)\) nontrivial=(\d+) primitive=(\d+) time=([\d.]+)s', line)
        if m:
            b13.append(m.groups())
assert len(b13) == 3
n13, e13 = b13[0][0], int(b13[0][1])
triv13 = sum(int(g[3]) for g in b13)
nt13 = sum(int(g[6]) for g in b13)
t13 = sum(float(g[8]) for g in b13)
assert sum(int(g[2]) for g in b13) == e13 + 1 and all(g[0] == n13 for g in b13)
B[13] = (n13, str(e13), str(triv13), str(3 * e13 + 1), 'OK' if triv13 == 3 * e13 + 1 else 'MISMATCH', str(nt13), '0',
         '%.1f' % t13)
primes = [p for p in range(13, 192) if all(p % d for d in range(2, int(p ** .5) + 1))]
assert sorted(A) == primes and sorted(B) == primes, (sorted(A), sorted(B))
print('| p | N_max | E | primes above p | \\|S\\| | S = indep. S | Method A hits xyz!=0 / primitive '
      '| A zero-control (found = expected) | Method B trivial (= 3E+1) | Method B hits xyz!=0 | time A / B |')
print('|---|---|---|---|---|---|---|---|---|---|---|')
for p in primes:
    a, b = A[p], B[p]
    assert a[0] == b[0], p
    print('| %d | %s | %s | %s | %s | %s | %s / %s | %s = %s %s | %s %s | **%s** | %ss / %ss%s |' % (
        p, b[0], b[1], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[9], b[2], b[4], b[5], a[10], b[7],
        ' (3 parts)' if p == 13 else ''))

# Eisenstein controls against ref/
ref = {}
for line in open('ref/run3-lean186-S.log'):
    m = re.match(r'p=(\d+) \|S\|=(\d+) hits=(\d+) primitive=(\d+) primitive_all_units=(\w+) '
                 r'\| mutant\(no units in S\): primitive=(\d+)', line)
    if m:
        ref[int(m[1])] = m.groups()[1:]
mine = {}
for line in open('out/ctrl-eis-A.log'):
    m = re.match(r'A ring=eis p=(\d+) .* \|S\|=(\d+) S_indep=(\S+) hits=(\d+) primitive=(\d+) primitive_all_units=(\w+) '
                 r'\| mutant\(no units in S\): primitive=(\d+) \| zero-control: .* (OK|FAIL) time', line)
    if m:
        mine[int(m[1])] = (m[2], m[4], m[5], m[6], m[7])
        assert m[3] == 'same' and m[8] == 'OK'
print()
print('eis A: %d primes in ref, identical (|S|, hits, primitive, all_units, mutant) to ref S log: %s' % (
    len(ref), ref == mine))
refb = {int(m[1]): (m[2], m[3]) for m in
        re.finditer(r'p=(\d+) .*?brute: (\d+) elements, (\d+) hits', open('ref/run3-lean186-brute.log').read())}
mb = {int(m[1]): (m[2], m[3]) for m in
      re.finditer(r'B ring=eis p=(\d+) L=186 N_max=\d+ E=(\d+) .*?nontrivial=(\d+)', open('out/ctrl-eis-B.log').read())}
print('eis B (E, hits):', mb, 'match ref:', all(refb[p] == mb[p] for p in mb), sorted(mb))
