# Every run of the path search; those that stop before half a turn are kept. Arguments: Ns m L seed.
# Runs 1-37 are the ones the paper reports. Runs 38-54 repeat runs 1-17 with other seeds; they were made on 22 December 2026, for this release.
# JOBS runs go side by side; the output is printed in the order of the list.
PY=${PY:-python}; JOBS=${JOBS:-6}; tmp=$(mktemp -d)
cat > "$tmp/list" <<'LIST'
follow.py 2 0.7 8 1
follow.py 2 1.3 8 2
follow.py 2 0.4 9 3
follow.py 3 0.7 12 1
follow.py 3 1.0 12 2
follow.py 3 1.5 12 3
follow.py 4 0.7 16 1
follow.py 2 1.3 12 1
follow.py 2 1.3 16 2
follow.py 2 1.0 12 3
follow.py 2 1.6 14 4
follow.py 2 0.4 14 5
follow.py 3 1.3 20 6
follow.py 3 1.0 20 7
follow.py 2 1.3 20 8
follow.py 2 1.0 16 9
follow.py 2 0.4 20 10
follow_guarded.py 2 1.3 12 1
follow_guarded.py 2 1.3 14 2
follow_guarded.py 2 1.3 16 3
follow_guarded.py 2 1.0 12 4
follow_guarded.py 2 1.0 14 5
follow_guarded.py 2 1.2 14 6
follow_guarded.py 2 1.5 12 7
follow_guarded.py 3 1.6 18 8
follow_guarded.py 3 1.3 18 9
follow_guarded.py 2 1.8 14 10
follow_guarded.py 3 1.5 16 11
follow_guarded.py 2 1.1 14 12
follow_guarded.py 2 3.3 8 1
follow_guarded.py 2 3.6 14 2
follow_guarded.py 3 3.3 12 3
follow_guarded.py 3 3.2 15 4
follow_guarded.py 2 2.4 14 5
follow_guarded.py 3 3.4 12 6
follow_guarded.py 2 2.9 14 7
follow_guarded.py 3 3.1 14 8
follow.py 2 0.7 8 2
follow.py 2 1.3 8 3
follow.py 2 0.4 9 4
follow.py 3 0.7 12 5
follow.py 3 1.0 12 6
follow.py 3 1.5 12 7
follow.py 4 0.7 16 8
follow.py 2 1.3 12 11
follow.py 2 1.3 16 12
follow.py 2 1.0 12 13
follow.py 2 1.6 14 14
follow.py 2 0.4 14 15
follow.py 3 1.3 20 16
follow.py 3 1.0 20 17
follow.py 2 1.3 20 18
follow.py 2 1.0 16 19
follow.py 2 0.4 20 20
LIST
export PY tmp; n=0
while read -r a; do n=$((n+1)); printf '%03d %s\n' $n "$a"; done < "$tmp/list" | xargs -P "$JOBS" -L 1 sh -c 'k=$0; "$PY" -B "$@" > "$tmp/$k.out" 2>&1'
n=0; while read -r a; do n=$((n+1)); echo "== $a"; cat "$tmp/$(printf '%03d' $n).out"; done < "$tmp/list"
echo "== wallcheck.py"; "$PY" -B wallcheck.py 2>&1; rm -rf "$tmp"
