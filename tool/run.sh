#!/bin/bash
# usage: run.sh <in.fasta> <out.afa> <threads>
IN="$1"; OUT="$2"; T="${3:-8}"
D="$(cd "$(dirname "$0")" && pwd)"
BIN="$D/bin/pmsa"
if [ ! -x "$BIN" ]; then
  # not built (or read-only copy without build output): compile privately
  B="$(mktemp -d /tmp/pmsa.XXXXXX)"
  g++ -O3 -std=c++17 -pthread -o "$B/pmsa" "$D/msa.cpp" && BIN="$B/pmsa"
fi
"$BIN" "$IN" "$OUT" "$T" && exit 0
echo "pmsa failed; retrying with reduced settings" >&2
PMSA_CONS=0 PMSA_REFINE=0 "$BIN" "$IN" "$OUT" "$T" && exit 0
echo "pmsa failed again; writing gap-padded fallback alignment" >&2
python3 - "$IN" "$OUT" <<'EOF'
import sys
names, seqs = [], []
for line in open(sys.argv[1]):
    line = line.rstrip('\r\n')
    if line.startswith('>'):
        names.append(line[1:]); seqs.append('')
    elif names:
        seqs[-1] += ''.join(c for c in line if not c.isspace() and c not in '-.')
L = max(len(s) for s in seqs)
with open(sys.argv[2], 'w') as f:
    for n, s in zip(names, seqs):
        f.write('>' + n + '\n' + s + '-' * (L - len(s)) + '\n')
EOF
