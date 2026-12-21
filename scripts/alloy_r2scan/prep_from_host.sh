#!/usr/bin/env bash
set -euo pipefail
ROOT=/home/wug/SiGe_mobility/alloy_r2scan/hgh_relax_64
comp="$1"
cell="$2"
H="$ROOT/$comp/host"
D="$ROOT/$comp/$cell"
hpref=$(grep -o "prefix='[^']*'" "$H/pw.in" | head -1 | sed "s/prefix='//; s/'//")
dpref=$(grep -o "prefix='[^']*'" "$D/pw.in" | head -1 | sed "s/prefix='//; s/'//")
test -d "$H/tmp/$hpref.save"
rm -rf "$D/tmp" "$D/rank0" "$D/RELAX_DONE" "$D/RELAX_FAILED"
mkdir -p "$D/tmp"
cp -a "$H/tmp/$hpref.save" "$D/tmp/$dpref.save"
python3 - "$D/pw.in" <<'PY'
from pathlib import Path
import sys
p=Path(sys.argv[1]); t=p.read_text()
if "startingpot='file'" not in t:
    t=t.replace("  diagonalization='david',\n", "  diagonalization='david',\n  startingpot='file',\n  startingwfc='file',\n")
p.write_text(t)
PY
echo "prepared $D/tmp/$dpref.save from $H/tmp/$hpref.save"
