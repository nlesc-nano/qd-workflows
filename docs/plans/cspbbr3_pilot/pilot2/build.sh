#!/bin/bash
# Build one pilot dot with the fixed QD_builder (branch fix/abx3-removal-order) and open it in Kristyx.
# ./build.sh cut_m27_k27            uses recipes/cut_m27_k27.yaml
# ./build.sh path/to/my.yaml        any recipe of your own
# Output: my_builds/<name>.xyz and my_builds/<name>.log (the log lists every atom removed or added, in order).
QDB=/Users/ivaninfante/Documents/University/escience/QD_builder
FIX=$QDB/.claude/worktrees/abx3-fix2/src
CIF=$QDB/examples/library/cifs/CsPbBr3_cubic.cif
here="$(cd "$(dirname "$0")" && pwd)"
y="$1"; [ -f "$y" ] || y="$here/recipes/$1.yaml"
name="$(basename "$y" .yaml)"
PYTHONPATH=$FIX /Users/ivaninfante/miniforge3/envs/qd_builder/bin/nc-builder "$CIF" "$y" \
  -o "$here/my_builds/$name.xyz" --positive-q-mode remove --verbose > "$here/my_builds/$name.log" 2>&1
grep -E "^remove |^add |^prepass|\\[batch|\\[strategy\\] no outer|displace|lattice units|Placed ligand|^number of" "$here/my_builds/$name.log" | cut -c1-150
# The builder writes the halides it added as Cl; <name>_Br.xyz has them as Br.
if [ -f "$here/my_builds/$name.xyz" ]; then
  sed 's/^Cl /Br /' "$here/my_builds/$name.xyz" > "$here/my_builds/${name}_Br.xyz"
  open -a /Applications/Kristyx.app "$here/my_builds/${name}_Br.xyz"
fi
