import sys
p = sys.argv[1]; s = open(p).read()
R = [
("<title>CsPbBr3 family tree</title>", "<title>CsPbBr3 closed-octahedra map</title>"),
('content="Interactive family tree of CsPbBr3 perovskite nanocrystal shapes cut from the cubic lattice, joined by single-layer growth steps.',
 'content="Interactive family tree of the closed-octahedra CsPbBr3 map: Wulff frameworks of the Pb sublattice from Cs4PbBr6 up, every Pb with six Br and Cs by neutrality, joined unit by unit.'),
("<h1>CsPbBr<sub>3</sub> family tree</h1>", "<h1>CsPbBr<sub>3</sub> closed-octahedra map</h1>"),
("""  <p class="lede">Every dot of the dense Wulff scan of cubic CsPbBr<sub>3</sub>, as built by QD_builder <span id="qdbRev"></span>
  (not relaxed), the layer steps that join them and the states in between, and the map rebuilt on them. Before any
  relaxation: <b>new</b> marks a map structure the old map does not have (to relax), <b>unchanged</b> one the old map
  has already relaxed, and the review panel below also lists the old map structures that drop out. Click a dot or a
  state to see it and the recipe that rebuilds it.</p>""",
"""  <p class="lede">The map with closed octahedra (agreed 10 December): every Pb keeps its six Br and Cs is set by
  neutrality. The dots are the Wulff cuts of the Pb sublattice, from Cs<sub>4</sub>PbBr<sub>6</sub> up; between a
  parent and its child, the states add one closed unit at a time (CsBr and PbBr<sub>2</sub> together). Built by
  QD_builder <span id="qdbRev"></span>, not relaxed. Stage A, the states of every link from a parent of up to 200 Pb, is
  built: <b>new</b> marks a structure to relax, <b>relaxed already</b> one the old map has relaxed. Click a dot or a
  state to see it and the recipe that rebuilds it.</p>"""),
('<button data-v="map" aria-pressed="true">new map</button>', '<button data-v="map" aria-pressed="true">stage A</button>'),
('<div class="sub">Parents (one layer fewer)</div>', '<div class="sub">Parents (largest Wulff dots it contains)</div>'),
('<div class="sub">Children (one layer more)</div>', '<div class="sub">Children (smallest Wulff dots that contain it)</div>'),
('<div class="sub">States between the selected dot and each child</div>', '<div class="sub">States between the selected dot and each child, one closed unit per step</div>'),
('<div class="sub">Review the new map before relaxing</div>', '<div class="sub">Review stage A before relaxing</div>'),
('<button data-v="kept" aria-pressed="false">unchanged</button><button data-v="rem" aria-pressed="false">dropped out</button>',
 '<button data-v="kept" aria-pressed="false">relaxed already</button><button data-v="rem" aria-pressed="false">old dots dropped</button>'),
('<button data-v="step" aria-pressed="false">step states</button>', '<button data-v="step" aria-pressed="false">unit states</button>'),
]
for a, b in R:
    assert s.count(a) == 1, a[:60]; s = s.replace(a, b)
# method section
i, j = s.index('<section>\n  <h2>How it is made</h2>'), s.index('</main>')
s = s[:i] + """<section>
  <h2>How it is made</h2>
  <ul class="method" style="margin-top:.6rem">
    <li><b>Closed rule.</b> A state is fixed by its set of Pb. Br sits on all six octahedron sites of every Pb; Cs is
      added to neutrality (N<sub>Cs</sub> = N<sub>Br</sub> − 2 N<sub>Pb</sub>) on the A sites with the most Br around them,
      ties broken by the builder's order for removing Cs from the envelope. On {100} cubes this is the CsBr-terminated cube atom for atom.
      QD_builder option <span class="mono">passivation.closed_octahedra</span>.</li>
    <li><b>Dots.</b> Every Wulff cut of the Pb sublattice around a Pb or a Cs centre, bounded by {100}, {110} and {111}
      planes, keeping only Pb that share at least 3 corners (applied repeatedly), up to 2,000 Pb: 185 dots. Every cut smaller
      than the 8-Pb cube shrinks to one Pb under the corner rule, so the single root is Cs<sub>4</sub>PbBr<sub>6</sub>.
      Each dot is rebuilt by the builder from its recipe (facet distances, centre, closed mode) with exactly the enumerated Pb set.</li>
    <li><b>Links.</b> A child contains a translated copy of its parent (either centre). Only direct links are drawn: a
      link is left out when a route through another dot joins the same two dots (470 links).</li>
    <li><b>States in between.</b> One closed unit per step: one Pb with its octahedron, and Cs to neutrality, so CsBr and
      PbBr<sub>2</sub> always go on together. The next Pb is the site sharing the most corners with the current dot
      (kink first); on ties, the one nearest the last added, so a facet is finished before the next opens. A unit is
      CsPbBr<sub>3</sub> in 71 % of the steps, CsPbBr<sub>3</sub> + CsBr in 27 % and CsPbBr<sub>3</sub> + 2 CsBr in 2 %.
      A state reached from several links is one node (Pb set up to the 48 O<sub>h</sub> operations and translations).
      A chip label +k is the k-th unit added on that link. In the viewer the added octahedra (Pb and their own Br) keep
      their colour and the rest is dimmed.</li>
    <li><b>Stage A.</b> The states of every link whose parent has up to 200 Pb: 2,111 structures (up to 329 Pb). A
      structure already relaxed in the old map (same as-built atoms, by structure key) keeps its relaxation; the rest are to
      relax. Larger links (stage B, 14,058 states for parents up to 600 Pb) are not built. The open dots of the old map
      (PbBr<sub>2</sub>-terminated or with open Pb) drop out; they are listed in the review panel.</li>
    <li><b>Position.</b> Left to right is the number of Pb on a square-root scale. The vertical position has no meaning:
      a dot sits near the mean height of its parents.</li>
    <li><b>Not on this page.</b> Any energy. The structures are lattice builds before relaxation.</li>
  </ul>
</section>
""" + s[j:]
J = [
("const MAPC = { new: ['--mNew', 'new in the map (to relax)'], kept: ['--mKept', 'in the map, unchanged (relaxed already)'], out: ['--mOut', 'not in the map'] };",
 "const MAPC = { new: ['--mNew', 'stage A, to relax'], kept: ['--mKept', 'stage A, relaxed already'], out: ['--mOut', 'beyond stage A (not in the relaxation list yet)'] };"),
("  st.lab = chain.map(x => { seen[x[1]] = (seen[x[1]] || 0) + 1; return `${x[1]}/${NPL[f]}` + (tot[x[1]] > 1 ? ' ' + 'abcdefghijklmnop'[seen[x[1]] - 1] : ''); });",
 "  st.lab = chain.map(x => `+${x[1]}`);"),
("    [EDGES.length.toLocaleString('en'), 'direct layer steps'], [roots, 'dots with no parent'], [cubes, 'cubes'],\n    [DOTS.filter(d => d.term === 'csbr').length + ' / ' + DOTS.filter(d => d.term === 'pbbr').length, 'CsBr / PbBr₂ outer layer'],\n    [addx, 'dots with added Br']];",
 "    [EDGES.length.toLocaleString('en'), 'direct links'], [roots, 'root: ' + DOTS.filter(d => !d.par.length).map(d => d.formula).join(', ')], [cubes, 'cubes']];"),
("  if (STATES.length) rows.push([STATES.length.toLocaleString('en'), 'states between dots, parents up to ' + D.mmax + ' Pb']);",
 "  if (STATES.length) rows.push([STATES.length.toLocaleString('en'), 'unit states between dots, parents up to ' + D.mmax + ' Pb']);"),
("    rows.push([(M.new[0] + M.new[1]).toLocaleString('en'), `map structures: ${M.new[0]} dots + ${M.new[1].toLocaleString('en')} states (old map ${M.old[0]} + ${M.old[1].toLocaleString('en')})`],\n      [nNew.toLocaleString('en'), 'new: to relax'], [nKept.toLocaleString('en'), 'unchanged: relaxed already'], [D.removed.length.toLocaleString('en'), 'old map structures that drop out']); }",
 "    rows.push([(M.new[0] + M.new[1]).toLocaleString('en'), `stage A: ${M.new[0]} dots + ${M.new[1].toLocaleString('en')} unit states`],\n      [nNew.toLocaleString('en'), 'to relax'], [nKept.toLocaleString('en'), 'relaxed already (old map)'], [D.removed.length.toLocaleString('en'), `old map dots that drop out (of ${M.old[0]})`]); }"),
("let MAXPB = 200, COL = 'map'", "let MAXPB = 600, COL = 'map'"),
("const chipHTML = ([i, f]) => { const d = DOTS[i]; return `<button class=\"chip\" data-i=\"${i}\"><i style=\"background:${colour(d)}\"></i>${d.label} · {${f.join('}+{')}}</button>`; };",
 "const chipHTML = ([i, f]) => { const d = DOTS[i]; return `<button class=\"chip\" data-i=\"${i}\"><i style=\"background:${colour(d)}\"></i>${d.label} · ${f.join(', ')}</button>`; };"),
("    ['cut centre', d.cen.join(', ')], ['shape', d.cube ? 'cube' : 'planes ' + d.carves.map(c => '{' + c.split('+').join('}+{') + '}').join(' or ')]];",
 "    ['cut centre', d.cen.join(', ')], ['Wulff levels (a/2)', d.H.join(', ') + ' for {100}, {110}, {111}'], ['shape', d.cube ? 'cube' : 'planes ' + d.carves.map(c => '{' + c.split('+').join('}+{') + '}').join(' or ')], ['map', MAPC[d.ms][1]]];"),
("    ['surface share', fr || '–'],", "    ['outer Pb on', fr || '–'],"),
("  RECIPE_TXT = `# Cs${t.cs} Pb${t.pb} Br${t.br}` + (t.cl ? ` + ${t.cl} added halide (written as Cl)` : '') + `  (${t.n} atoms, key ${t.key})\\n# QD_builder ${RB.qdb}, positive-q-mode ${RB.mode}, -r ${yNum(r0)}\\n` + yaml(pre) + '\\nfacets:\\n' + facets + '\\n';",
 "  RECIPE_TXT = `# Cs${t.cs} Pb${t.pb} Br${t.br}  (${t.n} atoms, key ${t.key})\\n# QD_builder ${RB.qdb}: closed octahedra on this explicit Pb set (Å)\\n` + yaml(pre) + '\\n' + sites + '\\n';"),
]
for a, b in J:
    assert s.count(a) == 1, a[:70]; s = s.replace(a, b)
# recipeState: closed b_sites from the decoded Pb positions
a = s[s.index("function recipeState(t) {"):s.index("function recipeNone(txt)")]
s = s.replace(a, """function recipeState(t) {
  const y = document.getElementById('rYaml'), run = document.getElementById('rRun'), note = document.getElementById('rNote');
  if (!ATOMS) { recipeNone('Structure not loaded.'); return; }
  const pb = []; for (let i = 0; i < ATOMS.n; i++) if (ATOMS.S[i] === 1) pb.push([0, 1, 2].map(k => yNum(ATOMS.P[3 * i + k])));
  const pre = JSON.parse(JSON.stringify(RB.preset)); delete pre.passivation.closed_octahedra;
  pre.facets = [{ hkl: '100', gamma: 1.0, scope: 'family' }]; pre.construction_origin = { center_on_species: 'Pb' };
  const sites = '# closed mode with an explicit Pb set (any frame on the Pb lattice)\\nclosed_octahedra_b_sites:\\n' + pb.map(p => `  - [${p.join(', ')}]`).join('\\n');
  RECIPE_NAME = `CsPbBr3_closed_${t.key.slice(0, 8)}.yaml`;
  RECIPE_TXT = `# Cs${t.cs} Pb${t.pb} Br${t.br}  (${t.n} atoms, key ${t.key})\\n# QD_builder ${RB.qdb}: closed octahedra on this explicit Pb set (Å)\\n` + yaml(pre) + '\\n' + sites + '\\n';
  RECIPE_TXT = RECIPE_TXT.replace('closed_octahedra_b_sites:', '# put the list below under passivation: closed_octahedra: b_sites:\\nclosed_octahedra_b_sites:');
  y.textContent = RECIPE_TXT;
  run.textContent = `# QD_builder checked out at ${RB.qdb} (branch ${RB.branch})\\n` +
    `PYTHONPATH=QD_builder/src python -m builder.main QD_builder/${RB.cif} ${RECIPE_NAME} -o ${RECIPE_NAME.replace('.yaml', '.xyz')} -r ${yNum(Math.sqrt(Math.max(...pb.map(p => p.reduce((s, v) => s + v * v, 0)))) + 6)}`;
  note.textContent = `Unit state: the builder takes the Pb set as given (passivation.closed_octahedra.b_sites), puts six Br on every Pb and Cs to neutrality. The facet entry is a placeholder the recipe format needs.`;
}
""")
a = "  run.textContent = `# QD_builder checked out at ${RB.qdb} (branch feat/abx3-pb-corner-rule)\\n` +\n    `PYTHONPATH=QD_builder/src python -m builder.main QD_builder/${RB.cif} ${RECIPE_NAME} -o ${RECIPE_NAME.replace('.yaml', '.xyz')} --positive-q-mode ${RB.mode}`;"
assert s.count(a) == 1; s = s.replace(a, "  run.textContent = `# QD_builder checked out at ${RB.qdb} (branch ${RB.branch})\\n` +\n    `PYTHONPATH=QD_builder/src python -m builder.main QD_builder/${RB.cif} ${RECIPE_NAME} -o ${RECIPE_NAME.replace('.yaml', '.xyz')}`;")
a = "  RECIPE_TXT = `# Cs${d.cs} Pb${d.pb} Br${d.br}` + (d.cl ? ` + ${d.cl} added halide (written as Cl)` : '') + `  (${d.n} atoms, key ${d.key})\\n# QD_builder ${RB.qdb}, positive-q-mode ${RB.mode}\\n` + yaml(r) + '\\n';"
assert s.count(a) == 1; s = s.replace(a, "  RECIPE_TXT = `# Cs${d.cs} Pb${d.pb} Br${d.br}  (${d.n} atoms, key ${d.key})\\n# QD_builder ${RB.qdb}, closed octahedra\\n` + yaml(r) + '\\n';")
a = "  note.textContent = `Centre ${cen}; facet distances in Å from the centre (a family placed far out carves nothing).` +\n    (ncut > 1 ? ` ${ncut - 1} other cut${ncut > 2 ? 's give' : ' gives'} the same dot.` : '');"
assert s.count(a) == 1; s = s.replace(a, "  note.textContent = `Centre ${cen}; facet distances in Å from the centre (lattice level + 0.3 Å). The builder gives exactly the enumerated Pb set, the corner rule included.`;")
# chains: labels and notes
a = "    return `<div class=\"chain\"><div class=\"clab\">to ${ch.label} · layer on {${f}}, ${NPL[f]} planes, ${chain.length} states${STEPS[q][4] === false ? ' · not a direct link (a route through another dot joins the same dots)' : ''}</div>"
assert s.count(a) == 1; s = s.replace(a, "    return `<div class=\"chain\"><div class=\"clab\">to ${ch.label} · ${STEPS[q][5]} units, ${chain.length} states in between</div>")
a = "  document.getElementById('chainNote').textContent = qs.length ? 'Each row is one layer step. Click a state to see it; the start and end of a row are the dot and its child.'"
assert s.count(a) == 1; s = s.replace(a, "  document.getElementById('chainNote').textContent = qs.length ? 'Each row is one link. Click a state to see it; +k is the k-th unit added. The start and end of a row are the dot and its child.'")
a = "  show(t.key, t.formula, `layer on ${x[1]} of ${NPL[f]} {${f}} planes, between ${DOTS[p].label} and ${DOTS[c].label}. ${t.n.toLocaleString('en')} atoms; ${cnText(t.cn)}${t.cl ? `; ${t.cl} added Br` : ''}. Map: ${MAPC[t.ms][1]}.`);\n  recipeState(t);"
assert s.count(a) == 1; s = s.replace(a, "  show(t.key, t.formula, `${x[1]} of ${STEPS[q][5]} units added, between ${DOTS[p].label} and ${DOTS[c].label}. ${t.n.toLocaleString('en')} atoms; ${cnText(t.cn)}. Map: ${MAPC[t.ms][1]}.`).then(() => recipeState(t));")
a = "    showTip(ev, `<b class=\"mono\">${typeof x[0] === 'number' && x[0] >= 0 ? STATES[x[0]].formula : DOTS[-x[0] - 1].label}</b><br>layer on ${x[1]} of ${NPL[st[2]]} {${st[2]}} planes`); return; }"
assert s.count(a) == 1; s = s.replace(a, "    showTip(ev, `<b class=\"mono\">${typeof x[0] === 'number' && x[0] >= 0 ? STATES[x[0]].formula : DOTS[-x[0] - 1].label}</b><br>${x[1]} of ${st[5]} units added`); return; }")
s = s.replace("new layer highlighted (", "added octahedra highlighted (")
assert s.count("added octahedra highlighted") == 2
a = "  else { const r = REMOVED[i]; SSEL = null; show(r.key, r.formula, `dropped out of the map: ${r.kind === 'dot' ? 'Wulff dot' : 'step state'} of the old map, built by the old builder (QD_builder 3cee96a); ${r.n.toLocaleString('en')} atoms${r.cl ? `, ${r.cl} added Br` : ''}. Its relaxed structure is on the relaxed-map page.`); recipeNone('Built by the old builder; the new builder no longer gives this structure.'); }"
assert s.count(a) == 1; s = s.replace(a, "  else { const r = REMOVED[i]; SSEL = null; show(r.key, r.formula, `old map dot that drops out: not closed (a Pb with fewer than six Br, or a PbBr₂ outer layer); ${r.n.toLocaleString('en')} atoms${r.cl ? `, ${r.cl} added Br` : ''}. Relaxed geometry available.`); recipeNone('Built by the old builder (charge balance by termination); the closed map does not use it.'); }")
open(p, "w").write(s); print("patched")
