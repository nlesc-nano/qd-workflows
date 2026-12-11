# Closed-octahedra CsPbBr3 map, stage A (2026-12-10)

Rule (Ivan, 2026-12-10): each Pb keeps all six Br, and Cs is set by neutrality. Plan page: section 6a.

## Pipeline
The scripts read `fw.json`, `net_A.json` and `net_600.json` uncompressed, so gunzip them first.

1. `frameworks.py` writes `fw.json`.
   - Wulff cuts of the Pb sublattice, for both centres.
   - Each Pb must share at least 3 corners, applied iteratively.
   - Result: 185 frameworks up to 2,000 Pb. The single root is Cs4PbBr6.
2. `lineage.py` writes `lin.json`.
   - Parent → child when a translate of the parent is contained in the child; transitive reduction.
   - Result: 470 links.
3. `paths.py CAP` writes `net_CAP.json`.
   - Each step adds one closed unit: one Pb with its octahedron, and Cs to neutrality.
   - Order (Kossel): most shared corners first, then the site nearest the last one added.
   - A state is keyed by its Pb set up to Oh and translation.
   - `net_A.json` is `net_200.json`: 2,111 states and 2,324 unit steps.
   - `net_600.json` covers stage B: 14,058 states, not built.
4. `build_closed.py` writes `build_rows_A.jsonl` and `xyz_A.tgz`.
   - Builder: QD_builder 37e89b7 (`feat/abx3-closed-octahedra`), `passivation.closed_octahedra: {b_sites: [...]}`.
   - All 2,111 states built, every one with the expected composition.
   - Every Pb has six Br.
   - Every state has a different structure key (`scan_pvk.structure_key`).
5. `assemble.py` writes `closed_map_A.json`.
   - Contents: states (key, composition, framework flag, old relaxation reused by exact key), unit steps, framework links.
   - 18 states are already relaxed (map dots), so 2,093 remain to relax (2.3e6 atoms; the largest state has 1,987 atoms).
6. `match.py`: matches old relaxed states to network states by Pb set alone (older check).

## Not done
- Relaxations: waiting for Ivan's go.
- Branches at the island nucleation site: waiting for the island-start test (`scratchpad p10f`, Snellius job 30494402).

## Family-tree page (2026-12-10)
- Artifact "CsPbBr3 closed-octahedra map": https://claude.ai/artifact/KMujpbQmakJcer7FtaN3KL
- Local copy: `page/index.html`. The relaxed-geometry chunks s00–s10 come from `p2b/page_v3/data`.
- `page/build_fw.py` builds all 185 frameworks from plain Wulff recipes (facet distances + 0.3 Å, centre, `closed_octahedra: true`) and writes `fw_build_rows.jsonl` and `xyz_frameworks.tgz`. Each build gives exactly the enumerated Pb set.
- `page/build_page_closed.py` turns `page/template_closed.html` (template_v3 adapted with `patch_tpl.py`, then edited by hand) into the page. It runs in the scratch folder layout: fw.json, lin.json, net_A.json, buildA/, fwbuild/, match.json.
- Page contents:
  - dots: all 185 frameworks;
  - edges: the 470 links;
  - unit states: 2,083 for stage A (the other 28 of the 2,111 are framework dots);
  - the 390 open old map dots that drop out, in the review list;
  - vertical axis: shape, the share of outer Pb on {111} minus the share on {110}.
- The recipe shown for a unit state was rebuilt with the builder CLI and gives the same structure key.
