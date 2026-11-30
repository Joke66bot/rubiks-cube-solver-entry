// Rubik's Cube solver for rubiks-cube-solver-01: Kociemba's two-phase algorithm (tables in
// twophase.mjs, derived from cubejs 1.3.2, MIT, see NOTICE) driven harder than the house baseline:
// the baseline takes its first solution of at most 22 moves from one view of the cube; this entry
// seeds with that same first solution, then searches six views of the cube (three axis rotations x
// the inverse cube, solver.mjs) with per-leaf phase-2 probe caps, keeping the shortest verified
// solution. All budgets are node counts, never the clock, so the run is deterministic: two
// executions on the same set write byte-identical answers.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import { initTables, solve } from './twophase.mjs';
import { VIEWS, rotateCube, inverseCube, invertMoves, remapMoves, searchView } from './solver.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';
const VIEW_BUDGET = 4_000_000;   // search nodes per view
const CUBE_BUDGET = 36_000_000;  // search nodes per cube across all views (bounds the whole set)
const PROBE_CAP = 200_000;       // search nodes per phase-2 probe

initTables();
for (const id of readdirSync(I).sort()) {
  const cube = Cube.fromFacelets(readFileSync(join(I, id, 'cube.txt'), 'utf8').trim());
  if (cube === null) throw new Error(`${id}/cube.txt names no cube`);
  const seed = solve(cube, { maxLength: 22, first: true });
  let best = seed.moves ?? [];
  let spent = seed.nodes;
  for (const view of VIEWS) {
    for (const inv of [false, true]) {
      if (best.length <= 15 || spent >= CUBE_BUDGET) break;
      let vc = rotateCube(cube, view.perm);
      if (vc === null) continue;
      if (inv) vc = inverseCube(vc);
      const r = searchView(vc, { budget: Math.min(VIEW_BUDGET, CUBE_BUDGET - spent), probeCap: PROBE_CAP, bestLenIn: best.length });
      spent += r.nodes;
      if (r.moves) {
        let ms = r.moves;
        if (inv) ms = invertMoves(ms);
        ms = remapMoves(ms, view.faceMap);
        if (ms.length < best.length && cube.clone().apply(ms).isSolved()) best = ms;
      }
    }
    if (best.length <= 15 || spent >= CUBE_BUDGET) break;
  }
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), best.map(moveName).join(' ') + '\n');
}
