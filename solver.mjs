// Multi-view two-phase search for rubiks-cube-solver-01, built on the coordinate, move and pruning
// tables of the kit's two-phase tables module (twophase.mjs; Kociemba's algorithm as cubejs 1.3.2
// implements it, MIT, see NOTICE). What is different from the house baseline's driver:
//   * the cube is searched from six views: three whole-cube rotations (which move the two-phase
//     subgroup's U-D axis onto each of the cube's three axes) times the inverse cube, because a
//     two-phase decomposition that is long in one view is often short in another;
//   * phase 2 is probed per phase-1 leaf with its own node cap, so one hard leaf cannot eat the
//     view's whole budget, and the search keeps improving on the incumbent instead of stopping at
//     the first solution;
//   * every budget is a node count, never the clock, so two runs on the same set agree byte for byte.
import { Cube, FACES } from './cube.mjs';
import { initTables, X } from './twophase.mjs';
const { COORD, T, NEXT1, NEXT2, IN_MOVES2, PARITY_MOVE, dist1, dist2 } = X;

// ---- whole-cube rotations: facelet geometry, conjugation by perm + centre rename -------------
function faceletGeom() {
  const out = [];
  const put = (face, posFn, nrm) => { for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) out[9 * face + 3 * r + c] = { p: posFn(r, c), n: nrm }; };
  put(0, (r, c) => [c - 1, 1, r - 1], [0, 1, 0]);     // U: row 1 is the back row
  put(1, (r, c) => [1, 1 - r, 1 - c], [1, 0, 0]);     // R: column 1 is the front side
  put(2, (r, c) => [c - 1, 1 - r, 1], [0, 0, 1]);     // F
  put(3, (r, c) => [c - 1, -1, 1 - r], [0, -1, 0]);   // D: row 1 is the front row
  put(4, (r, c) => [-1, 1 - r, c - 1], [-1, 0, 0]);   // L: column 3 is the front side
  put(5, (r, c) => [1 - c, 1 - r, -1], [0, 0, -1]);   // B: column 1 is the +x side
  return out;
}
const GEOM = faceletGeom();
const IDX = new Map();
GEOM.forEach((g, i) => IDX.set(g.p.join(',') + '|' + g.n.join(','), i));
const ROTS = [(v) => v, ([x, y, z]) => [-y, x, z], ([x, y, z]) => [x, -z, y]];
function rotationPerm(A) {
  const perm = new Int16Array(54);
  GEOM.forEach((g, i) => { perm[IDX.get(A(g.p).join(',') + '|' + A(g.n).join(','))] = i; });
  return perm;
}
function faceMapFor(A) {
  const normals = [[0, 1, 0], [1, 0, 0], [0, 0, 1], [0, -1, 0], [-1, 0, 0], [0, 0, -1]];
  return normals.map((n) => {
    let m = n; for (let k = 0; k < 3; k++) m = A(m); // A^-1 is A applied three times
    return normals.findIndex((q) => q[0] === m[0] && q[1] === m[1] && q[2] === m[2]);
  });
}
export const VIEWS = ROTS.map((A) => ({ perm: rotationPerm(A), faceMap: faceMapFor(A) }));

export function rotateCube(cube, perm) {
  const s = cube.toFacelets();
  const out = new Array(54);
  for (let i = 0; i < 54; i++) out[i] = s[perm[i]];
  const rename = {};
  for (let f = 0; f < 6; f++) rename[out[9 * f + 4]] = FACES[f];
  for (let i = 0; i < 54; i++) out[i] = rename[out[i]];
  return Cube.fromFacelets(out.join(''));
}
export function inverseCube(c) {
  const inv = new Cube();
  for (let i = 0; i < 8; i++) { inv.cp[c.cp[i]] = i; inv.co[c.cp[i]] = (3 - c.co[i]) % 3; }
  for (let i = 0; i < 12; i++) { inv.ep[c.ep[i]] = i; inv.eo[c.ep[i]] = c.eo[i]; }
  return inv;
}
const INV_P = [2, 1, 0];
export const invertMoves = (ms) => ms.slice().reverse().map((m) => ((m / 3) | 0) * 3 + INV_P[m % 3]);
export const remapMoves = (ms, faceMap) => ms.map((m) => faceMap[(m / 3) | 0] * 3 + (m % 3));

// ---- one view's search -----------------------------------------------------------------------
// Enumerates phase 1 by iterative deepening (depth at most 11); each leaf that can still beat the
// incumbent gets a phase-2 probe with its own node cap. Returns {moves, nodes} in the view's frame.
export function searchView(cube, { budget = 4_000_000, probeCap = 200_000, bestLenIn = 99 } = {}) {
  initTables();
  const flip0 = COORD.flip.get(cube), twist0 = COORD.twist.get(cube);
  const frtobr0 = COORD.FRtoBR.get(cube), slice0 = (frtobr0 / 24) | 0;
  const urftodlf0 = COORD.URFtoDLF.get(cube), urtoul0 = COORD.URtoUL.get(cube), ubtodf0 = COORD.UBtoDF.get(cube);
  const parity0 = X.cornerParity(cube);
  const path = new Int8Array(64);
  let best = null, bestLen = bestLenIn, spent = 0, stopAll = false;

  function phase2(depth, togo, urtodf, urftodlf, frtobr, parity, last, cap) {
    if (++spent > cap) return false;
    if (togo === 0) return dist2(urtodf, urftodlf, frtobr, parity) === 0;
    if (dist2(urtodf, urftodlf, frtobr, parity) > togo) return false;
    const next = NEXT2[last];
    for (let k = 0; k < next.length; k++) {
      const m = next[k];
      path[depth] = m;
      if (phase2(depth + 1, togo - 1, T.URtoDF[urtodf * 18 + m], T.URFtoDLF[urftodlf * 18 + m], T.FRtoBR[frtobr * 18 + m], PARITY_MOVE[parity][m], (m / 3) | 0, cap)) return true;
      if (spent > cap) return false;
    }
    return false;
  }
  function startPhase2(d1) {
    let urftodlf = urftodlf0, frtobr = frtobr0, parity = parity0, urtoul = urtoul0, ubtodf = ubtodf0;
    for (let i = 0; i < d1; i++) {
      const m = path[i];
      urftodlf = T.URFtoDLF[urftodlf * 18 + m];
      frtobr = T.FRtoBR[frtobr * 18 + m];
      parity = PARITY_MOVE[parity][m];
      urtoul = T.URtoUL[urtoul * 18 + m];
      ubtodf = T.UBtoDF[ubtodf * 18 + m];
    }
    const urtodf = T.merge[urtoul * 336 + ubtodf];
    const d2min = dist2(urtodf, urftodlf, frtobr, parity);
    if (d1 + d2min >= bestLen) return;
    const last = d1 === 0 ? 6 : (path[d1 - 1] / 3) | 0;
    const cap = Math.min(spent + probeCap, budget);
    for (let d2 = d2min; d1 + d2 < bestLen; d2++) {
      if (phase2(d1, d2, urtodf, urftodlf, frtobr, parity, last, cap)) {
        best = Array.from(path.subarray(0, d1 + d2));
        bestLen = d1 + d2;
        return;
      }
      if (spent >= budget) { stopAll = true; return; }
      if (spent >= cap) return;
    }
  }
  function phase1(depth, togo, flip, twist, slice, last) {
    if (++spent >= budget) { stopAll = true; return; }
    if (togo === 0) {
      if (dist1(flip, twist, slice) === 0 && (depth === 0 || !IN_MOVES2[path[depth - 1]])) startPhase2(depth);
      return;
    }
    if (dist1(flip, twist, slice) > togo) return;
    const next = NEXT1[last];
    for (let k = 0; k < next.length; k++) {
      const m = next[k];
      path[depth] = m;
      phase1(depth + 1, togo - 1, T.flip[flip * 18 + m], T.twist[twist * 18 + m], (T.FRtoBR[slice * 24 * 18 + m] / 24) | 0, (m / 3) | 0);
      if (stopAll) return;
    }
  }
  const lb = dist1(flip0, twist0, slice0);
  for (let d1 = lb; d1 <= 11 && d1 < bestLen && !stopAll; d1++) phase1(0, d1, flip0, twist0, slice0, 6);
  return { moves: best, nodes: spent };
}
