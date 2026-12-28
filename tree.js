'use strict';
// How much samples of the same gene differ, and the tree that follows from it. No screen, no network.
globalThis.Tree = (() => {
  const SHARED = 100; // fewer shared bases say too little

  const sure = (x) => x === 'A' || x === 'C' || x === 'G' || x === 'T';
  const codes = (seq) => Uint8Array.from(seq, (x) => 'ACGT'.indexOf(x) + 1); // 0 for an uncertain base

  /** Two sequences next to each other, gaps at the ends for free. Gives the pairs of places, without the gaps. */
  function align(a, b) {
    const w = b.length + 1, back = new Uint8Array((a.length + 1) * w), x = codes(a), y = codes(b), OPEN = 5, LONGER = 1;
    let prev = new Int32Array(w), row = new Int32Array(w), best = -Infinity, bi = 0, bj = 0;
    const up = new Int32Array(w).fill(-1e6); // best score that ends in a gap in b, per column
    for (let i = 1; i <= a.length; i++) {
      const p = x[i - 1];
      let left = -1e6; // the same for a gap in a
      row[0] = 0;
      for (let j = 1; j < w; j++) {
        const q = y[j - 1], d = prev[j - 1] + (p === 0 || q === 0 ? 0 : p === q ? 1 : -1);
        const newUp = prev[j] - OPEN > up[j] - LONGER, newLeft = row[j - 1] - OPEN > left - LONGER;
        const u = up[j] = newUp ? prev[j] - OPEN : up[j] - LONGER;
        const l = left = newLeft ? row[j - 1] - OPEN : left - LONGER;
        const s = d >= u && d >= l ? d : u >= l ? u : l;
        row[j] = s;
        back[i * w + j] = (s === d ? 1 : s === u ? 2 : 3) | (newUp ? 4 : 0) | (newLeft ? 8 : 0);
        if ((i === a.length || j === b.length) && s > best) { best = s; bi = i; bj = j; }
      }
      [prev, row] = [row, prev];
    }
    const pairs = [];
    let gap = 0; // 2 or 3 while walking back through a gap
    while (bi && bj) {
      const m = back[bi * w + bj], step = gap || (m & 3);
      if (step === 1) pairs.push([--bi, --bj]);
      else if (step === 2) { gap = m & 4 ? 0 : 2; bi--; } else { gap = m & 8 ? 0 : 3; bj--; }
    }
    return pairs.reverse();
  }

  /** Share of different bases in the part that both have; N and other letters for an uncertain base do not count. null when they share too little.
      start: place of the first base in the reference gene. With it an alignment is only needed when a base near an end is missing or extra. */
  function difference(a, b) {
    const count = (pairs) => { const wrong = []; for (const [i, j] of pairs) if (sure(a.seq[i]) && sure(b.seq[j])) wrong.push(a.seq[i] === b.seq[j] ? 0 : 1); return wrong; };
    const share = (wrong) => wrong.reduce((x, y) => x + y, 0) / wrong.length;
    const crowd = (wrong, row, most) => { // are there more than `most` differences in a row of bases?
      let n = 0;
      return wrong.some((x, i) => (n += x - (wrong[i - row] || 0)) > most);
    };
    let wrong = null;
    if (a.start != null && b.start != null) {
      const from = Math.max(a.start, b.start), to = Math.min(a.start + a.seq.length, b.start + b.seq.length);
      wrong = count(Array.from({ length: Math.max(0, to - from) }, (_, p) => [from + p - a.start, from + p - b.start]));
      if (share(wrong) < 0.1 ? crowd(wrong, 10, 2) : crowd(wrong, 30, 15)) wrong = null; // the bases do not belong together everywhere
    }
    wrong ??= count(align(a.seq, b.seq));
    return wrong.length >= SHARED ? share(wrong) : null;
  }

  /** Leaves out samples until every pair has a number: [the ones that stay, the ones that are left out]. */
  function complete(d) {
    const stay = d.map((_, i) => i), out = [];
    for (;;) {
      const gaps = stay.map((i) => stay.filter((j) => i !== j && d[i][j] === null).length), most = Math.max(...gaps);
      if (!(most > 0)) return [stay, out];
      out.push(...stay.splice(gaps.lastIndexOf(most), 1));
    }
  }

  /** Neighbour joining (Saitou & Nei 1987). Gives the branches of a tree without a root: [[node, node, length]]; samples are 0 to n-1. */
  function join(matrix) {
    const d = matrix.map((r) => [...r]), edges = [], n = d.length;
    let live = d.map((_, i) => i);
    const branch = (a, b, length) => edges.push([a, b, Math.max(0, length)]); // rounding can make a branch slightly negative
    while (live.length > 3) {
      const sum = {}, m = live.length;
      for (const i of live) sum[i] = live.reduce((s, j) => s + d[i][j], 0);
      let low = Infinity, a, b;
      for (let x = 0; x < m; x++) for (let y = x + 1; y < m; y++) {
        const i = live[x], j = live[y], q = (m - 2) * d[i][j] - sum[i] - sum[j];
        if (q < low - 1e-12) { low = q; a = i; b = j; }
      }
      const node = d.length, toA = d[a][b] / 2 + (sum[a] - sum[b]) / (2 * (m - 2));
      // A negative length goes to the other branch, so that the two together stay the same.
      const la = Math.min(d[a][b], Math.max(0, toA));
      branch(node, a, la);
      branch(node, b, d[a][b] - la);
      live = live.filter((i) => i !== a && i !== b);
      d.push([]);
      for (const k of live) d[node][k] = d[k][node] = (d[a][k] + d[b][k] - d[a][b]) / 2;
      d[node][node] = 0;
      live.push(node);
    }
    if (live.length === 3) {
      const [a, b, c] = live, node = Math.max(n, d.length);
      branch(node, a, (d[a][b] + d[a][c] - d[b][c]) / 2);
      branch(node, b, (d[a][b] + d[b][c] - d[a][c]) / 2);
      branch(node, c, (d[a][c] + d[b][c] - d[a][b]) / 2);
    } else if (live.length === 2) branch(live[0], live[1], d[live[0]][live[1]]);
    return edges;
  }

  /** Puts the root halfway the longest path. Gives {length, kids} or {length, leaf}; smallest groups first. */
  function root(edges, n) {
    const next = new Map(), link = (a, b, l) => next.set(a, [...(next.get(a) || []), [b, l]]);
    for (const [a, b, l] of edges) { link(a, b, l); link(b, a, l); }
    const far = (from) => { // the sample that is furthest away, with the path to it
      let best = { at: -1 };
      const walk = (node, up, at, path) => {
        if (node < n && node !== from && at > best.at) best = { at, path: [...path, [node, at]] };
        for (const [k, l] of next.get(node)) if (k !== up) walk(k, node, at + l, [...path, [node, at]]);
      };
      walk(from, null, 0, []);
      return best;
    };
    const one = far(0).path.at(-1)[0], { at, path } = far(one), half = at / 2;
    const k = Math.max(1, path.findIndex(([, x]) => x >= half)), [a, da] = path[k - 1], [b, db] = path[k];
    const grow = (node, up, length) => {
      if (node < n) return { length, leaf: node, size: 1 };
      const kids = next.get(node).filter(([x]) => x !== up).map(([x, l]) => grow(x, node, l)).sort((x, y) => x.size - y.size);
      return { length, kids, size: kids.reduce((s, x) => s + x.size, 0) };
    };
    const kids = [grow(a, b, half - da), grow(b, a, db - half)].sort((x, y) => x.size - y.size);
    return { length: 0, kids, size: n };
  }

  const build = (matrix) => root(join(matrix), matrix.length);
  /** The tree as text for MEGA, FigTree or iTOL. */
  function newick(tree, names) {
    const safe = (s) => s.replace(/[\s()[\]{}:;,'"]+/g, '_');
    const write = (x) => (x.kids ? `(${x.kids.map(write).join(',')})` : safe(names[x.leaf])) + (x === tree ? '' : ':' + x.length.toFixed(6));
    return write(tree) + ';\n';
  }

  return { SHARED, align, difference, complete, join, build, newick };
})();
