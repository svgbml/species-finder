/* Sanger re-basecalling from the processed traces in an .ab1 file. No dependencies, no network.
   Loaded as a classic script so index.html also works when opened from disk (file://).

   Method: a curvature filter keeps narrow peaks and suppresses broad dye blobs, dynamic programming
   picks the best chain of evenly spaced peaks, and unreliable ends are trimmed.
   Quality values are estimates, not calibrated Phred scores. */
globalThis.Sanger = (() => {
  'use strict';
  const COMMENT = 'Basecalls redone outside KB by Sanger Rebasecaller. QV is an estimate, not Phred.';
  const MIXED = 0.4; // second peak this large, relative to the first, counts as mixed; clean reads have noise up to about 0.35
  const STALE = new Set(['P1AM', 'P1RL', 'P1WD', 'P2AM', 'P2BA', 'P2RL']); // per-peak tables of the old calls
  const latin1 = (u8) => Array.from(u8, (c) => String.fromCharCode(c)).join('');
  const ascii = (s) => Uint8Array.from(s, (c) => c.charCodeAt(0));
  // The code is what the interface translates; the message is for developers.
  const fail = (code, message) => Object.assign(new Error(message), { code });

  // ---------- ABIF file format (big-endian, 28-byte directory entries) ----------

  function readAbif(u8) {
    if (u8.length < 128 || latin1(u8.subarray(0, 4)) !== 'ABIF') throw fail('notabif', 'not an ABIF (.ab1) file');
    const dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);
    const count = dv.getInt32(18), dir = dv.getInt32(26);
    if (count < 0 || dir < 0 || dir + 28 * count > u8.length) throw fail('truncated', 'file is truncated');
    const tags = new Map();
    for (let i = 0; i < count; i++) {
      const at = dir + 28 * i, size = dv.getInt32(at + 16), where = size <= 4 ? at + 20 : dv.getInt32(at + 20);
      if (size < 0 || where < 0 || where + size > u8.length) throw fail('truncated', 'file is truncated');
      const name = latin1(u8.subarray(at, at + 4)), num = dv.getInt32(at + 4);
      tags.set(name + num, { name, num, type: dv.getInt16(at + 8), esize: dv.getInt16(at + 10),
        n: dv.getInt32(at + 12), data: u8.subarray(where, where + size) });
    }
    return tags;
  }

  function writeAbif(u8, tags) {
    const list = [...tags.values()].sort((a, b) => (a.name < b.name ? -1 : a.name > b.name ? 1 : a.num - b.num));
    const body = list.reduce((s, t) => s + (t.data.length > 4 ? t.data.length : 0), 128);
    const out = new Uint8Array(body + 28 * list.length), dv = new DataView(out.buffer);
    out.set(u8.subarray(0, 128));
    let end = 128;
    list.forEach((t, i) => {
      const at = body + 28 * i;
      out.set(ascii(t.name), at);
      dv.setInt32(at + 4, t.num); dv.setInt16(at + 8, t.type); dv.setInt16(at + 10, t.esize);
      dv.setInt32(at + 12, t.n); dv.setInt32(at + 16, t.data.length);
      if (t.data.length <= 4) out.set(t.data, at + 20);
      else { dv.setInt32(at + 20, end); out.set(t.data, end); end += t.data.length; }
    });
    dv.setInt32(18, list.length); dv.setInt32(22, 28 * list.length); dv.setInt32(26, body);
    return out;
  }

  const int16s = (data) => {
    const dv = new DataView(data.buffer, data.byteOffset, data.byteLength);
    return Array.from({ length: data.length >> 1 }, (_, i) => dv.getInt16(2 * i));
  };

  // ---------- signal helpers ----------

  const clamp = (x, lo, hi) => Math.min(hi, Math.max(lo, x));
  const mirror = (i, n) => { while (i < 0 || i >= n) i = i < 0 ? -1 - i : 2 * n - 1 - i; return i; };
  const roundEven = (x) => { const r = Math.round(x); return Math.abs(x % 1) === 0.5 && r % 2 ? r - 1 : r; };
  function median(a) {
    const s = Float64Array.from(a).sort(), m = s.length >> 1;
    return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
  }

  function gauss(x, sigma, order = 0, edge = mirror) {
    const r = Math.floor(4 * sigma + 0.5), n = x.length, out = new Float64Array(n);
    let k = Array.from({ length: 2 * r + 1 }, (_, i) => Math.exp(-0.5 * ((i - r) / sigma) ** 2));
    const sum = k.reduce((a, b) => a + b);
    k = k.map((v, i) => (v / sum) * (order === 2 ? (i - r) ** 2 / sigma ** 4 - 1 / sigma ** 2 : 1));
    for (let i = 0; i < n; i++) {
      let s = 0;
      for (let j = -r; j <= r; j++) s += k[j + r] * x[i + j >= 0 && i + j < n ? i + j : edge(i + j, n)];
      out[i] = s;
    }
    return out;
  }
  const nearest = (i, n) => clamp(i, 0, n - 1);

  /** Value of the given rank in a sliding window, kept sorted while it moves. */
  function rankFilter(x, size, rank, edge) {
    const n = x.length, h = size >> 1, at = (i) => x[i >= 0 && i < n ? i : edge(i, n)];
    const win = Float64Array.from({ length: size }, (_, i) => at(i - h)).sort(), out = new Float64Array(n);
    const find = (v) => { let lo = 0, hi = size; while (lo < hi) { const m = (lo + hi) >> 1; if (win[m] < v) lo = m + 1; else hi = m; } return lo; };
    for (let i = 0; i < n; i++) {
      out[i] = win[rank];
      const gone = find(at(i - h)), v = at(i + h + 1);
      win.copyWithin(gone, gone + 1);
      win[size - 1] = Infinity;
      const p = find(v);
      win.copyWithin(p + 1, p, size - 1);
      win[p] = v;
    }
    return out;
  }
  const medianFilter = (x, size) => rankFilter(x, size, size >> 1, nearest);

  // ---------- basecalling ----------

  /** Chain of peaks with the highest total score, given the expected spacing. */
  function bestChain(pos, node, spacing) {
    const n = pos.length, total = Float64Array.from(node), prev = new Int32Array(n).fill(-1);
    let lo = 0, end = 0;
    for (let j = 0; j < n; j++) {
      while (pos[j] - pos[lo] > 3.4 * spacing[j]) lo++;
      let best = -Infinity, from = -1;
      for (let i = lo; i < j; i++) {
        const gap = (pos[j] - pos[i]) / spacing[j];
        if (gap < 0.45) continue;
        const steps = Math.max(1, roundEven(gap));
        const score = total[i] - 3 * (gap - steps) ** 2 - 0.5 * (steps - 1);
        if (score > best) { best = score; from = i; }
      }
      if (best > 0) { total[j] += best; prev[j] = from; }
      if (total[j] > total[end]) end = j;
    }
    const chain = [];
    for (let j = end; j >= 0; j = prev[j]) chain.push(j);
    return chain.reverse();
  }

  /** Best-scoring stretch (Mott trimming, as in phred). */
  function trim(qual, limit = 0.05) {
    let best = 0, start = 0, run = 0, span = [0, 0];
    qual.forEach((q, i) => {
      run += limit - 10 ** (-q / 10);
      if (run <= 0) { run = 0; start = i + 1; } else if (run > best) { best = run; span = [start, i + 1]; }
    });
    return span;
  }

  /** traces: four arrays, order: the base of each. */
  function basecall(traces, order) {
    traces = traces.map((t) => Float64Array.from(t, (v) => Math.max(v, 0)));
    const smooth = traces.map((t) => gauss(t, 2.5));
    // Narrow peaks have strong curvature, dye blobs do not.
    const sharp = traces.map((t) => gauss(t, 2.5, 2).map((v) => Math.max(-v, 0)));
    const n = sharp[0].length;

    // Height relative to the typical nearby peak.
    const top = Float64Array.from({ length: n }, (_, i) => Math.max(sharp[0][i], sharp[1][i], sharp[2][i], sharp[3][i]));
    const size = 401, typical = rankFilter(top, size, Math.floor(size * 0.8), mirror);
    const floor = 0.05 * median(typical) + 1e-9, level = typical.map((v) => Math.max(v, floor));
    const peaks = [];
    for (let i = 1; i < n - 1; i++) {
      for (let c = 0; c < 4; c++) {
        const s = sharp[c], height = s[i] / level[i];
        if (!(s[i] > s[i - 1] && s[i] > s[i + 1] && height > 0.08)) continue;
        const near = sharp.map((x) => (x[i - 1] + x[i] + x[i + 1]) / 3);
        peaks.push({ pos: i, c, height, purity: near[c] / (near[0] + near[1] + near[2] + near[3] + 1e-9) });
      }
    }
    if (peaks.length < 20) throw fail('nopeaks', 'no usable peaks in the trace');

    const strong = peaks.filter((p) => p.height > 0.5 && p.purity > 0.7).map((p) => p.pos);
    const gaps = strong.slice(1).map((p, i) => p - strong[i]).filter((g) => g > 5 && g < 25);
    if (gaps.length < 20) throw fail('nopattern', 'no regular peak pattern in the trace');
    const pos = peaks.map((p) => p.pos);
    const node = peaks.map((p) => p.purity * Math.min(1, p.height / 0.4) - 0.25);
    let spacing = new Float64Array(pos.length).fill(median(gaps)), chain;
    for (let round = 0; round < 3; round++) { // peak spacing drifts along the run, so refine it
      chain = bestChain(pos, node, spacing);
      if (chain.length < 20) throw fail('nopattern', 'no regular peak pattern in the trace');
      const xs = chain.slice(1).map((j) => pos[j]);
      const d = gauss(medianFilter(xs.map((x, i) => x - pos[chain[i]]), 41), 10, 0, nearest);
      let k = 0;
      spacing = Float64Array.from(pos, (x) => {
        if (x <= xs[0]) return d[0];
        if (x >= xs[xs.length - 1]) return d[d.length - 1];
        while (xs[k + 1] <= x) k++;
        return d[k] + ((d[k + 1] - d[k]) * (x - xs[k])) / (xs[k + 1] - xs[k]);
      });
    }

    // Two signs of unreliable sequence: peaks wide relative to their spacing (about 0.27 when well
    // resolved; extra or missing bases appear above 0.4), and signal from other dyes under the peak.
    const called = chain.map((j) => peaks[j]);
    const width = medianFilter(called.map((p, a) => Math.sqrt(smooth[p.c][p.pos] / (sharp[p.c][p.pos] + 1e-9)) / spacing[chain[a]]), 15);
    const raw = called.map((p) => smooth[p.c][p.pos] / (smooth[0][p.pos] + smooth[1][p.pos] + smooth[2][p.pos] + smooth[3][p.pos] + 1e-9));
    const rawLocal = medianFilter(raw, 15);

    let bases = [], qual = [], where = [];
    called.forEach((p, a) => {
      let gap = 1;
      if (a) {
        const from = called[a - 1].pos;
        gap = (p.pos - from) / spacing[chain[a]];
        const missing = Math.max(1, roundEven(gap)) - 1;
        for (let m = 1; m <= missing; m++) {
          bases.push('N'); qual.push(2);
          where.push(Math.floor(from + ((p.pos - from) * m) / (missing + 1)));
        }
        gap /= missing + 1;
      }
      let q = ((45 * (p.purity - 0.3)) / 0.7) * Math.min(1, p.height / 0.3) - 40 * Math.max(0, Math.abs(gap - 1) - 0.2)
        - (120 * Math.max(0, width[a] - 0.35) + 40 * Math.max(0, 0.8 - rawLocal[a]));
      if (raw[a] < 0.5) q = Math.min(q, 15); // this base is not even the main signal here
      bases.push(order[p.c]); qual.push(clamp(roundEven(q), 3, 40)); where.push(p.pos);
    });
    // A good-looking peak in a bad neighbourhood is less certain.
    qual = qual.map((q, i) => {
      const w = qual.slice(Math.max(0, i - 3), i + 4);
      return Math.min(q, roundEven(w.reduce((s, v) => s + v, 0) / w.length + 8));
    });
    const [a, b] = trim(qual);
    if (b - a < 30) throw fail('short', 'no reliable stretch of at least 30 bases');
    const gap = median(spacing), kept = where.slice(a, b), seq = bases.slice(a, b).join('');
    const second = kept.map((p, i) => (seq[i] === 'N' ? null : secondPeak(sharp, traces, order, p, order.indexOf(seq[i]), Math.round(gap * 0.25))));
    // Two bases at one position are never a confident call, however clean the peaks look.
    return { seq, qual: qual.slice(a, b).map((q, i) => (second[i] ? Math.min(q, 15) : q)), pos: kept, spacing: gap, second, checked: Array(b - a).fill(false) };
  }

  /** The highest peak of another dye under a called peak, when it is large enough to matter. */
  function secondPeak(sharp, traces, order, p, c, reach) {
    let best = null;
    for (let d = 0; d < 4; d++) {
      if (d === c) continue;
      for (let x = Math.max(1, p - reach); x <= Math.min(sharp[d].length - 2, p + reach); x++) {
        const v = sharp[d][x], ratio = Math.min(v / (sharp[c][p] + 1e-9), traces[d][x] / (traces[c][p] + 1e-9)); // filtered and raw signal must agree
        if (v > sharp[d][x - 1] && v >= sharp[d][x + 1] && ratio >= MIXED && ratio > (best?.ratio || 0)) best = { base: order[d], ratio };
      }
    }
    return best;
  }

  // ---------- whole file ----------

  /** Bytes of an .ab1 file in; traces and the sequencer's own calls out. */
  function open(u8) {
    const tags = readAbif(u8);
    const need = ['DATA9', 'DATA10', 'DATA11', 'DATA12', 'FWO_1'].map((k) => tags.get(k));
    const order = need[4] ? latin1(need[4].data) : '';
    if (need.includes(undefined) || !/^(?=.*A)(?=.*C)(?=.*G)(?=.*T)[ACGT]{4}$/.test(order)) throw fail('notrace', 'no processed trace in the file');
    const traces = need.slice(0, 4).map((t) => int16s(t.data));
    if (new Set(traces.map((t) => t.length)).size > 1 || traces[0].length < 100) throw fail('notrace', 'no processed trace in the file');
    const either = (k) => (tags.get(k + 2) || tags.get(k + 1) || { data: new Uint8Array() }).data;
    const pos = int16s(either('PLOC')), seq = latin1(either('PBAS')).slice(0, pos.length).toUpperCase();
    const tube = tags.get('TUBE1'), well = tube ? latin1(tube.data.subarray(1)).trim() : '';
    return { u8, tags, order, traces, well, old: { seq, qual: [...either('PCON')].slice(0, seq.length), pos: pos.slice(0, seq.length) } };
  }

  /** The input file with the new calls in place of the old ones. */
  function save(file, call) {
    const tags = new Map([...file.tags].filter(([, t]) => !STALE.has(t.name)));
    const set = (name, num, type, esize, n, data) => tags.set(name + num, { name, num, type, esize, n, data });
    const n = call.seq.length, ploc = new Uint8Array(2 * n), spac = new Uint8Array(4);
    call.pos.forEach((p, i) => new DataView(ploc.buffer).setInt16(2 * i, p));
    new DataView(spac.buffer).setFloat32(0, call.spacing);
    for (const v of [1, 2]) {
      set('PBAS', v, 2, 1, n, ascii(call.seq));
      set('PCON', v, 2, 1, n, Uint8Array.from(call.qual));
      set('PLOC', v, 4, 2, n, ploc);
    }
    set('SPAC', 1, 7, 4, 1, spac);
    set('SPAC', 3, 7, 4, 1, spac);
    set('CMNT', 1, 18, 1, COMMENT.length + 1, Uint8Array.from([COMMENT.length, ...ascii(COMMENT)]));
    return writeAbif(file.u8, tags);
  }

  /** Uncertain until somebody has looked at it. */
  const unsure = (call, i) => call.qual[i] < 20 && !call.checked?.[i];
  /** Sequence with uncertain bases in lowercase. */
  const shown = (call) => [...call.seq].map((b, i) => (unsure(call, i) ? b.toLowerCase() : b)).join('');
  const wrap = (s) => s.replace(/.{60}(?=.)/g, '$&\n');
  const fasta = (name, call) => `>${name.trim().replace(/\s+/g, '_')} scans ${call.pos[0]}-${call.pos.at(-1)}; lowercase = uncertain\n${wrap(shown(call))}\n`;

  // ---------- comparisons ----------

  /** Old and new calls share the scan axis, so they are paired by position. */
  function compareOld(old, call) {
    const from = call.pos[0] - call.spacing / 2, to = call.pos.at(-1) + call.spacing / 2;
    const rows = [], used = new Set();
    let same = 0, k = 0;
    call.pos.forEach((p, i) => {
      while (k + 1 < old.pos.length && Math.abs(old.pos[k + 1] - p) <= Math.abs(old.pos[k] - p)) k++;
      const hit = old.pos.length && Math.abs(old.pos[k] - p) <= call.spacing / 2 && !used.has(k);
      if (hit) used.add(k);
      if (hit && old.seq[k] === call.seq[i]) same++;
      else rows.push({ pos: p, i, now: call.seq[i], nowQ: call.qual[i], was: hit ? old.seq[k] : '-', wasQ: hit ? old.qual[k] : null });
    });
    old.pos.forEach((p, j) => {
      if (p >= from && p <= to && !used.has(j)) rows.push({ pos: p, i: null, now: '-', nowQ: null, was: old.seq[j], wasQ: old.qual[j] });
    });
    return { same, rows: rows.sort((a, b) => a.pos - b.pos) };
  }

  const PAIR = { A: 'T', C: 'G', G: 'C', T: 'A', R: 'Y', Y: 'R', K: 'M', M: 'K', S: 'S', W: 'W', B: 'V', V: 'B', D: 'H', H: 'D' };
  const IUPAC = { A: 'A', C: 'C', G: 'G', T: 'T', R: 'AG', Y: 'CT', S: 'CG', W: 'AT', K: 'GT', M: 'AC', B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT' };
  const codeFor = (a, b) => Object.keys(IUPAC).find((k) => IUPAC[k] === [a, b].sort().join('')) || a;
  /** The call with mixed positions written as one letter for both bases, such as R for A and G. */
  const withCodes = (call) => ({ ...call, seq: [...call.seq].map((b, i) => (call.second[i] ? codeFor(b, call.second[i].base) : b)).join('') });
  const revcomp = (s) => [...s].reverse().map((b) => PAIR[b] || 'N').join('');

  /** Smith-Waterman; pairs hold indexes into a and b, or null at a gap. */
  function local(a, b) {
    const w = b.length + 1, back = new Uint8Array((a.length + 1) * w);
    let prev = new Int32Array(w), best = 0, bi = 0, bj = 0;
    for (let i = 1; i <= a.length; i++) {
      const row = new Int32Array(w);
      for (let j = 1; j < w; j++) {
        const d = prev[j - 1] + (a[i - 1] === b[j - 1] ? 1 : -2), u = prev[j] - 3, l = row[j - 1] - 3;
        const s = Math.max(0, d, u, l);
        row[j] = s;
        back[i * w + j] = s === 0 ? 0 : s === d ? 1 : s === u ? 2 : 3;
        if (s > best) { best = s; bi = i; bj = j; }
      }
      prev = row;
    }
    const pairs = [];
    while (back[bi * w + bj]) {
      const m = back[bi * w + bj];
      pairs.push([m === 3 ? null : --bi, m === 2 ? null : --bj]);
    }
    return { score: best, pairs: pairs.reverse() };
  }

  /** Overlap of two reads, trying both orientations of the second. null when they do not overlap. */
  function overlap(a, b) {
    const n = b.seq.length, flipped = revcomp(b.seq);
    const rc = local(a.seq, flipped), fw = local(a.seq, b.seq), reverse = rc.score >= fw.score;
    const hit = reverse ? rc : fw, seqB = reverse ? flipped : b.seq;
    if (hit.score < 30) return null; // unrelated reads of this length stay well below 30
    const rows = hit.pairs.map(([i, j]) => {
      const jb = j === null ? null : reverse ? n - 1 - j : j; // index in the read as it was sequenced
      return { i, j: jb, a: i === null ? '-' : a.seq[i], b: j === null ? '-' : seqB[j],
        qa: i === null ? null : a.qual[i], qb: jb === null ? null : b.qual[jb] };
    });
    return { reverse, rows, same: rows.filter((r) => r.a === r.b).length };
  }

  /** One sequence from two overlapping reads, in the direction of a. Where they disagree the better call wins. */
  function consensus(a, b, o) {
    const n = b.seq.length, turn = (j) => (o.reverse ? n - 1 - j : j), other = (c) => (o.reverse ? PAIR[c] || 'N' : c);
    const trust = (r, k) => (r.checked?.[k] ? 60 : r.qual[k]); // a base somebody checked beats an unchecked one
    const fromA = (i) => ({ b: a.seq[i], q: trust(a, i), i, j: null, conflict: false });
    const fromB = (x) => ({ b: other(b.seq[turn(x)]), q: trust(b, turn(x)), i: null, j: turn(x), conflict: false });
    const range = (from, to, f) => Array.from({ length: Math.max(0, to - from) }, (_, k) => f(from + k));
    const first = o.rows[0], last = o.rows.at(-1); // a local alignment starts and ends with a match
    const leadA = first.i, leadB = turn(first.j), tailA = a.seq.length - 1 - last.i, tailB = n - 1 - turn(last.j);
    const middle = o.rows.map((r, k) => {
      const q = (read, key) => { // a missing base is as certain as its least certain neighbour
        if (r[key] !== null) return trust(read, r[key]);
        let l = k, h = k;
        while (o.rows[l][key] === null) l--;
        while (o.rows[h][key] === null) h++;
        return Math.min(trust(read, o.rows[l][key]), trust(read, o.rows[h][key]));
      };
      const qa = q(a, 'i'), qb = q(b, 'j');
      const ma = r.i !== null && a.second[r.i] && codeFor(r.a, a.second[r.i].base), mb = r.j !== null && b.second[r.j] && codeFor(r.b, other(b.second[r.j].base));
      if (ma && ma === mb) return { b: ma, q: Math.max(qa, qb), i: r.i, j: r.j, conflict: false }; // both reads show the same two bases
      const same = r.a === r.b;
      const base = same || qa > qb ? r.a : qb > qa ? r.b : r.a === '-' ? r.b : r.b === '-' ? r.a : 'N';
      return { b: base, q: Math.max(qa, qb), i: r.i, j: r.j, conflict: !same };
    });
    const cols = [...(leadA >= leadB ? range(0, leadA, fromA) : range(0, leadB, fromB)), ...middle,
      ...(tailA >= tailB ? range(last.i + 1, a.seq.length, fromA) : range(turn(last.j) + 1, n, fromB))];
    const kept = cols.filter((c) => c.b !== '-');
    return { cols, middle, seq: kept.map((c) => (c.conflict || c.q < 20 ? c.b.toLowerCase() : c.b)).join(''), conflicts: cols.filter((c) => c.conflict).length };
  }

  // ---------- editing: every change gives a new call, so undo is keeping the old one ----------

  function edit(call, i, action, base) {
    const next = { ...call, qual: [...call.qual], pos: [...call.pos], second: [...call.second], checked: [...call.checked] }, seq = [...call.seq];
    const all = [seq, next.qual, next.pos, next.second, next.checked];
    if (action === 'check') next.checked[i] = !next.checked[i];
    else if (action === 'delete') all.forEach((x) => x.splice(i, 1));
    else if (action === 'insert') { // after i, halfway to the next base
      const at = Math.round((call.pos[i] + (call.pos[i + 1] ?? call.pos[i] + call.spacing)) / 2);
      [base, 3, at, null, base !== 'N'].forEach((v, k) => all[k].splice(i + 1, 0, v));
    } else { seq[i] = base; next.second[i] = null; next.checked[i] = true; }
    next.seq = seq.join('');
    return next;
  }

  // ---------- reference and search ----------

  /** First sequence in FASTA or plain text. */
  function readReference(text) {
    const lines = text.trim().split(/\r?\n/), name = lines[0]?.startsWith('>') ? lines.shift().slice(1).trim() : '';
    const stop = lines.findIndex((l) => l.startsWith('>'));
    const seq = (stop < 0 ? lines : lines.slice(0, stop)).join('').replace(/[\s\d]/g, '').toUpperCase().replace(/U/g, 'T');
    if (/[^ACGTRYSWKMBDHVN]/.test(seq)) throw fail('badref', 'the reference holds characters that are not bases');
    if (seq.length < 30) throw fail('shortref', 'the reference is shorter than 30 bases');
    if (seq.length > 50000) throw fail('longref', 'the reference is longer than 50000 bases');
    return { name, seq };
  }

  /** Differences from the reference, on the strand of the reference and counted from its first base. */
  function variants(ref, call) {
    const o = overlap({ seq: ref, qual: [] }, call);
    if (!o) return null;
    const list = [], { rows } = o, spot = (k) => { while (rows[k].j === null) k--; return rows[k].j; };
    for (let k = 0; k < rows.length; k++) {
      const r = rows[k], j = spot(k), add = (text) => list.push({ text, j, q: Math.min(...rows.slice(k0, k + 1).map((x) => x.qb ?? call.qual[j])) });
      const k0 = k, run = (key) => { while (rows[k + 1]?.[key] === '-') k++; return k - k0 + 1; };
      if (r.a === '-') { // written as far right as possible, as in HGVS
        const len = run('a');
        let t = rows.slice(k0, k + 1).map((x) => x.b).join(''), n = rows[k0 - 1].i + 1;
        while (t[0] === ref[n]) { t = t.slice(1) + t[0]; n++; }
        if (ref.slice(n - len, n) === t) add(len === 1 ? `${n}dup${t}` : `${n - len + 1}_${n}dup`);
        else add(`${n}_${n + 1}ins${t}`);
      } else if (r.b === '-') {
        const len = run('b');
        let s = r.i;
        while (s + len < ref.length && ref[s] === ref[s + len]) s++;
        add(len === 1 ? `${s + 1}del${ref[s]}` : `${s + 1}_${s + len}del`);
      } else {
        const second = call.second[r.j]?.base, two = second && (o.reverse ? PAIR[second] : second);
        if (two && (r.a === r.b || r.a === two)) add(`${r.i + 1}${r.a}=/${r.a === two ? r.b : two}`); // the reference base and another one
        else if (r.a !== r.b) add(`${r.i + 1}${r.a}>${r.b}`);
      }
    }
    return { list, reverse: o.reverse, same: o.same, length: rows.length, from: rows[0].i + 1, to: rows.at(-1).i + 1 };
  }

  /** Places of a motif or primer on both strands; IUPAC letters in the query match any of their bases. */
  function search(seq, query) {
    const q = query.toUpperCase().replace(/U/g, 'T').replace(/[^A-Z]/g, '');
    if (!q || [...q].some((c) => !IUPAC[c])) return [];
    const find = (p, reverse) => [...seq.matchAll(new RegExp(`(?=${[...p].map((c) => `[${IUPAC[c]}]`).join('')})`, 'g'))].map((m) => ({ start: m.index, length: p.length, reverse }));
    const back = [...q].reverse().map((c) => PAIR[c] || 'N').join('');
    return [...find(q, false), ...(back === q ? [] : find(back, true))].sort((a, b) => a.start - b.start);
  }

  // ---------- zip (stored, no compression) ----------

  function crc32(u8) {
    let c = ~0;
    for (const v of u8) { c ^= v; for (let k = 0; k < 8; k++) c = (c >>> 1) ^ (0xedb88320 & -(c & 1)); }
    return ~c >>> 0;
  }
  function zip(files) {
    const parts = [], dir = [];
    let at = 0, dirSize = 0;
    for (const { name, data } of files) {
      const nm = new TextEncoder().encode(name), local = new DataView(new ArrayBuffer(30)), central = new DataView(new ArrayBuffer(46));
      // version 2.0, UTF-8 names, stored, 1 January 1980
      const common = [[20, 2], [0x800, 2], [0, 2], [0, 2], [33, 2], [crc32(data), 4], [data.length, 4], [data.length, 4], [nm.length, 2]];
      const put = (dv, o) => common.forEach(([v, s]) => { s === 2 ? dv.setUint16(o, v, true) : dv.setUint32(o, v, true); o += s; });
      local.setUint32(0, 0x04034b50, true); put(local, 4);
      central.setUint32(0, 0x02014b50, true); central.setUint16(4, 20, true); put(central, 6); central.setUint32(42, at, true);
      parts.push(new Uint8Array(local.buffer), nm, data);
      dir.push(new Uint8Array(central.buffer), nm);
      at += 30 + nm.length + data.length; dirSize += 46 + nm.length;
    }
    const end = new DataView(new ArrayBuffer(22));
    end.setUint32(0, 0x06054b50, true); end.setUint16(8, files.length, true); end.setUint16(10, files.length, true);
    end.setUint32(12, dirSize, true); end.setUint32(16, at, true);
    return [...parts, ...dir, new Uint8Array(end.buffer)];
  }

  return { open, basecall, save, fasta, shown, unsure, wrap, withCodes, compareOld, overlap, local, consensus, edit, readReference, variants, search, revcomp, pair: PAIR, zip, writeAbif };
})();
