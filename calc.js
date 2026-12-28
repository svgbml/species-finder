'use strict';
// From sequencer reads to a sequence that is ready for a species search. No screen, no network.
// basecall.js (from Sanger Rebasecaller) supplies the .ab1 reader, the overlap and the consensus.
globalThis.Calc = (() => {
  const LIMITS = { usable: 100, advised: 180, full: 500, unsure: 20, unread: 10, mixed: 0.03, human: 0.97 };
  const fail = (code) => Object.assign(new Error(code), { code });
  const IUPAC = { A: 'A', C: 'C', G: 'G', T: 'T', R: 'AG', Y: 'CT', S: 'CG', W: 'AT', K: 'GT', M: 'AC', B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT' };
  const flip = Sanger.revcomp;

  // ---------- reading files ----------

  /** An .ab1 file. The sequencer's own bases are used; without them the trace is read again. */
  function readAb1(name, bytes) {
    const file = Sanger.open(bytes), text = (t) => String.fromCharCode(...t.data).toUpperCase();
    let call = null, again = null;
    for (const v of [1, 2]) { // 1 holds changes somebody made by hand, 2 the calls of the sequencer
      const bases = file.tags.get('PBAS' + v), quality = file.tags.get('PCON' + v), places = file.tags.get('PLOC' + v);
      if (call || !bases || !quality || !places) continue;
      const seq = text(bases).replace(/[^A-Z]/g, 'N'), qual = [...quality.data], dv = new DataView(places.data.buffer, places.data.byteOffset, places.data.byteLength);
      const pos = Array.from({ length: places.data.length >> 1 }, (_, i) => dv.getInt16(2 * i));
      if (seq.length >= 50 && seq.length === qual.length && seq.length === pos.length && qual.some((q) => q > 0 && q < 99)) call = { seq, qual, pos };
    }
    try { again = Sanger.basecall(file.traces, file.order); } catch (e) { if (!e.code) throw e; }
    if (!call && !again) throw fail('unreadable');
    const mixed = again ? again.pos.filter((_, i) => again.second[i]) : [];
    return { name, source: call ? 'machine' : 'trace', ...(call || { seq: again.seq, qual: again.qual, pos: again.pos }), mixed, clean: again ? [again.pos[0], again.pos.at(-1)] : null };
  }

  /** FASTA or plain bases; there is no quality in it, so only the N's at the ends can be trimmed. */
  function readText(name, text) {
    const parts = text.trim().startsWith('>') ? text.trim().split(/^>/m).slice(1).map((p) => { const [head, ...rest] = p.split(/\r?\n/); return [head.trim() || name, rest.join('')]; }) : [[name, text]];
    return parts.map(([title, body]) => {
      const seq = body.replace(/[\s\d*.-]/g, '').toUpperCase().replace(/U/g, 'T');
      if (!seq || /[^ACGTRYSWKMBDHVN]/.test(seq)) throw fail('nodna');
      return { name: title, source: 'text', seq, qual: null, pos: null, mixed: [], clean: null };
    });
  }

  // ---------- trimming ----------

  /** The stretch with the best quality (Mott trimming, as in phred, with an error chance of 2%). */
  function trim({ seq, qual }) {
    if (!qual) { const a = seq.search(/[^N]/); return a < 0 ? [0, 0] : [a, seq.replace(/N+$/, '').length]; }
    let best = 0, start = 0, run = 0, span = [0, 0];
    qual.forEach((q, i) => {
      run += 0.02 - 10 ** (-(seq[i] === 'N' ? 0 : q) / 10);
      if (run <= 0) { run = 0; start = i + 1; } else if (run > best) { best = run; span = [start, i + 1]; }
    });
    return span;
  }

  const fits = (base, code) => base !== 'N' && [...IUPAC[base]].every((b) => IUPAC[code].includes(b));
  /** Primers at the ends. seq is the trimmed read; returns what to keep. A primer in the middle is left alone. */
  function primers(seq, names = []) {
    const found = [];
    let from = 0, to = seq.length;
    for (const [gene, name, dir, primer] of Reference.primers) {
      for (const front of [true, false]) {
        const p = front ? primer : flip(primer), n = p.length, reach = 40;
        let hit = null;
        // The outer end of a primer may already be gone, as long as 12 bases of it are left.
        for (let at = front ? 12 - n : Math.max(0, seq.length - n - reach); front ? at <= reach : at <= seq.length - 12; at++) {
          const a = Math.max(0, -at), b = Math.min(n, seq.length - at);
          if (b - a < 12) continue;
          let wrong = 0;
          const max = b - a < n ? Math.floor((b - a) / 12) : Math.floor(n / 6);
          for (let k = a; k < b && wrong <= max; k++) if (!fits(seq[at + k], p[k])) wrong++;
          if (wrong <= max && (!hit || wrong / (b - a) < hit.wrong)) hit = { wrong: wrong / (b - a), size: b - a, cut: front ? at + n : at };
        }
        if (hit) found.push({ gene, name, reverse: front === (dir === 'R'), front, ...hit });
      }
    }
    const plain = names.map((x) => x.toLowerCase().replace(/[^a-z0-9]/g, ''));
    const known = (f) => f.gene !== 'M13' && plain.some((x) => x.includes(f.name.toLowerCase().replace(/[^a-z0-9]/g, '')));
    // Many primers share one place, so a primer from the file name goes first. An M13 tail lies further out than the primer behind it.
    const pick = (front) => found.filter((f) => f.front === front)
      .sort((a, b) => (a.gene === 'M13') - (b.gene === 'M13') || known(b) - known(a) || a.wrong - b.wrong || b.size - a.size)[0];
    const start = pick(true), end = pick(false);
    if (start) from = Math.max(0, start.cut);
    if (end) to = Math.min(seq.length, end.cut);
    return { from, to: Math.max(from, to), start, end };
  }

  // ---------- which gene, which way round ----------

  const CODE = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'; // TCAG order, standard code
  function translate(seq, frame, mitochondrial) {
    let out = '';
    for (let i = frame; i + 3 <= seq.length; i += 3) {
      const c = seq.slice(i, i + 3), k = [...c].reduce((s, b) => s * 4 + 'TCAG'.indexOf(b), 0);
      if (/[^ACGT]/.test(c)) out += 'X';
      else if (mitochondrial && c === 'TGA') out += 'W';
      else if (mitochondrial && c === 'ATA') out += 'M';
      else if (mitochondrial && (c === 'AGA' || c === 'AGG')) out += 'S'; // serine in most invertebrates; rare inside vertebrate genes
      else out += CODE[k];
    }
    return out;
  }

  const letter = Object.fromEntries([...Reference.aminoAcids].map((a, i) => [a, i]));
  /** Smith-Waterman for proteins, without the path: only score, start and end. */
  function protein(a, b) {
    const w = b.length + 1, col = [...b].map((c) => letter[c]);
    let prev = new Int32Array(w), from = new Int32Array(w), best = { score: 0 }; // from: where the alignment that ends here began
    for (let i = 1; i <= a.length; i++) {
      const row = new Int32Array(w), begin = new Int32Array(w), scores = Reference.blosum62[letter[a[i - 1]]], other = a[i - 1] === '*' ? -4 : -1;
      for (let j = 1; j < w; j++) {
        const d = prev[j - 1] + (scores ? scores[col[j - 1]] : other), u = prev[j] - 10, l = row[j - 1] - 10;
        const s = Math.max(0, d, u, l);
        row[j] = s;
        begin[j] = s === 0 ? 0 : s === d ? (prev[j - 1] ? from[j - 1] : (i - 1) * 4096 + j - 1) : s === u ? from[j] : begin[j - 1];
        if (s > best.score) best = { score: s, a1: i, b1: j, a0: Math.floor(begin[j] / 4096), b0: begin[j] % 4096 };
      }
      prev = row; from = begin;
    }
    return best;
  }

  /** Where the frame of x goes over into that of y: the place that costs the least of both alignments. */
  function border(x, y, ref) {
    if (x.b1 <= y.b0) return Math.round((x.to + y.from) / 2);
    const worth = (h, shift, b) => Reference.blosum62[letter[h.aa[b + shift]]]?.[letter[ref[b]]] ?? -4;
    let loss = 0, best = Infinity, at = y.b0;
    for (let b = y.b0; b < x.b1; b++) loss += worth(x, x.a1 - x.b1, b);
    for (let b = y.b0; b <= x.b1; b++) {
      if (loss < best) { best = loss; at = b; }
      if (b < x.b1) loss += worth(y, y.a0 - y.b0, b) - worth(x, x.a1 - x.b1, b);
    }
    return (at + x.a1 - x.b1) * 3 + x.frame;
  }

  const SURE = 90; // protein score; random sequences stay below 60 (see test.js)
  const LOCUS = 'GCATCGATGAAGAACGCAGC'; // conserved 5.8S site inside ITS, the place of primer ITS3
  /** Gene, strand, and for coding genes the reading frame, stop codons and shifts of the frame. */
  function identify(seq) {
    const strands = [seq, flip(seq)], hits = [];
    for (const gene of Object.keys(Reference.protein)) {
      const mito = gene === 'COI' || gene === 'CYTB';
      strands.forEach((s, k) => [0, 1, 2].forEach((frame) => {
        const aa = translate(s, frame, mito), hit = protein(aa, Reference.protein[gene]);
        if (hit.score >= SURE / 2) hits.push({ gene, reverse: k === 1, frame, aa, ...hit, from: hit.a0 * 3 + frame, to: hit.a1 * 3 + frame });
      }));
    }
    const top = hits.sort((a, b) => b.score - a.score)[0];
    if (top?.score >= SURE) {
      // The rest of the gene in another frame means that a base is missing or extra somewhere in between.
      const before = (x, y) => x.from < y.from - 60 && x.b0 < y.b0 - 20 && x.to < y.to - 60 && x.b1 < y.b1 - 20;
      const chain = [top];
      for (const h of hits) {
        if (h.gene !== top.gene || h.reverse !== top.reverse) continue;
        if (h.frame !== chain[0].frame && before(h, chain[0])) chain.unshift(h);
        else if (h.frame !== chain.at(-1).frame && before(chain.at(-1), h)) chain.push(h);
      }
      const shifts = chain.slice(1).map((h, i) => border(chain[i], h, Reference.protein[top.gene])), stops = [];
      chain.forEach((h, c) => {
        for (let i = h.a0; i < h.a1; i++) {
          const at = i * 3 + h.frame;
          if (h.aa[i] === '*' && at >= (shifts[c - 1] ?? 0) && at < (shifts[c] ?? Infinity)) stops.push(at);
        }
      });
      const first = chain[0], end = chain.at(-1);
      return { gene: top.gene, reverse: top.reverse, score: top.score, stops, shifts,
        covers: [first.b0 * 3 - first.from, end.b1 * 3 + (seq.length - end.to)] }; // ends of the read, counted in the reference gene
    }
    for (const [k, s] of strands.entries()) {
      for (let i = 0; i + LOCUS.length <= s.length; i++) {
        let wrong = 0;
        for (let j = 0; j < LOCUS.length && wrong < 3; j++) if (s[i + j] !== LOCUS[j]) wrong++;
        if (wrong < 3) return { gene: 'ITS', reverse: k === 1, stops: [], shifts: [] };
      }
    }
    const rna = ['12S', '16S'].flatMap((gene) => strands.map((s, k) => ({ gene, reverse: k === 1, score: Sanger.local(s, Reference.human[gene]).score }))).sort((a, b) => b.score - a.score)[0];
    return rna.score >= 40 ? { gene: rna.gene, reverse: rna.reverse, stops: [], shifts: [] } : null;
  }

  /** Share of bases equal to human mitochondrial DNA, for the genes that have a human reference. */
  function human(seq, gene) {
    if (!Reference.human[gene]) return null;
    const { pairs } = Sanger.local(seq, Reference.human[gene]), same = pairs.filter(([i, j]) => i !== null && j !== null && seq[i] === Reference.human[gene][j]).length;
    return pairs.length >= 100 ? same / pairs.length : null;
  }

  // ---------- forward and reverse ----------

  const NAMES = new Map(Reference.primers.map(([, name, dir]) => [name.toLowerCase().replace(/[^a-z0-9]/g, ''), dir]));
  for (const [k, v] of [['f', 'F'], ['fw', 'F'], ['fwd', 'F'], ['forward', 'F'], ['r', 'R'], ['rv', 'R'], ['rev', 'R'], ['reverse', 'R'], ['lco', 'F'], ['hco', 'R']]) NAMES.set(k, v);
  const parts = (name) => name.replace(/\.[a-z0-9]{1,5}$/i, '').split(/[_\s.-]+/).filter(Boolean);
  const direction = (part) => NAMES.get(part.toLowerCase());
  const isWell = (part) => /^[A-H](0?[1-9]|1[0-2])$/i.test(part);
  /** Pairs of names that differ only in the direction, and if needed in the well: [[forward, reverse]]. */
  function pairNames(names) {
    const split = names.map(parts), pairs = [], used = new Set();
    for (const wells of [false, true]) { // first without, then with a different well
      const match = (i, j) => {
        const a = split[i], b = split[j];
        if (a.length !== b.length) return false;
        let turned = 0, shared = 0;
        for (let k = 0; k < a.length; k++) {
          if (a[k].toLowerCase() === b[k].toLowerCase()) shared++;
          else if (direction(a[k]) === 'F' && direction(b[k]) === 'R') turned++;
          else if (!(wells && isWell(a[k]) && isWell(b[k]))) return false;
        }
        return turned === 1 && shared > 0;
      };
      const free = names.map((_, i) => i).filter((i) => !used.has(i)), made = [];
      for (const i of free) {
        const mates = free.filter((j) => j !== i && match(i, j));
        if (mates.length === 1 && free.filter((k) => k !== mates[0] && match(k, mates[0])).length === 1) made.push([i, mates[0]]);
      }
      for (const [i, j] of made) { pairs.push([i, j]); used.add(i).add(j); }
    }
    return pairs;
  }

  const cut = (r, [a, b]) => ({ ...r, seq: r.seq.slice(a, b), qual: r.qual && r.qual.slice(a, b), pos: r.pos && r.pos.slice(a, b) });
  const turn = (r) => ({ ...r, seq: flip(r.seq), qual: r.qual && [...r.qual].reverse(), pos: r.pos && [...r.pos].reverse() });

  /** One sequence from two reads; null when they do not overlap. */
  function join(one, two) {
    const plain = (r) => ({ seq: r.seq, qual: r.qual || Array(r.seq.length).fill(LIMITS.unsure), second: [], checked: [] });
    const a = plain(one), b = plain(two), o = Sanger.overlap(a, b);
    if (!o || o.rows.length < 50) return null;
    const c = Sanger.consensus(a, b, o), kept = c.cols.filter((x) => x.b !== '-');
    return { seq: kept.map((x) => x.b).join(''), qual: kept.map((x) => x.q), overlap: o.rows.length, conflicts: c.conflicts };
  }

  // ---------- one specimen ----------

  /** reads: one read, or a forward and a reverse read. Gives the sequence to search with and what to look at first. */
  function prepare(reads) {
    const spans = reads.map(trim), trimmed = reads.map((r, i) => cut(r, spans[i]));
    const notes = [], say = (level, key, vars = {}) => notes.push({ level, key, vars }); // level: ok, look or stop
    let work = trimmed[0], joined = null;
    if (reads.length === 2) {
      joined = Math.min(...trimmed.map((r) => r.seq.length)) >= 50 ? join(...trimmed) : null;
      if (joined) work = { ...joined, pos: null };
      else work = trimmed.reduce((a, b) => (b.seq.length > a.seq.length ? b : a));
    }
    const lead = trimmed.indexOf(work); // the read that is used alone, or -1 for a pair
    const ends = primers(work.seq, reads.map((r) => r.name)), before = work.seq.length;
    work = cut(work, [ends.from, ends.to]);
    let gene = work.seq.length >= 60 ? identify(work.seq) : null;
    const named = [ends.start, ends.end].filter((p) => p && p.gene !== 'M13');
    if (!gene && named.length) gene = { gene: named[0].gene, reverse: named[0].reverse, stops: [], shifts: [], fromPrimer: true };
    const reverse = Boolean(gene?.reverse);
    if (reverse) work = turn(work);
    const seq = [...work.seq].map((b, i) => (work.qual && work.qual[i] < LIMITS.unread ? 'N' : b)).join('');
    const n = seq.length, unread = (seq.match(/N/g) || []).length, low = work.qual ? work.qual.filter((q) => q < LIMITS.unsure).length : null;
    const error = work.qual && n ? work.qual.reduce((s, q) => s + 10 ** (-q / 10), 0) : null; // expected number of wrong bases

    if (n < LIMITS.usable) say('stop', 'short', { n, min: LIMITS.usable });
    else if (n < LIMITS.advised) say('look', 'shortish', { n, min: LIMITS.advised });
    else if (gene?.gene === 'COI' && n < LIMITS.full) say('look', 'partial', { n, min: LIMITS.full });
    else say('ok', 'length', { n });
    // Place in the reference gene, if no base is missing or extra: then samples can be compared without an alignment.
    const place = gene?.covers && !gene.shifts.length && gene.covers[1] - gene.covers[0] === n ? gene.covers[0] : null;
    let covered = null, offset = 0; // offset: where the sequence starts in the COI barcode
    if (gene?.gene === 'COI' && gene.covers) {
      const [a, b] = Reference.barcode;
      covered = Math.max(0, Math.min(b, gene.covers[1]) - Math.max(a, gene.covers[0]));
      offset = gene.covers[0] - a;
      if (n >= LIMITS.usable && covered < 100) say('look', 'outside');
    }
    if (n >= LIMITS.usable) {
      if (work.qual) say(unread / n > 0.01 || low / n > 0.1 ? 'look' : 'ok', 'quality', { low, unread, error: Math.max(0, error) });
      else say('look', 'noQuality', { unread });
      if (joined) say(joined.conflicts / joined.overlap > 0.02 ? 'look' : 'ok', 'pair', { overlap: joined.overlap, conflicts: joined.conflicts });
      else if (reads.length === 2) say('look', 'noPair', { name: reads[lead].name });
      // Second peaks, counted in the part of each trace that is used.
      const seen = trimmed.map((r) => (r.pos?.length && r.clean ? { peaks: r.mixed.filter((p) => p >= r.pos[0] && p <= r.pos.at(-1)).length, of: r.pos.length } : null)).filter((x, i) => x && (joined || i === lead));
      if (seen.length) {
        const worst = seen.reduce((a, b) => (b.peaks / b.of > a.peaks / a.of ? b : a));
        say(worst.peaks / worst.of > LIMITS.mixed ? 'look' : 'ok', 'mixed', worst);
      }
      if (gene) {
        if (gene.score) { // a coding gene that was recognised by its protein
          const at = (p) => p + 1;
          if (gene.shifts.length) say('look', 'shift', { n: gene.shifts.length, at: gene.shifts.map(at).join(', ') });
          if (gene.stops.length) say('look', 'stops', { n: gene.stops.length, at: gene.stops.map(at).join(', ') });
          if (!gene.shifts.length && !gene.stops.length) say('ok', 'open');
        }
        const same = human(seq, gene.gene);
        if (same >= LIMITS.human) say('look', 'human', { pct: Math.floor(same * 1000) / 10 });
        else if (same !== null) say('ok', 'notHuman', { pct: Math.floor(same * 1000) / 10 });
      } else say('look', 'unknown');
    }
    const verdict = notes.some((x) => x.level === 'stop') ? 'stop' : notes.some((x) => x.level === 'look') ? 'look' : 'ok';
    return { seq, qual: work.qual, gene: gene?.gene || null, sureGene: Boolean(gene && !gene.fromPrimer), reverse, covered, offset, place, marks: [...(gene?.stops || []), ...(gene?.shifts || [])], notes, verdict, joined, lead, spans, trimmed,
      primers: [ends.start, ends.end].filter(Boolean).map((p) => p.name), removed: before - (ends.to - ends.from), ends, low, unread };
  }

  /** Name for a FASTA header: no spaces, because search sites read only up to the first one. */
  const label = (name) => name.replace(/\.(ab1|abi|seq|fa|fas|fasta|txt)$/i, '').trim().replace(/[\s>|;,]+/g, '_') || 'sequence';
  const fasta = (name, seq) => `>${label(name)}\n${seq.replace(/.{60}(?=.)/g, '$&\n')}\n`;
  const blastLink = (name, seq) => `https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastn&PAGE_TYPE=BlastSearch&DATABASE=core_nt&QUERY=${encodeURIComponent(`>${label(name)}\n${seq}`)}`;

  /** What is needed to compare a sample with others: uncertain bases become N, so that reading errors do not count as a difference. */
  const compared = (r) => ({ seq: [...r.seq].map((b, i) => (r.qual && r.qual[i] < LIMITS.unsure ? 'N' : b)).join(''), start: r.place });

  return { LIMITS, readAb1, readText, trim, primers, translate, protein, identify, human, pairNames, join, prepare, compared, label, fasta, blastLink };
})();
