'use strict';
// The screen. kit.js supplies $, el, t, num, download, readText, onFiles, seal, recall and remember.
const DYE = { A: '#1d8a4e', C: '#2361c4', G: '#17131f', T: '#d6322d', N: '#d5d5df' };
let specimens = []; // {names, reads, result} or {names, error}
let current = null, message = () => '';

const say = (key, vars) => { message = () => t(key, vars); $('status').textContent = message(); };
const title = (s) => s.names.map(Calc.label).reduce((a, b) => { // the part that a forward and a reverse name share
  const [x, y] = [a, b].map((n) => n.split(/(?=[_.-])/)), same = x.filter((p, i) => p === y[i]).join('').replace(/^[_.-]+|[_.-]+$/g, '');
  return same || a;
});
const usable = () => specimens.filter((s) => s.result && s.result.verdict !== 'stop');
const verdict = (s) => s.result?.verdict || 'stop';
const geneOf = (s) => t('gene_' + (s.result.gene || 'none'));

// ---------- files ----------

let queue = Promise.resolve();
const add = (files) => (queue = queue.then(() => load(files)).catch((e) => { console.error(e); say('err_unknown'); }));
/** files: [{name, read}], where read gives a list of reads. Names that belong together become one specimen. */
async function load(files) {
  const known = new Set(specimens.flatMap((s) => s.names)), reads = [], broken = [];
  for (const [i, f] of files.entries()) {
    say('busy', { i: i + 1, n: files.length });
    await new Promise((r) => setTimeout(r)); // let the page repaint between files
    try { reads.push(...(await f.read()).filter((r) => !known.has(r.name))); } catch (e) {
      if (!e.code) console.error(e);
      if (!known.has(f.name)) broken.push({ names: [f.name], error: `err_${e.code}` in TEXT.en ? `err_${e.code}` : 'err_unknown' });
    }
  }
  if (!reads.length && !broken.length) return say('nothing');
  // A new read can be the other half of a single read that is already open.
  const single = specimens.filter((s) => s.reads?.length === 1), pool = [...single.map((s) => s.reads[0]), ...reads];
  const pairs = Calc.pairNames(pool.map((r) => r.name)), taken = new Set(pairs.flat());
  const fresh = pairs.map(([a, b]) => [pool[a], pool[b]]).concat(reads.filter((r) => !taken.has(pool.indexOf(r))).map((r) => [r]));
  specimens = specimens.filter((s) => !(s.reads?.length === 1 && taken.has(pool.indexOf(s.reads[0]))));
  for (const [i, list] of fresh.entries()) {
    say('busy', { i: i + 1, n: fresh.length });
    await new Promise((r) => setTimeout(r));
    specimens.push(make(list));
  }
  specimens.push(...broken);
  sort();
  message = () => '';
  if (!specimens.includes(current)) current = specimens.length === 1 ? specimens[0] : null;
  render();
}
const make = (reads) => ({ names: reads.map((r) => r.name), reads, result: Calc.prepare(reads) });
const sort = () => specimens.sort((a, b) => a.names[0].localeCompare(b.names[0], undefined, { numeric: true }));
const isAb1 = (bytes) => String.fromCharCode(...bytes.subarray(0, 4)) === 'ABIF';
const fromDisk = (f) => ({ name: f.name, read: async () => {
  const bytes = new Uint8Array(await f.arrayBuffer());
  return isAb1(bytes) || /\.abi?1?$/i.test(f.name) ? [Calc.readAb1(f.name, bytes)] : Calc.readText(f.name, await readText(f));
} });
function paste(text) {
  if (!text.trim()) return;
  seal();
  add([{ name: t('pasted'), read: async () => Calc.readText(t('pasted'), text) }]);
}

// ---------- pairs made by hand ----------

function combine(s, mate) {
  const [own, ...others] = s.reads;
  specimens = specimens.filter((x) => x !== s && x !== mate);
  specimens.push(...others.map((r) => make([r])));
  current = make(mate ? [own, mate.reads[0]] : [own]);
  specimens.push(current);
  sort();
  render();
  $('drawer').querySelector('select')?.focus();
}

// ---------- drawing ----------

function sharp(cv) {
  const w = cv.clientWidth, h = cv.clientHeight, dpr = devicePixelRatio || 1, ctx = cv.getContext('2d');
  cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr);
  ctx.scale(dpr, dpr);
  return { ctx, w, h };
}
/** The DNA barcode: one stripe per base. COI sequences keep their place in the barcode, so rows can be compared. */
function barcode(cv, seq, offset = 0, span = Math.max(seq.length, 658)) {
  const { ctx, w, h } = sharp(cv), k = w / span;
  ctx.fillStyle = '#ececf2';
  ctx.fillRect(0, h / 2 - 0.5, w, 1); // the empty part of the label
  for (let i = 0; i < seq.length; i++) {
    const x = (i + offset) * k;
    ctx.fillStyle = DYE[seq[i]] || DYE.N;
    ctx.fillRect(x, 0, k + 0.3, h);
  }
}
const place = (s) => { // stays inside the label, also when a bit of the gene next to the barcode was read
  const { result: r } = s, start = Math.max(0, r.gene === 'COI' ? r.offset : 0);
  return [start, Math.max(658, start + r.seq.length)];
};
function quality(cv, read, [a, b]) {
  const { ctx, w, h } = sharp(cv), n = read.seq.length, k = w / n, css = getComputedStyle(cv), top = 60;
  const ink = (name) => { cv.style.color = `var(${name})`; return css.color; }; // a canvas does not understand light-dark()
  const used = ink('--plum'), cut = ink('--edge'), text = ink('--ink'), back = ink('--label');
  read.qual.forEach((q, i) => {
    ctx.fillStyle = i >= a && i < b ? used : cut;
    const y = (Math.min(q, top) / top) * h;
    ctx.fillRect(i * k, h - y, Math.max(k, 0.6), y);
  });
  ctx.fillStyle = text;
  ctx.fillRect(0, h - (Calc.LIMITS.unsure / top) * h, w, 1);
  ctx.font = `13px ${css.fontFamily}`;
  ctx.textBaseline = 'bottom';
  ctx.lineWidth = 3;
  ctx.strokeStyle = back;
  ctx.strokeText('20', 2, h - (Calc.LIMITS.unsure / top) * h - 1);
  ctx.fillText('20', 2, h - (Calc.LIMITS.unsure / top) * h - 1);
}

// ---------- page ----------

function render() { // called at the start and after a change of language
  $('start').hidden = specimens.length > 0;
  $('work').hidden = !specimens.length;
  $('clear').disabled = !specimens.length;
  $('status').textContent = message();
  $('pasteBox').placeholder = t('pasteHint');
  $('sources').replaceChildren(...SOURCES.map(([name, href]) => el('li', {}, el('a', { href, target: '_blank', rel: 'noreferrer' }, name))));
  $('drawer').setAttribute('aria-label', t('drawer'));
  if (specimens.length) {
    const count = (v) => specimens.filter((s) => verdict(s) === v).length;
    $('count').textContent = t('count', { ok: count('ok'), look: count('look'), stop: count('stop') });
    $('allFasta').textContent = t('allFasta', { n: usable().length });
    $('allFasta').disabled = !usable().length;
    $('drawer').replaceChildren(...specimens.map(row));
  }
  draw();
}
function draw() {
  if (!specimens.length) return barcode($('hero'), hero, 0, hero.length);
  [...$('drawer').children].forEach((li, i) => {
    const s = specimens[i];
    if (s.result) barcode(li.querySelector('.pull canvas'), s.result.seq, ...place(s));
    li.querySelectorAll('.quality').forEach((cv) => { const k = Number(cv.dataset.read); quality(cv, s.reads[k], s.result.spans[k]); });
  });
}

function row(s) {
  const open = s === current, v = verdict(s), r = s.result;
  const strip = el('canvas', { ariaLabel: r ? t('stripLabel', { n: num(r.seq.length) }) : '' });
  strip.setAttribute('role', 'img');
  const button = el('button', { type: 'button', className: 'pull', onclick: () => {
    current = open ? null : s;
    render();
    const li = $('drawer').children[specimens.indexOf(s)];
    li.querySelector('.pull').focus({ preventScroll: true });
    if (!open) li.scrollIntoView({ block: 'nearest' });
  } }, el('span', {}, el('b', {}, title(s)), el('small', {}, r ? `${geneOf(s)}, ${t('bases', { n: num(r.seq.length) })}` : t(s.error))), r ? strip : el('span'), el('span', { className: `mark ${v}` }, t(v)));
  button.setAttribute('aria-expanded', open);
  return el('li', {}, button, ...(open ? [sheet(s)] : []));
}

function noteText({ key, level, vars }) {
  const shown = Object.fromEntries(Object.entries(vars).map(([k, v]) => [k, typeof v === 'number' ? num(v, 1) : v]));
  const more = level === 'look' && key === 'mixed' ? ' ' + t('note_mixedMore') : '';
  return t('note_' + key, shown) + more;
}
function sheet(s) {
  if (!s.result) return el('div', { className: 'sheet' }, el('p', { className: 'wide' }, t(s.error)));
  const { result: r } = s, rank = { stop: 0, look: 1, ok: 2 };
  const notes = [...r.notes].sort((a, b) => rank[a.level] - rank[b.level]).map((x) => el('li', { className: x.level }, el('span', {}, noteText(x))));
  const last = r.notes.some((x) => /^(stops|shift)$/.test(x.key)) && notes[r.notes.filter((x) => x.level !== 'ok').length - 1];
  if (last) notes.splice(notes.indexOf(last) + 1, 0, el('li', { className: 'look' }, el('span', {}, t('note_numt'))));
  const named = r.primers.every((p) => s.names.some((n) => n.toLowerCase().includes(p.toLowerCase())));
  const done = [r.covered ? t('covered', { n: num(r.covered) }) + '.' : '', r.primers.length ? t(named ? 'cut' : 'cutLike', { names: r.primers.join(', ') }) : '', r.reverse ? t('turned') : '',
    s.reads.some((x) => x.source === 'trace') ? t('recalled') : ''].filter(Boolean);

  const parts = [el('section', {}, el('h2', { className: r.verdict }, t('head_' + r.verdict)), el('ul', { className: 'notes' }, ...notes), el('p', { className: 'dim' }, done.join(' ')))];
  if (r.verdict !== 'stop') {
    const name = title(s), lib = r.gene === '16S' || r.gene === 'CYTB' ? 'lib_12S' : 'lib_' + (r.gene || 'none');
    const copy = async (quiet) => { try { await navigator.clipboard.writeText(Calc.fasta(name, r.seq)); if (!quiet) say('copied'); } catch { say('copyFail'); } };
    parts.push(el('section', { className: 'search' }, el('h3', {}, t('searchTitle')),
      el('div', { className: 'row' }, el('button', { type: 'button', className: 'act', onclick: () => download(Calc.label(name) + '.fasta', Calc.fasta(name, r.seq), 'text/plain') }, t('saveFasta')),
        el('button', { type: 'button', onclick: () => copy() }, t('copy'))),
      el('p', {}, t(lib)), el('a', { href: 'https://id.boldsystems.org/', target: '_blank', rel: 'noreferrer' }, t('bold')),
      el('p', {}, t('blastText')), el('a', { href: Calc.blastLink(name, r.seq), target: '_blank', rel: 'noreferrer', onclick: () => { copy(true); } }, t('blast'))));
  }
  const reads = el('section', { className: 'wide' }, el('h3', {}, t('readsTitle')));
  s.reads.forEach((read, k) => {
    const [a, b] = r.spans[k];
    reads.append(el('p', { className: 'dim' }, b > a ? t('kept', { name: read.name, a: num(a + 1), b: num(b), n: num(read.seq.length) }) : t('noneKept', { name: read.name })));
    if (read.qual) {
      const cv = el('canvas', { className: 'quality', ariaLabel: t('qualityLabel', { name: read.name }) });
      cv.dataset.read = k;
      cv.setAttribute('role', 'img');
      reads.append(cv);
    }
  });
  const mates = specimens.filter((x) => x !== s && x.reads?.length === 1);
  if (mates.length || s.reads.length > 1) {
    const pick = el('select', { onchange: () => combine(s, mates[Number(pick.value)]) }, el('option', { value: -1 }, t('alone')),
      ...(s.reads.length > 1 ? [el('option', { value: -2, selected: true }, s.names[1])] : []), ...mates.map((m, i) => el('option', { value: i }, m.names[0])));
    reads.append(el('label', { className: 'row' }, t('together'), pick));
  }
  parts.push(reads);
  if (r.seq.length) {
    const near = new Set(r.marks.flatMap((m) => [m, m + 1, m + 2])), out = [];
    [...r.seq].forEach((b, i) => {
      if (i && i % 10 === 0) out.push(' ');
      const low = r.qual && r.qual[i] < Calc.LIMITS.unsure, letter = low ? b.toLowerCase() : b;
      out.push(near.has(i) ? el('mark', {}, letter) : low ? el('span', { className: 'low' }, letter) : letter);
    });
    parts.push(el('section', { className: 'wide' }, el('h3', {}, t('seqTitle')), el('p', { className: 'seq' }, ...out), el('p', { className: 'dim' }, t('seqKey'))));
  }
  return el('div', { className: 'sheet' }, ...parts);
}

// ---------- buttons ----------

const hero = Example.animal(); // the barcode of an animal that does not exist
$('example').onclick = () => { say('busy', { i: 1, n: 6 }); setTimeout(() => add(Example.run(lang === 'nl' ? 'voorbeeld' : 'example').map((f) => ({ name: f.name, read: async () => [Calc.readAb1(f.name, f.bytes)] })))); };
$('pasteUse').onclick = () => paste($('pasteBox').value);
$('allFasta').onclick = () => download(t('fastaFile'), usable().map((s) => Calc.fasta(title(s), s.result.seq)).join(''), 'text/plain');
$('csv').onclick = () => download(t('csvFile'), Kit.toCsv([TEXT[lang].csvHead, ...specimens.map((s) => (s.result
  ? [title(s), t(verdict(s)), geneOf(s), s.result.seq.length, s.result.covered ?? '', s.result.low ?? '', s.result.unread, s.result.notes.filter((x) => x.level !== 'ok').map(noteText).join(' '), s.names.join(' + '), s.result.seq]
  : [title(s), t('stop'), '', 0, '', '', '', t(s.error), s.names.join(' + '), '']))], lang));
addEventListener('paste', (e) => { if (!e.target.closest?.('textarea, input')) paste(e.clipboardData.getData('text')); });
addEventListener('resize', draw);
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', draw);
$('theme').addEventListener('change', () => requestAnimationFrame(draw));
onFiles((list) => add(list.map(fromDisk)));
start();
