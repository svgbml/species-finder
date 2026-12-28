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
  compare();
}
function draw() {
  if (!specimens.length) return barcode($('hero'), hero, 0, hero.length);
  drawTrees();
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

// ---------- trees: how much the samples differ, per gene ----------

const known = new WeakMap(); // result of a sample > result of another sample > their difference
let trees = [], round = 0; // {gene, list, all, stay, out, tree, chosen}; the round stops a calculation that is out of date
async function compare() {
  const own = ++round, genes = new Map();
  for (const s of usable()) if (s.result.gene) genes.set(s.result.gene, [...(genes.get(s.result.gene) || []), s]);
  const groups = [...genes].filter(([, list]) => list.length > 1), total = groups.reduce((n, [, list]) => n + list.length * (list.length - 1) / 2, 0), made = [];
  $('toTree').hidden = !groups.length;
  let done = 0, pause = Date.now() + 60;
  for (const [gene, list] of groups) {
    const all = list.map(() => Array(list.length).fill(0)), parts = list.map((s) => Calc.compared(s.result));
    for (let i = 0; i < list.length; i++) for (let j = 0; j < i; j++) {
      const [a, b] = [list[i].result, list[j].result], seen = known.get(a)?.get(b) ?? known.get(b)?.get(a);
      if (seen === undefined) {
        if (!known.has(a)) known.set(a, new Map());
        known.get(a).set(b, Tree.difference(parts[i], parts[j]) ?? -1); // -1: too little in common
      }
      const d = seen ?? known.get(a).get(b);
      all[i][j] = all[j][i] = d < 0 ? null : d;
      done++;
      if (Date.now() > pause) {
        $('trees').replaceChildren(el('p', { className: 'dim' }, t('comparing', { i: num(done), n: num(total) })));
        await new Promise((r) => setTimeout(r)); // keeps the page usable
        if (own !== round) return;
        pause = Date.now() + 60;
      }
    }
    const [stay, out] = Tree.complete(all);
    const tree = stay.length > 1 ? Tree.build(stay.map((i) => stay.map((j) => all[i][j]))) : null;
    const before = trees.find((x) => x.gene === gene), kept = stay.findIndex((i) => list[i] === before?.list[before.stay[before.chosen]]);
    made.push({ gene, list, all, stay, out, tree, chosen: Math.max(0, kept) });
  }
  trees = made;
  showTrees();
}
const leaves = (x) => (x.kids ? x.kids.flatMap(leaves) : [x.leaf]);
function showTrees() {
  const strange = usable().filter((s) => !s.result.gene).map(title);
  $('trees').replaceChildren(...(trees.length ? [el('h2', {}, t('treesTitle')), el('p', { className: 'dim' }, t('treesText')), ...trees.map(treeBox),
    ...(strange.length ? [el('p', { className: 'dim' }, t('treeStrange', { names: strange.join(', ') }))] : [])] : []));
  drawTrees();
}
function treeBox(x) {
  const name = (i) => title(x.list[x.stay[i]]), out = x.out.map((i) => title(x.list[i]));
  const box = el('section', { className: 'tree' }, el('h3', {}, `${t('gene_' + x.gene)}, ${t('samples', { n: num(x.stay.length) })}`));
  if (x.tree) {
    const pct = (i) => t('percent', { n: num(x.all[x.stay[i]][x.stay[x.chosen]] * 100, 1) });
    const rows = leaves(x.tree).map((i) => {
      const s = x.list[x.stay[i]], look = verdict(s) === 'look';
      const b = el('button', { type: 'button', title: name(i), onclick: () => {
        x.chosen = i;
        const next = treeBox(x);
        box.replaceWith(next);
        drawTrees();
        next.querySelector('[aria-pressed=true]').focus({ preventScroll: true });
      } }, el('span', { className: 'who' }, name(i)), ...(look ? [el('span', { className: 'mark look' }, el('span', { className: 'hush' }, t('look')))] : []), el('span', { className: 'far' }, i === x.chosen ? t('chosen') : pct(i)));
      b.setAttribute('aria-pressed', i === x.chosen);
      return el('li', {}, b);
    });
    const pic = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
    pic.setAttribute('role', 'img');
    pic.setAttribute('aria-label', t('treeLabel', { n: num(x.stay.length) }));
    box.append(el('p', {}, t('treeAgainst', { name: name(x.chosen) })), el('div', { className: 'branches' }, pic, el('ol', {}, ...rows)),
      el('div', { className: 'row' }, el('button', { type: 'button', onclick: () => saveTable(x) }, t('treeTable')), el('button', { type: 'button', onclick: () => download(`${x.gene}.nwk`, Tree.newick(x.tree, x.stay.map((i) => Calc.label(title(x.list[i])))), 'text/plain') }, t('treeFile'))));
  }
  if (out.length) box.append(el('p', { className: 'dim' }, t('treeOut', { names: out.join(', '), min: Tree.SHARED })));
  return box;
}
function saveTable(x) {
  const order = [...(x.tree ? leaves(x.tree).map((i) => x.stay[i]) : []), ...x.out], names = order.map((i) => title(x.list[i]));
  download(`${x.gene}.csv`, Kit.toCsv([[t('treeCorner'), ...names], ...order.map((i, k) => [names[k], ...order.map((j) => (x.all[i][j] === null ? '' : Math.round(x.all[i][j] * 1e4) / 100))])], lang));
}
function drawTrees() {
  const boxes = [...document.querySelectorAll('#trees .tree')];
  trees.forEach((x, k) => {
    const pic = boxes[k]?.querySelector('svg');
    if (!pic) return;
    const rows = [...boxes[k].querySelectorAll('li')], h = rows[0].offsetHeight, w = pic.clientWidth, order = leaves(x.tree), high = h * rows.length, foot = 34;
    const deep = (n) => n.length + Math.max(0, ...(n.kids || []).map(deep)), most = Math.max(deep(x.tree), 0.01), px = (d) => 6 + (d / most) * (w - 26); // at least 1% wide, so that almost equal samples also look that way
    const add = (tag, attrs, text = '') => { const e = document.createElementNS(pic.namespaceURI, tag); for (const a in attrs) e.setAttribute(a, attrs[a]); e.textContent = text; pic.append(e); };
    pic.replaceChildren();
    pic.setAttribute('height', high + foot);
    let lines = '', leaders = '';
    const tips = [];
    const walk = (n, from) => { // gives the height at which the branch arrives
      const at = from + n.length;
      let y;
      if (n.kids) {
        const ys = n.kids.map((c) => walk(c, at));
        y = (ys[0] + ys.at(-1)) / 2;
        lines += `M${px(at)} ${ys[0]}V${ys.at(-1)}`;
      } else {
        y = (order.indexOf(n.leaf) + 0.5) * h;
        leaders += `M${px(at) + 8} ${y}H${w}`;
        tips.push({ cx: px(at), cy: y, r: n.leaf === x.chosen ? 6 : 3.5, class: n.leaf === x.chosen ? 'tip on' : 'tip' });
      }
      lines += `M${px(from)} ${y}H${px(at)}`;
      return y;
    };
    walk(x.tree, 0);
    add('path', { d: leaders, class: 'leader' });
    add('path', { d: lines, class: 'line' });
    tips.forEach((tip) => add('circle', tip));
    // A scale of 1, 2 or 5 times a power of ten.
    const room = most * 0.6, ten = 10 ** Math.floor(Math.log10(room)), step = [5, 2, 1].map((f) => f * ten).find((s) => s <= room), a = px(0), b = px(step);
    add('path', { d: `M${a} ${high + 6}v6H${b}v-6`, class: 'line' });
    add('text', { x: a, y: high + 28 }, t('treeScale', { n: num(step * 100, 2) }));
  });
}
$('toTree').onclick = () => $('trees').scrollIntoView({ behavior: matchMedia('(prefers-reduced-motion: reduce)').matches ? 'auto' : 'smooth' });

// ---------- buttons ----------

const hero = Example.animal(); // the barcode of an animal that does not exist
$('example').onclick = () => { say('busy', { i: 1, n: 8 }); setTimeout(() => add(Example.run(lang === 'nl' ? 'voorbeeld' : 'example').map((f) => ({ name: f.name, read: async () => [Calc.readAb1(f.name, f.bytes)] })))); };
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
