// node --test    (only invented data)
const test = require('node:test');
const assert = require('node:assert');
const fs = require('node:fs');
const { execFileSync } = require('node:child_process');
const TOOL = require('./tool.js');
for (const f of ['kit-text', 'kit', 'basecall', 'references', 'calc', 'tree', 'example', 'text']) require(`./${f}.js`);
const read = (f) => fs.readFileSync(`${__dirname}/${f}`, 'utf8');

// ---------- the species finder ----------

const plain = (seq, name = 'x') => ({ name, seq, qual: null, pos: null, mixed: [], clean: null });
const has = (r, key, level = 'look') => r.notes.some((n) => n.key === key && n.level === level);
const files = Example.run(), reads = files.slice(0, 5).map((f) => Calc.readAb1(f.name, f.bytes));

test('the example: a good pair, a pseudogene, a mixture, human DNA and a failed reaction', () => {
  assert.deepEqual(Calc.pairNames(files.map((f) => f.name)), [[0, 1]]);
  const [pair, copy, mix, person] = [reads.slice(0, 2), [reads[2]], [reads[3]], [reads[4]]].map(Calc.prepare);
  assert.equal(pair.verdict, 'ok');
  assert.equal(pair.covered, 658);
  assert.equal(pair.joined.conflicts, 0);
  assert.ok(has(copy, 'stops') && has(copy, 'shift'));
  assert.ok(has(mix, 'mixed'));
  assert.ok(has(person, 'human') && !has(pair, 'human'));
  assert.throws(() => Calc.readAb1(files[5].name, files[5].bytes), { code: 'unreadable' });
});

test('a reverse read is turned to the direction of the gene', () => {
  const [fw, rv] = [Calc.prepare([reads[0]]), Calc.prepare([reads[1]])];
  assert.ok(!fw.reverse && rv.reverse);
  assert.ok(fw.seq.includes(rv.seq.slice(100, 500)));
});

test('trimming cuts bad ends and keeps the middle', () => {
  const qual = [...Array(20).fill(5), ...Array(200).fill(40), ...Array(50).fill(8)];
  assert.deepEqual(Calc.trim({ seq: 'A'.repeat(270), qual }), [20, 220]);
  assert.deepEqual(Calc.trim(plain('NNACGTNACGNNN')), [2, 10]);
  assert.deepEqual(Calc.trim(plain('NNNN')), [0, 0]);
});

test('primers are cut at both ends, also when a part of them is missing, and not in the middle', () => {
  const s = Example.animal(), end = Sanger.revcomp(Example.HCO);
  for (const read of [Example.LCO + s + end, Example.LCO.slice(10) + s + end.slice(0, 14), 'TGTAAAACGACGGCCAGT' + Example.LCO + s + end]) {
    const cut = Calc.primers(read, ['a_LCO1490', 'a_HCO2198']);
    assert.equal(read.slice(cut.from, cut.to), s);
    assert.deepEqual([cut.start.name, cut.end.name], ['LCO1490', 'HCO2198']);
  }
  const back = Calc.primers(Sanger.revcomp(Example.LCO + s + end));
  assert.equal(back.to - back.from, 658);
  assert.ok(back.start.reverse);
  const inside = s.slice(0, 300) + Example.LCO + s.slice(300);
  assert.equal(Calc.primers(inside).to - Calc.primers(inside).from, inside.length);
});

test('a missing or extra base is found close to its place', () => {
  for (const at of [150, 260, 400, 520]) {
    const s = Example.animal();
    for (const read of [s.slice(0, at) + s.slice(at + 1), s.slice(0, at) + 'A' + s.slice(at)]) {
      const { shifts } = Calc.identify(read);
      assert.equal(shifts.length, 1);
      assert.ok(Math.abs(shifts[0] - at) <= 12, `${shifts[0]} instead of ${at}`);
    }
    assert.deepEqual([Calc.identify(s).shifts, Calc.identify(s).stops], [[], []]);
  }
});

test('genes are recognised, random sequences are not', () => {
  for (const gene of ['COI', 'CYTB', '12S', '16S']) {
    const part = Reference.human[gene].slice(100, 700), found = Calc.identify(Sanger.revcomp(part));
    assert.equal(found.gene, gene);
    assert.ok(found.reverse);
  }
  assert.equal(Calc.identify('ACGT'.repeat(40) + 'GCATCGATGAAGAACGCAGC' + 'TTGA'.repeat(40)).gene, 'ITS');
  for (let k = 0; k < 6; k++) assert.equal(Calc.identify(Array.from({ length: 650 }, () => 'ACGT'[Math.floor(Example.random() * 4)]).join('')), null);
});

test('the reference barcode is 658 bases between the Folmer primers', () => {
  const [a, b] = Reference.barcode, coi = Reference.human.COI;
  const wrong = (x, y) => [...x].filter((c, i) => c !== y[i]).length;
  assert.equal(b - a, 658);
  assert.ok(wrong(coi.slice(a - 25, a), Example.LCO) <= 6);
  assert.ok(wrong(coi.slice(b, b + 26), Sanger.revcomp(Example.HCO)) <= 6);
  for (const gene of ['COI', 'CYTB']) assert.ok(Calc.translate(Reference.human[gene], 0, true).startsWith(Reference.protein[gene].slice(0, 200)));
});

test('names of forward and reverse files', () => {
  assert.deepEqual(Calc.pairNames(['s1_F.ab1', 's2_F.ab1', 's1_R.ab1', 's2_R.ab1']), [[0, 2], [1, 3]]);
  assert.deepEqual(Calc.pairNames(['x_LCO1490_A01.ab1', 'x_HCO2198_A07.ab1']), [[0, 1]]); // another well
  assert.deepEqual(Calc.pairNames(['A1_F.ab1', 'B1_R.ab1', 's1_F.ab1', 's1_F2.ab1']), []);
  assert.deepEqual(Calc.pairNames(['s_A1_F.ab1', 's_B1_R.ab1', 's_C1_F.ab1', 's_D1_R.ab1']), []); // more than one possibility
});

test('text: several FASTA records, short sequences and nonsense', () => {
  const s = Example.animal(), list = Calc.readText('f.fasta', `>one a\n${s.slice(0, 300)}\n${s.slice(300)}\n>two\nacgu\n`);
  assert.deepEqual(list.map((r) => r.name), ['one a', 'two']);
  assert.equal(list[0].seq, s);
  assert.equal(list[1].seq, 'ACGT');
  assert.equal(Calc.prepare([list[0]]).covered, 658);
  assert.equal(Calc.prepare([list[1]]).verdict, 'stop');
  for (const bad of ['', 'hello world!', '>only a name']) assert.throws(() => Calc.readText('x', bad), { code: 'nodna' });
});

test('output: one word as FASTA name and a link that holds the sequence', () => {
  assert.equal(Calc.fasta('my sample>1.ab1', 'ACGT'), '>my_sample_1\nACGT\n');
  const link = new URL(Calc.blastLink('a b.ab1', 'ACGT'));
  assert.equal(link.searchParams.get('QUERY'), '>a_b\nACGT');
});

test('differences: the shared part counts, uncertain bases do not, and alignment gives the same as the place in the gene', () => {
  const s = Example.animal(), change = (x, i) => x.slice(0, i) + (x[i] === 'A' ? 'C' : 'A') + x.slice(i + 1);
  const other = [100, 200, 300, 400].reduce(change, s);
  assert.equal(Tree.difference({ seq: s, start: 47 }, { seq: s.slice(50), start: 97 }), 0);
  assert.equal(Tree.difference({ seq: s, start: 0 }, { seq: other, start: 0 }), 4 / 658);
  assert.equal(Tree.difference({ seq: s }, { seq: other.slice(50, 600) }), 4 / 550);
  assert.equal(Tree.difference({ seq: s }, { seq: s.slice(0, 300) + s.slice(309) }), 0); // a gap does not count
  assert.equal(Tree.difference({ seq: s, start: 0 }, { seq: 'N'.repeat(150) + other.slice(150), start: 0 }), 3 / 508);
  assert.equal(Tree.difference({ seq: s.slice(0, 300), start: 0 }, { seq: s.slice(250), start: 250 }), null);
  // A base is missing close to the end, which the reading frame does not show.
  const short = Calc.prepare([plain(s.slice(0, 630) + s.slice(631))]);
  assert.ok(Tree.difference(Calc.compared(short), Calc.compared(Calc.prepare([plain(s)]))) < 0.02);
  assert.equal(Calc.prepare([plain(s)]).place, Reference.barcode[0]);
  assert.equal(Calc.prepare([plain(s.slice(0, 300) + s.slice(301))]).place, null);
});

test('neighbour joining gives back a tree from its own distances, also with the root in the middle', () => {
  const paths = (tree, n) => { // distance over the branches between every two samples
    const d = Array.from({ length: n }, () => Array(n).fill(0));
    const walk = (x) => {
      if (!x.kids) return [[x.leaf, x.length]];
      const parts = x.kids.map(walk);
      parts.forEach((p, i) => parts.slice(i + 1).forEach((q) => p.forEach(([a, da]) => q.forEach(([b, db]) => { d[a][b] = d[b][a] = da + db; }))));
      return parts.flat().map(([a, da]) => [a, da + x.length]);
    };
    walk(tree);
    return d;
  };
  for (let n = 2; n < 14; n++) { // random trees
    let parts = Array.from({ length: n }, (_, leaf) => ({ leaf, length: 0.01 + Example.random() }));
    while (parts.length > 1) {
      const kids = [0, 1].map(() => parts.splice(Math.floor(Example.random() * parts.length), 1)[0]);
      parts.push({ kids, length: 0.01 + Example.random() });
    }
    const d = paths(parts[0], n), tree = Tree.build(d), found = paths(tree, n);
    d.forEach((row, i) => row.forEach((x, j) => assert.ok(Math.abs(x - found[i][j]) < 1e-9)));
    const deep = (x) => x.length + (x.kids ? Math.max(...x.kids.map(deep)) : 0);
    assert.ok(Math.abs(deep(tree.kids[0]) - deep(tree.kids[1])) < 1e-9);
  }
  assert.equal(Tree.newick(Tree.build([[0, 0.2], [0.2, 0]]), ['a b', 'c:(d)']), '(c_d_:0.100000,a_b:0.100000);\n');
  assert.doesNotThrow(() => Tree.build(Array.from({ length: 5 }, () => Array(5).fill(0)))); // all the same
});

test('samples without a number for every pair are left out', () => {
  assert.deepEqual(Tree.complete([[0, 1, null, 1], [1, 0, null, 1], [null, null, 0, 1], [1, 1, 1, 0]]), [[0, 1, 3], [2]]);
  assert.deepEqual(Tree.complete([[0, null], [null, 0]]), [[0], [1]]);
});

test('the example: the same species, a pseudogene and its working gene are close, the others are not', () => {
  const part = ([...i]) => { const r = Calc.prepare(i.map((k) => Calc.readAb1(files[k].name, files[k].bytes))); return Calc.compared(r); };
  const [beetle, copy, fly, cousin, moth] = [[0, 1], [2], [3], [6], [7]].map(part);
  const near = Tree.difference(beetle, cousin);
  assert.ok(near > 0.003 && near < 0.03, near);
  assert.ok(Tree.difference(copy, moth) < 0.02);
  assert.ok(Tree.difference(beetle, moth) > 0.1 && Tree.difference(beetle, fly) > 0.1);
});

test('every note and every error has a text', () => {
  const source = read('calc.js') + read('basecall.js');
  for (const [, k] of source.matchAll(/say\([^,]+, '(\w+)'/g)) assert.ok(`note_${k}` in TEXT.nl, k);
  for (const k of ['notabif', 'truncated', 'notrace', 'unreadable', 'nodna']) assert.ok(`err_${k}` in TEXT.nl, k);
});

// ---------- the same in every tool: keep these ----------

test('tables: separators, quotes and numbers', () => {
  assert.deepEqual(Kit.parseCsv('\uFEFFa;b\r\n"x;1";"say ""hi"""\r\n\r\n'), [['a', 'b'], ['x;1', 'say "hi"']]);
  assert.deepEqual(Kit.parseCsv('a,b\n1,\n'), [['a', 'b'], ['1', '']]);
  assert.deepEqual(['12,4', '1.234,5', '1,234.5', '1.234.567', '-0.5', '1e-3', 'A1', '', '1,2,3'].map(Kit.number), [12.4, 1234.5, 1234.5, 1234567, -0.5, 0.001, null, null, null]);
  assert.equal(Kit.toCsv([['a;b', 1.5, '=1+1', '-3', null]], 'nl'), `\uFEFF"a;b";1,5;'=1+1;-3;\r\n`);
  assert.ok(Kit.isNewer('1.10.0', '1.9.3') && !Kit.isNewer('1.0.0', '1.0.0') && !Kit.isNewer('0.9.9', '1.0.0'));
});

test('Dutch and English have the same texts, and every text that is used exists', () => {
  const gaps = (s) => [...JSON.stringify(s).matchAll(/\{(\w+)\}/g)].map((m) => m[1]).sort();
  for (const T of [TEXT, KIT_TEXT]) {
    assert.deepEqual(Object.keys(T.nl).sort(), Object.keys(T.en).sort());
    for (const k of Object.keys(T.nl)) {
      assert.deepEqual(gaps(T.nl[k]), gaps(T.en[k]), k);
      assert.equal(Array.isArray(T.nl[k]) && T.nl[k].length, Array.isArray(T.en[k]) && T.en[k].length, k);
    }
  }
  const source = read('index.html') + read('app.js') + read('kit.js');
  for (const [, k] of source.matchAll(/(?:data-t="|\bt\(')(\w+)["']/g)) if (!k.endsWith('_')) assert.ok(k in TEXT.nl || k in KIT_TEXT.nl, k);
});

test('every element that the code asks for is on the page', () => {
  const html = read('index.html');
  for (const [, id] of (read('app.js') + read('kit.js')).matchAll(/\$\('([\w-]+)'\)/g)) assert.ok(html.includes(`id="${id}"`), id);
});

test('the build is one file that loads nothing from elsewhere', () => {
  execFileSync(process.execPath, [`${__dirname}/build.js`]);
  const html = read(`dist/${TOOL.file}`);
  assert.match(html, /Content-Security-Policy" content="default-src 'none'/);
  assert.doesNotMatch(html, /<script[^>]+src=|<link[^>]+href="(?!data:)|@import/);
});
