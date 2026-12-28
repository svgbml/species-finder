'use strict';
// An invented run for the example button and the tests. The animals do not exist: their genes are made from the reference
// protein with random changes. Only file 4 is a published sequence, the human reference. No real sample is in here.
globalThis.Example = (() => {
  let seed = 11;
  const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  const any = (list) => list[Math.floor(random() * list.length)];
  const [LCO, HCO] = ['LCO1490', 'HCO2198'].map((n) => Reference.primers.find((p) => p[1] === n)[3]);

  /** 658 bases of a COI barcode that codes for a working protein. */
  function animal() {
    const codons = {}, aa = Reference.aminoAcids;
    for (const a of 'TCAG') for (const b of 'TCAG') for (const c of 'TCAG') (codons[Calc.translate(a + b + c, 0, true)] ??= []).push(a + b + c);
    const protein = [...Reference.protein.COI.slice(15, 236)].map((x) => {
      const near = [...aa].filter((y) => y !== x && Reference.blosum62[aa.indexOf(x)][aa.indexOf(y)] > 0);
      return near.length && random() < 0.25 ? any(near) : x;
    });
    return protein.map((x) => any([...codons[x], ...codons[x].filter((c) => /[AT]$/.test(c))])).join('').slice(2, 660);
  }

  /** Four dye channels: even peaks that get wider and lower towards the end, some noise and a dye blob at the start. */
  function traces(seq, second = '') {
    const out = [...'GATC'].map(() => new Float64Array(500 + seq.length * 13).map(() => random() * 12));
    const peak = (y, at, h, w) => { for (let x = Math.max(0, Math.floor(at - 5 * w)); x < Math.min(y.length, at + 5 * w); x++) y[x] += h * Math.exp(-0.5 * ((x - at) / w) ** 2); };
    [...seq].forEach((b, i) => {
      const at = 200 + i * 13 + random() * 2, h = (600 + random() * 800) * (1 - i / 1500), w = 3.2 + Math.max(0, i - 520) / 70;
      peak(out['GATC'.indexOf(b)], at, h, w);
      if (second[i]) peak(out['GATC'.indexOf(second[i])], at, h * 0.65, w);
    });
    peak(out[3], 260, 15000, 20);
    return out.map((y) => Int16Array.from(y));
  }

  function ab1(channels, well) {
    const text = (s) => new TextEncoder().encode(s), tags = new Map(), set = (name, num, type, esize, n, data) => tags.set(name + num, { name, num, type, esize, n, data });
    channels.forEach((y, i) => {
      const dv = new DataView(new ArrayBuffer(2 * y.length));
      y.forEach((v, k) => dv.setInt16(2 * k, v));
      set('DATA', 9 + i, 4, 2, y.length, new Uint8Array(dv.buffer));
    });
    set('FWO_', 1, 2, 1, 4, text('GATC'));
    set('TUBE', 1, 18, 1, well.length + 1, new Uint8Array([well.length, ...text(well)]));
    const head = new Uint8Array(128);
    head.set(text('ABIF\0etdir'));
    const bytes = Sanger.writeAbif(head, tags), file = Sanger.open(bytes);
    try { return Sanger.save(file, Sanger.basecall(file.traces, file.order)); } catch { return bytes; } // a failed reaction has no bases
  }

  function run(word = 'example') {
    seed = 11;
    const beetle = animal(), fly = animal(), moth = animal(), mite = animal(), end = Sanger.revcomp(HCO);
    const copy = moth.slice(0, 160) + 'TAA' + moth.slice(163, 330) + moth.slice(331, 451) + 'TAG' + moth.slice(454); // two stop codons and a lost base
    const person = Reference.human.COI.slice(...Reference.barcode);
    const noise = [1, 2, 3, 4].map(() => Int16Array.from({ length: 6000 }, () => random() * 60));
    // The same species as beetle, with another letter in the third place of some codons, so the protein stays the same.
    const cousin = () => [...beetle].map((b, i) => (i % 3 === 0 && random() < 0.06 ? { C: 'T', T: 'C' }[b] || b : b)).join('');
    return [
      ['1_LCO1490', traces(beetle + end), 'A1'],
      ['1_HCO2198', traces(Sanger.revcomp(LCO + beetle)), 'A2'],
      ['2_LCO1490', traces(copy + end), 'B1'],
      ['3_LCO1490', traces(fly + end, mite + end), 'C1'],
      ['4_LCO1490', traces(person + end), 'D1'],
      ['5_LCO1490', noise, 'E1'],
      ['6_LCO1490', traces(cousin() + end), 'F1'],
      ['7_LCO1490', traces(moth + end), 'G1'], // the working gene of number 2
    ].map(([name, y, well]) => ({ name: `${word}-${name}.ab1`, bytes: ab1(y, well) }));
  }
  return { random, animal, traces, ab1, run, LCO, HCO };
})();
