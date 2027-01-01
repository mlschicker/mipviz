const assert = require('node:assert/strict');
const hubo = require('../static/hubo.js');

const file = (...lines) => lines.join('\n') + '\n';
const terms = model => model.terms.map(t => [t.vars, t.c]);

// The example from the HUBO-TL specification.
const sample = hubo.parse(file(
    'HUBO 1', 'VAR_TYPE BIN', 'INDEX_BASE 0', 'N 10', 'M 5', 'OFFSET -3.25',
    'META source=radar_instance_07', 'META scale=1e3', '',
    '7           1.5', '7 9        -2.0', '1 3 5 8     0.25', '2 4         7',
    '2 4         1    # duplicate monomial'), 'radar.hubo');
assert.equal(sample.name, 'radar');
assert.equal(sample.n, 10);
assert.equal(sample.domain, 'bin');
assert.equal(sample.offset, -3.25);
assert.deepEqual(sample.meta, [['source', 'radar_instance_07'], ['scale', '1e3']]);
assert.deepEqual(terms(sample), [[[7], 1.5], [[7, 9], -2], [[1, 3, 5, 8], 0.25], [[2, 4], 8]]);
assert.equal(sample.warnings.length, 1);
assert.match(sample.warnings[0], /merged/);

// Layout written by HUES: metadata first, no INDEX_BASE, no OFFSET, CRLF.
const hues = hubo.parse('HUSO 1\r\nMETA problem=LABS\r\nVAR_TYPE SPIN\r\nN 3\r\nM 1\r\n0 2 2\r\n', 'labs_3.hubo');
assert.equal(hues.domain, 'spin');
assert.equal(hues.base, 0);
assert.equal(hues.offset, 0);
assert.deepEqual(terms(hues), [[[0, 2], 2]]);

// Index base: declared, or 1 when the indices only fit that way.
const based = lines => hubo.parse(file('HUBO 1', 'VAR_TYPE SPIN', 'N 3', ...lines));
assert.equal(based(['M 1', '1 3 1']).base, 1);
assert.deepEqual(terms(based(['M 1', '1 3 1'])), [[[0, 2], 1]]);
assert.equal(based(['M 1', '1 2 1']).base, 0);
assert.equal(based(['INDEX_BASE 1', 'M 1', '1 2 1']).base, 1);
assert.throws(() => based(['INDEX_BASE 0', 'M 1', '1 3 1']), /line 6: variable index 3 is outside 0…2/);
assert.throws(() => based(['INDEX_BASE 1', 'M 1', '0 1 1']), /outside 1…3/);
assert.throws(() => based(['M 1', '5 1']), /outside/);

// Repeated indices: x² = x, s² = 1.
const repeat = (type, line) => hubo.parse(file('HUBO 1', 'VAR_TYPE ' + type, 'N 4', 'M 1', 'OFFSET 1', line));
assert.deepEqual(terms(repeat('BIN', '1 1 2 2.0')), [[[1, 2], 2]]);
assert.deepEqual(terms(repeat('SPIN', '1 1 1 2 5.0')), [[[1, 2], 5]]);
assert.deepEqual(terms(repeat('SPIN', '0 0 1 1 2 3.0')), [[[2], 3]]);
const cancelled = repeat('SPIN', '1 1 2.0');
assert.deepEqual(terms(cancelled), []);
assert.equal(cancelled.offset, 3);
assert.match(cancelled.warnings[0], /s² = 1/);

// A wrong term count and cancelling monomials are reported, not fatal.
const loose = hubo.parse(file('HUBO 1', 'VAR_TYPE BIN', 'N 2', 'M 5', '0 1 1', '0 1 -1', '1 2e0'));
assert.deepEqual(terms(loose), [[[1], 2]]);
assert.equal(loose.warnings.length, 3);

for (const [text, error] of [
    ['', /empty/],
    ['VAR_TYPE BIN\nN 3\nM 0\n', /line 1: expected the header line/],
    ['HUBO 1\nVAR_TYPE BIN\nM 0\n', /missing N/],
    ['HUBO 1\nN 3\nM 0\n', /missing VAR_TYPE/],
    ['HUBO 1\nVAR_TYPE BIN\nVAR_TYPE SPIN\nN 3\nM 0\n', /line 3: duplicate VAR_TYPE/],
    ['HUBO 1\nVAR_TYPE TERNARY\nN 3\nM 0\n', /BIN or SPIN/],
    ['HUBO 1\nVAR_TYPE BIN\nN 0\nM 0\n', /N must be/],
    ['HUBO 1\nVAR_TYPE BIN\nN 3\nM 1\n1.5\n', /line 5: expected variable indices/],
    ['HUBO 1\nVAR_TYPE BIN\nN 3\nM 1\n0 1 abc\n', /finite number/],
    ['HUBO 1\nVAR_TYPE BIN\nN 3\nM 1\n0 x 1\n', /variable index/],
    ['HUBO 1\nVAR_TYPE BIN\nN 3\nM 1\n0 1 inf\n', /finite number/],
    ['HUBO 1\nVAR_TYPE BIN\nN 3\nM 0\nMETA broken\n', /META key=value/],
]) assert.throws(() => hubo.parse(text), error);

// Writing and reading back keeps the model.
const labs = hubo.labs(9);
const again = hubo.parse(hubo.write(labs), 'labs-9.hubo');
assert.deepEqual(terms(again), terms(labs));
assert.deepEqual([again.n, again.domain, again.base, again.offset, again.meta],
    [labs.n, labs.domain, labs.base, labs.offset, labs.meta]);
assert.deepEqual(again.warnings, []);

// LABS and both domain conversions agree with the definition on every point.
function labsEnergy(s) {
    let e = 0;
    for (let k = 1; k < s.length; k++) {
        let c = 0;
        for (let i = 0; i + k < s.length; i++) c += s[i] * s[i + k];
        e += c * c;
    }
    return e;
}
for (let n = 3; n <= 10; n++) {
    const spin = hubo.labs(n), binary = hubo.convert(spin), back = hubo.convert(binary);
    assert.equal(binary.domain, 'bin');
    assert.equal(back.domain, 'spin');
    for (let bits = 0; bits < 1 << n; bits++) {
        const x = Array.from({ length: n }, (_, i) => bits >> i & 1), s = x.map(b => 1 - 2 * b);
        const e = labsEnergy(s);
        assert.equal(hubo.evaluate(spin, s), e);
        assert.equal(hubo.evaluate(binary, x), e);
        assert.equal(hubo.evaluate(back, s), e);
    }
    assert.equal(back.terms.length, spin.terms.length);
}
const labs16 = hubo.labs(16);
assert.equal(labs16.terms.length, 308);
assert.equal(hubo.convert(labs16).terms.length, 938);
assert.deepEqual(hubo.degreeProfile(labs16.terms).map(d => [d.deg, d.count, d.min, d.max]), [[2, 56, 2, 2], [4, 252, 4, 4]]);
// Non-dyadic coefficients survive a round trip without leftover terms.
const tenth = hubo.parse(file('HUBO 1', 'VAR_TYPE BIN', 'N 5', 'M 2', '0 1 2 0.1', '2 3 4 -0.3'));
assert.equal(hubo.convert(hubo.convert(tenth)).terms.length, 2);
assert.equal(hubo.convert(hubo.labs(12), 100), null);

// Interaction: pairs sharing a term, with per-variable counts on the diagonal.
const small = hubo.parse(file('HUBO 1', 'VAR_TYPE BIN', 'N 6', 'M 4', '0 1 2 3', '1 2 -5', '4 2', '0 1 1'));
const inter = hubo.interaction(small.n, small.terms);
assert.deepEqual([...inter.diag.count], [2, 3, 2, 0, 1, 0]);
assert.equal(inter.pairs.I.length, 3);
const k01 = hubo.pairIndex(inter, 1, 0);
assert.deepEqual([inter.pairs.count[k01], inter.pairs.abs[k01], inter.pairs.sum[k01]], [2, 4, 4]);
const k12 = hubo.pairIndex(inter, 1, 2);
assert.deepEqual([inter.pairs.count[k12], inter.pairs.abs[k12], inter.pairs.sum[k12]], [2, 8, -2]);
assert.equal(hubo.pairIndex(inter, 0, 4), undefined);
assert.deepEqual(inter.pairs.max, { count: 2, abs: 8, sum: 4 });
assert.equal(hubo.interaction(small.n, small.terms, { pairs: 2 }).pairs, null);
assert.equal(hubo.interaction(small.n, small.terms, { work: 3 }).pairs, null);

// Components, largest first; variables without a term are kept apart.
const comps = hubo.components(small.n, small.terms);
assert.deepEqual(comps.list, [[0, 1, 2], [4]]);
assert.deepEqual(comps.unused, [3, 5]);
assert.deepEqual(hubo.variableOrder(6, 'natural', comps, inter), [0, 1, 2, 3, 4, 5]);
assert.deepEqual(hubo.variableOrder(6, 'components', comps, inter), [0, 1, 2, 4, 3, 5]);

// RCM recovers a narrow band from a scrambled grid and a scrambled chain.
function scrambled(n, edges) {
    let seed = 12345;
    const label = Array.from({ length: n }, (_, i) => i);
    for (let i = n - 1; i > 0; i--) {
        seed = (seed * 1103515245 + 12345) % 2147483648;
        const j = seed % (i + 1);
        [label[i], label[j]] = [label[j], label[i]];
    }
    const lines = edges.map(([a, b]) => label[a] + ' ' + label[b] + ' 1');
    return hubo.parse(file('HUBO 1', 'VAR_TYPE SPIN', 'N ' + n, 'M ' + lines.length, ...lines));
}
function band(model, mode) {
    const inter = hubo.interaction(model.n, model.terms), comps = hubo.components(model.n, model.terms);
    const order = hubo.variableOrder(model.n, mode, comps, inter);
    assert.deepEqual([...order].sort((a, b) => a - b), Array.from({ length: model.n }, (_, i) => i));
    const pos = [];
    order.forEach((v, p) => { pos[v] = p; });
    return hubo.bandwidth(inter, pos);
}
const grid = [];
for (let r = 0; r < 12; r++) {
    for (let c = 0; c < 8; c++) {
        if (c < 7) grid.push([r * 8 + c, r * 8 + c + 1]);
        if (r < 11) grid.push([r * 8 + c, r * 8 + c + 8]);
    }
}
const mesh = scrambled(96, grid);
assert.ok(band(mesh, 'natural') > 40);
assert.ok(band(mesh, 'rcm') <= 9);
const chain = scrambled(50, Array.from({ length: 49 }, (_, i) => [i, i + 1]));
assert.equal(band(chain, 'rcm'), 1);
// Two chains: each stays contiguous, the longer one first.
const two = hubo.parse(file('HUBO 1', 'VAR_TYPE BIN', 'N 7', 'M 4', '5 0 1', '0 3 1', '6 1 1', '1 2 1', '2 4 1'));
const twoInter = hubo.interaction(7, two.terms), twoComps = hubo.components(7, two.terms);
const twoOrder = hubo.variableOrder(7, 'rcm', twoComps, twoInter);
assert.deepEqual(twoOrder.slice(0, 4).sort(), [1, 2, 4, 6]);
assert.deepEqual(twoOrder.slice(4).sort(), [0, 3, 5]);

// Row orders: "shape" keeps translates of one index pattern together.
const rows = hubo.labs(6).terms.map(t => ({ ...t, p: t.vars, g: t.vars.slice(1).map((v, i) => v - t.vars[i]) }));
rows.sort(hubo.TERM_ORDERS.shape);
assert.deepEqual(rows.slice(0, 4).map(t => t.vars), [[0, 2], [1, 3], [2, 4], [3, 5]]);
rows.sort(hubo.TERM_ORDERS.lex);
assert.deepEqual(rows.slice(0, 3).map(t => t.vars), [[0, 2], [0, 4], [1, 3]]);

console.log('hubo tests passed');
