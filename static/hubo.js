// HUBO view. Reads HUBO-TL term lists (.hubo, the format written by HUES)
// and shows the polynomial as a term × variable incidence matrix next to a
// variable interaction matrix. A term list is a weighted hypergraph: every
// monomial is a hyperedge over the variables it contains.
const hubo = (() => {
    'use strict';

    // ── Format ─────────────────────────────────────────────────────────
    // A model is { name, n, domain: 'bin' | 'spin', base, offset, terms, meta,
    // warnings }. Each term is { vars, c } with sorted 0-based variables.
    const NUMBER = /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/;
    const EPS = 1e-12;

    function addTerm(map, vars, c) {
        const key = vars.join(',');
        const term = map.get(key);
        if (term) term.c += c;
        else map.set(key, { vars, c });
        return !!term;
    }

    function parse(text, fileName) {
        let lineNo = 0;
        const fail = reason => {
            throw new Error('Invalid HUBO file' + (lineNo ? ' at line ' + lineNo : '') + ': ' + reason);
        };
        const number = token => {
            const value = Number(token);
            if (!NUMBER.test(token) || !Number.isFinite(value)) fail('expected a finite number, found "' + token + '"');
            return value;
        };
        const header = {}, meta = [], warnings = [], raw = [];
        const set = (key, tokens, pattern, what) => {
            if (header[key] !== undefined) fail('duplicate ' + tokens[0]);
            if (tokens.length !== 2 || !pattern.test(tokens[1])) fail(tokens[0] + ' expects ' + what);
            header[key] = tokens[1];
        };
        let magic = false, lo = Infinity, hi = -1;
        for (const rawLine of text.split('\n')) {
            lineNo++;
            const hash = rawLine.indexOf('#');
            const line = (hash < 0 ? rawLine : rawLine.slice(0, hash)).trim();
            if (!line) continue;
            const tokens = line.split(/\s+/);
            if (!magic) {
                // HUES writes HUSO for spin models; the body is the same.
                if (tokens.length !== 2 || !/^HU[BS]O$/.test(tokens[0]) || tokens[1] !== '1') {
                    fail('expected the header line "HUBO 1"');
                }
                magic = true;
                continue;
            }
            switch (tokens[0]) {
                case 'HUBO': case 'HUSO': fail('duplicate ' + tokens[0]);
                case 'VAR_TYPE': set('type', tokens, /^(BIN|SPIN)$/, 'BIN or SPIN'); continue;
                case 'N': set('n', tokens, /^\d+$/, 'a positive integer'); continue;
                case 'M': set('m', tokens, /^\d+$/, 'a nonnegative integer'); continue;
                case 'INDEX_BASE': set('base', tokens, /^[01]$/, '0 or 1'); continue;
                case 'OFFSET':
                    if (header.offset !== undefined) fail('duplicate OFFSET');
                    if (tokens.length !== 2) fail('OFFSET expects one number');
                    header.offset = number(tokens[1]);
                    continue;
                case 'META': {
                    const match = /^META\s+([^\s=]+)=(\S*)$/.exec(line);
                    if (!match) fail('expected META key=value');
                    meta.push([match[1], match[2]]);
                    continue;
                }
            }
            if (tokens.length < 2) fail('expected variable indices followed by a coefficient');
            const c = number(tokens.pop());
            const vars = [];
            for (const token of tokens) {
                if (!/^\d+$/.test(token)) fail('expected a variable index, found "' + token + '"');
                const index = Number(token);
                lo = Math.min(lo, index);
                hi = Math.max(hi, index);
                vars.push(index);
            }
            raw.push({ vars, c, line: lineNo });
        }
        lineNo = 0;
        if (!magic) fail('the file is empty');
        for (const [key, label] of [['type', 'VAR_TYPE'], ['n', 'N'], ['m', 'M']]) {
            if (header[key] === undefined) fail('missing ' + label);
        }
        const n = Number(header.n), domain = header.type === 'BIN' ? 'bin' : 'spin';
        if (n < 1 || n > 10000000) fail('N must be between 1 and 10,000,000');
        // Without INDEX_BASE the default is 0. Like HUES, read the file as
        // 1-based when that is the only way its indices fit.
        const base = header.base !== undefined ? Number(header.base) : (lo >= 1 && hi === n ? 1 : 0);
        if (raw.length !== Number(header.m)) {
            warnings.push('The header declares M = ' + header.m + ', the file has ' + raw.length + ' term lines.');
        }

        const map = new Map();
        let offset = header.offset || 0, repeated = 0, merged = 0;
        for (const entry of raw) {
            const vars = entry.vars;
            for (let k = 0; k < vars.length; k++) {
                vars[k] -= base;
                if (vars[k] < 0 || vars[k] >= n) {
                    lineNo = entry.line;
                    fail('variable index ' + (vars[k] + base) + ' is outside ' + base + '…' + (n - 1 + base));
                }
            }
            vars.sort((a, b) => a - b);
            // Repeated indices: x² = x in the binary domain, s² = 1 for spins.
            let reduced = vars;
            for (let k = 1; k < vars.length; k++) {
                if (vars[k] !== vars[k - 1]) continue;
                reduced = [];
                for (let a = 0; a < vars.length;) {
                    let b = a;
                    while (b < vars.length && vars[b] === vars[a]) b++;
                    if (domain === 'bin' || (b - a) % 2) reduced.push(vars[a]);
                    a = b;
                }
                repeated++;
                break;
            }
            if (!reduced.length) offset += entry.c;
            else if (addTerm(map, reduced, entry.c)) merged++;
        }
        const terms = [];
        let zeros = 0;
        for (const term of map.values()) {
            if (Math.abs(term.c) <= EPS) zeros++;
            else terms.push(term);
        }
        const lines = k => k + (k === 1 ? ' term line' : ' term lines');
        if (repeated) {
            warnings.push(lines(repeated) + ' repeated a variable index and ' + (repeated === 1 ? 'was' : 'were') +
                ' reduced with ' + (domain === 'bin' ? 'x² = x.' : 's² = 1.'));
        }
        if (merged) warnings.push(lines(merged) + ' repeated an earlier monomial and ' + (merged === 1 ? 'was' : 'were') + ' merged into it.');
        if (zeros) warnings.push(zeros + (zeros === 1 ? ' monomial has' : ' monomials have') + ' a zero coefficient and ' + (zeros === 1 ? 'is' : 'are') + ' left out.');
        return finish({
            name: String(fileName || 'model').replace(/\.hubo$/i, ''),
            n, domain, base, offset, terms, meta, warnings,
        });
    }

    function finish(model) {
        for (const t of model.terms) t.deg = t.vars.length;
        return model;
    }

    function write(model) {
        const head = [
            'HUBO 1',
            ...model.meta.map(([key, value]) => 'META ' + key + '=' + value),
            'VAR_TYPE ' + (model.domain === 'bin' ? 'BIN' : 'SPIN'),
            'INDEX_BASE ' + model.base,
            'N ' + model.n,
            'M ' + model.terms.length,
            'OFFSET ' + model.offset,
        ];
        const body = model.terms.map(t => t.vars.map(v => v + model.base).join(' ') + ' ' + t.c);
        return head.concat(body).join('\n') + '\n';
    }

    // Low autocorrelation binary sequences: E(s) = Σ_k C_k², C_k = Σ_i s_i s_{i+k}.
    function labs(n) {
        const map = new Map();
        let offset = 0;
        for (let k = 1; k < n; k++) {
            offset += n - k;
            for (let i = 0; i + k < n; i++) {
                for (let j = i + 1; j + k < n; j++) {
                    // s² = 1, so the shared index cancels when j = i + k.
                    const vars = j === i + k ? [i, j + k] : [i, i + k, j, j + k].sort((a, b) => a - b);
                    addTerm(map, vars, 2);
                }
            }
        }
        return finish({
            name: 'labs-' + n, n, domain: 'spin', base: 1, offset, terms: [...map.values()],
            meta: [['problem', 'LABS']], warnings: [],
        });
    }

    // The same polynomial in the other domain, through s = 1 − 2x. Every
    // term of degree k expands into 2^k terms, so this can be too large.
    function convert(model, limit) {
        let work = 0, largest = 0;
        for (const t of model.terms) {
            if (t.deg > 24) return null;
            work += 2 ** t.deg;
            largest = Math.max(largest, Math.abs(t.c));
        }
        if (work > (limit || 4000000)) return null;
        const toBinary = model.domain === 'spin';
        const map = new Map();
        let offset = model.offset;
        for (const { vars, c } of model.terms) {
            const d = vars.length, scale = toBinary ? c : c / 2 ** d;
            for (let mask = 0; mask < 1 << d; mask++) {
                const sub = [];
                for (let b = 0; b < d; b++) if (mask >> b & 1) sub.push(vars[b]);
                const value = scale * (toBinary ? (-2) ** sub.length : sub.length % 2 ? -1 : 1);
                if (sub.length) addTerm(map, sub, value);
                else offset += value;
            }
        }
        const tolerance = EPS * Math.max(1, largest);
        return finish({
            name: model.name, n: model.n, domain: toBinary ? 'bin' : 'spin', base: model.base, offset,
            terms: [...map.values()].filter(t => Math.abs(t.c) > tolerance), meta: model.meta, warnings: [],
        });
    }

    function evaluate(model, value) {
        let e = model.offset;
        for (const t of model.terms) {
            let p = t.c;
            for (const v of t.vars) p *= value[v];
            e += p;
        }
        return e;
    }

    // ── Analysis ───────────────────────────────────────────────────────
    function binomial(n, k) {
        let b = 1;
        for (let i = 1; i <= k; i++) b = b * (n - k + i) / i;
        return b;
    }

    function degreeProfile(terms) {
        const byDeg = new Map();
        for (const t of terms) {
            let d = byDeg.get(t.deg);
            if (!d) byDeg.set(t.deg, d = { deg: t.deg, count: 0, min: Infinity, max: -Infinity });
            d.count++;
            d.min = Math.min(d.min, t.c);
            d.max = Math.max(d.max, t.c);
        }
        return [...byDeg.values()].sort((a, b) => a.deg - b.deg);
    }

    // Connected components of the hypergraph, largest first. Variables
    // that occur in no term are listed separately.
    function components(n, terms) {
        const parent = new Int32Array(n).map((_, i) => i);
        const used = new Uint8Array(n);
        const find = v => {
            while (parent[v] !== v) v = parent[v] = parent[parent[v]];
            return v;
        };
        for (const t of terms) {
            const root = find(t.vars[0]);
            used[t.vars[0]] = 1;
            for (let k = 1; k < t.vars.length; k++) {
                used[t.vars[k]] = 1;
                parent[find(t.vars[k])] = root;
            }
        }
        const byRoot = new Map(), unused = [];
        for (let v = 0; v < n; v++) {
            if (!used[v]) { unused.push(v); continue; }
            const root = find(v);
            if (!byRoot.has(root)) byRoot.set(root, []);
            byRoot.get(root).push(v);
        }
        const list = [...byRoot.values()].sort((a, b) => b.length - a.length || a[0] - b[0]);
        return { list, unused };
    }

    // Cell (i, j) aggregates the terms containing both variables, so the
    // diagonal counts the terms a variable appears in. Pairs are stored
    // sparsely and skipped altogether when there would be too many.
    function interaction(n, terms, limits) {
        const workLimit = limits?.work ?? 30000000, pairLimit = limits?.pairs ?? 3000000;
        const diag = { count: new Float64Array(n), abs: new Float64Array(n), sum: new Float64Array(n) };
        let work = 0, maxDiag = 0;
        for (const t of terms) {
            work += t.deg * (t.deg - 1) / 2;
            for (const v of t.vars) {
                maxDiag = Math.max(maxDiag, ++diag.count[v]);
                diag.abs[v] += Math.abs(t.c);
                diag.sum[v] += t.c;
            }
        }
        const result = { n, diag, maxDiag, pairs: null };
        if (work > workLimit) return result;
        const index = new Map(), I = [], J = [], count = [], abs = [], sum = [];
        for (const t of terms) {
            const v = t.vars;
            for (let a = 0; a < v.length; a++) {
                for (let b = a + 1; b < v.length; b++) {
                    const key = v[a] * n + v[b];
                    let k = index.get(key);
                    if (k === undefined) {
                        if (I.length >= pairLimit) return result;
                        index.set(key, k = I.length);
                        I.push(v[a]); J.push(v[b]); count.push(0); abs.push(0); sum.push(0);
                    }
                    count[k]++;
                    abs[k] += Math.abs(t.c);
                    sum[k] += t.c;
                }
            }
        }
        const max = { count: 0, abs: 0, sum: 0 };
        for (let k = 0; k < I.length; k++) {
            max.count = Math.max(max.count, count[k]);
            max.abs = Math.max(max.abs, abs[k]);
            max.sum = Math.max(max.sum, Math.abs(sum[k]));
        }
        result.pairs = { index, I, J, count, abs, sum, max };
        return result;
    }

    const pairIndex = (inter, i, j) => inter.pairs.index.get(i < j ? i * inter.n + j : j * inter.n + i);

    function adjacency(inter) {
        const { n } = inter, { I, J } = inter.pairs;
        const start = new Int32Array(n + 1);
        for (let k = 0; k < I.length; k++) { start[I[k] + 1]++; start[J[k] + 1]++; }
        for (let v = 0; v < n; v++) start[v + 1] += start[v];
        const fill = start.slice(0, n), adj = new Int32Array(2 * I.length);
        for (let k = 0; k < I.length; k++) { adj[fill[I[k]]++] = J[k]; adj[fill[J[k]]++] = I[k]; }
        return { start, adj };
    }

    // Reverse Cuthill–McKee inside one component, started from a
    // pseudo-peripheral variable.
    function rcmComponent(vars, graph, level) {
        const { start, adj } = graph;
        const degree = v => start[v + 1] - start[v];
        const bfs = root => {
            const seen = [root];
            level[root] = 0;
            for (let head = 0; head < seen.length; head++) {
                const v = seen[head], next = [];
                for (let e = start[v]; e < start[v + 1]; e++) if (level[adj[e]] < 0) { level[adj[e]] = level[v] + 1; next.push(adj[e]); }
                next.sort((a, b) => degree(a) - degree(b) || a - b);
                for (const w of next) seen.push(w);
            }
            return seen;
        };
        const reset = seen => { for (const v of seen) level[v] = -1; };
        let root = vars[0];
        for (const v of vars) if (degree(v) < degree(root)) root = v;
        let depth = -1;
        for (let round = 0; round < 5; round++) {
            const seen = bfs(root), far = level[seen[seen.length - 1]];
            let next = seen[seen.length - 1];
            for (const v of seen) if (level[v] === far && degree(v) < degree(next)) next = v;
            reset(seen);
            if (far <= depth) break;
            depth = far;
            root = next;
        }
        const seen = bfs(root);
        reset(seen);
        return seen.reverse();
    }

    // order[position] = variable. Unused variables always come last.
    function variableOrder(n, mode, comps, inter) {
        if (mode === 'natural') return Array.from({ length: n }, (_, i) => i);
        const order = [];
        if (mode === 'rcm' && inter.pairs) {
            const graph = adjacency(inter), level = new Int32Array(n).fill(-1);
            for (const vars of comps.list) for (const v of rcmComponent(vars, graph, level)) order.push(v);
        } else {
            for (const vars of comps.list) for (const v of vars) order.push(v);
        }
        for (const v of comps.unused) order.push(v);
        return order;
    }

    function bandwidth(inter, pos) {
        let band = 0;
        const { I, J } = inter.pairs;
        for (let k = 0; k < I.length; k++) band = Math.max(band, Math.abs(pos[I[k]] - pos[J[k]]));
        return band;
    }

    function lex(a, b) {
        for (let i = 0; i < a.length && i < b.length; i++) if (a[i] !== b[i]) return a[i] - b[i];
        return a.length - b.length;
    }

    // Row orders inside a degree; p holds a term's column positions and g
    // the gaps between them.
    const TERM_ORDERS = {
        // Translates of one index pattern end up on consecutive rows.
        shape: (a, b) => a.deg - b.deg || lex(a.g, b.g) || a.p[0] - b.p[0],
        lex: (a, b) => a.deg - b.deg || lex(a.p, b.p),
        coef: (a, b) => a.deg - b.deg || Math.abs(b.c) - Math.abs(a.c) || b.c - a.c || lex(a.p, b.p),
    };

    const api = {
        parse, write, labs, convert, evaluate, degreeProfile, components, interaction, pairIndex,
        variableOrder, bandwidth, TERM_ORDERS,
    };
    if (typeof document === 'undefined') return api;

    // ── View state ─────────────────────────────────────────────────────
    const $ = id => document.getElementById(id);
    const section = $('hubo-section');
    if (!section) return api;
    const inc = $('hubo-inc'), mat = $('hubo-mat');
    const tip = document.createElement('div');
    tip.id = 'hubo-tip';
    document.body.appendChild(tip);

    const POS = [74, 182, 238], NEG = [242, 138, 83];   // as in the quadratic objective view
    const rgb = c => 'rgb(' + c.join(',') + ')';
    const MONO = '"JetBrains Mono", Menlo, monospace';
    const MAX_ROW_H = 24, LABEL_H = 12, BAR_W = 22, PAD = 34, EXACT_PX = 4;

    const state = {
        varOrder: 'natural', termOrder: 'shape', measure: 'count',
        degrees: new Set(),
        hover: null,        // { kind: 'term', term } | { kind: 'pair', i, j }
        pin: null,          // { i, j }
        rowH: 1, scroll: 0,              // incidence zoom
        span: 1, top: 0, left: 0,        // interaction zoom
    };
    let models = {}, model = null, profile, comps, active, inter, order, pos, rows, groups, degMax, band;
    let version = 0, frame = 0, incKey = '', miniKey = '', matKey = '';
    const incLayer = document.createElement('canvas'), miniLayer = document.createElement('canvas');
    const matLayer = document.createElement('canvas'), scratch = document.createElement('canvas');

    const escapeHtml = s => String(s).replace(/[&<>"']/g, ch => '&#' + ch.charCodeAt(0) + ';');
    const sym = () => model.domain === 'spin' ? 's' : 'x';
    const name = v => sym() + (v + model.base);
    const int = x => x.toLocaleString('en-US');
    function fmt(x) {
        const a = Math.abs(x);
        const text = Number.isInteger(x) && a < 1e15 ? int(a)
            : a >= 1e6 || a < 1e-3 ? a.toExponential(3).replace(/\.?0+e/, 'e').replace('e+', 'e')
            : String(Number(a.toPrecision(5)));
        return (x < 0 ? '−' : '') + text;
    }
    // Three significant digits, for table cells with little room.
    function brief(x) {
        const a = Math.abs(x);
        const text = !a ? '0' : a >= 1e5 || a < 1e-2 ? a.toExponential(1).replace('.0e', 'e').replace('e+', 'e')
            : String(Number(a.toPrecision(3)));
        return (x < 0 ? '−' : '') + text;
    }
    function monomial(t, limit) {
        if (t.vars.length <= limit) return t.vars.map(name).join(' ');
        return t.vars.slice(0, limit - 1).map(name).join(' ') + ' … +' + (t.vars.length - limit + 1);
    }
    const contains = (t, p) => t.vars.includes(p.i) && t.vars.includes(p.j);
    const samePair = (a, b) => a && b && ((a.i === b.i && a.j === b.j) || (a.i === b.j && a.j === b.i));
    const dprNow = () => window.devicePixelRatio || 1;

    // ── Rebuild ────────────────────────────────────────────────────────
    function setModel(next) {
        model = next;
        profile = degreeProfile(model.terms);
        state.degrees = new Set(profile.map(d => d.deg));
        state.pin = state.hover = null;
        state.span = model.n;
        state.top = state.left = 0;
        rebuild(true);
    }

    function rebuild(refit) {
        const n = model.n;
        active = model.terms.filter(t => state.degrees.has(t.deg));
        inter = interaction(n, active);
        comps = components(n, active);
        if (state.varOrder === 'rcm' && !inter.pairs) state.varOrder = 'components';
        order = variableOrder(n, state.varOrder, comps, inter);
        pos = new Int32Array(n);
        order.forEach((v, p) => { pos[v] = p; });
        band = inter.pairs ? bandwidth(inter, pos) : null;
        // Shading and bars are relative to the largest |c| of the same
        // degree: magnitudes are not comparable across degrees.
        degMax = new Map();
        for (const t of active) {
            degMax.set(t.deg, Math.max(degMax.get(t.deg) || 0, Math.abs(t.c)));
            t.p = state.varOrder === 'natural' ? t.vars : t.vars.map(v => pos[v]).sort((a, b) => a - b);
            t.g = t.p.slice(1).map((p, k) => p - t.p[k]);
        }
        const pin = state.pin;
        if (pin && !(pin.i === pin.j ? inter.diag.count[pin.i] : inter.pairs && pairIndex(inter, pin.i, pin.j) !== undefined)) {
            state.pin = null;
        }
        rows = (state.pin ? active.filter(t => contains(t, state.pin)) : active.slice()).sort(TERM_ORDERS[state.termOrder]);
        groups = [];
        rows.forEach((t, r) => {
            const last = groups[groups.length - 1];
            if (last && last.deg === t.deg) last.end = r + 1;
            else groups.push({ deg: t.deg, start: r, end: r + 1 });
        });
        version++;
        if (refit) overview();
        else clampScroll();
        renderSide();
        schedule();
    }

    // ── Incidence view ─────────────────────────────────────────────────
    function incGeom() {
        const W = inc.clientWidth, H = inc.clientHeight;
        const gutter = W < 430 ? 92 : 128, head = 24, coefW = 66, miniW = 30;
        const gridW = Math.max(40, W - gutter - coefW - miniW - 20);
        const gridH = Math.max(40, H - head - 4);
        return {
            W, H, head, gridX: gutter, gridY: head, gridW, gridH,
            coefX: gutter + gridW + 8, miniX: W - miniW - 1, miniW, colW: gridW / model.n,
        };
    }

    const minRowH = g => Math.min(MAX_ROW_H, g.gridH / Math.max(1, rows.length));
    const totalH = () => rows.length * state.rowH;

    function clampScroll() {
        const g = incGeom();
        state.rowH = Math.min(MAX_ROW_H, Math.max(minRowH(g), state.rowH));
        state.scroll = Math.max(0, Math.min(state.scroll, totalH() - g.gridH));
    }

    function fit() {
        state.rowH = minRowH(incGeom());
        state.scroll = 0;
    }

    // Opening zoom: rows stay tall enough to read the pattern, and the
    // minimap carries the overview when they no longer fit.
    function overview() {
        state.rowH = Math.max(minRowH(incGeom()), 3);
        state.scroll = 0;
    }

    function zoomRows(factor, anchor) {
        const g = incGeom();
        if (anchor === undefined) anchor = g.gridH / 2;
        const row = (state.scroll + anchor) / state.rowH;
        state.rowH = Math.min(MAX_ROW_H, Math.max(minRowH(g), state.rowH * factor));
        state.scroll = row * state.rowH - anchor;
        clampScroll();
        schedule();
    }

    function prep(canvas, w, h) {
        const dpr = dprNow();
        const pw = Math.round(w * dpr), ph = Math.round(h * dpr);
        if (canvas.width !== pw || canvas.height !== ph) { canvas.width = pw; canvas.height = ph; }
        const ctx = canvas.getContext('2d');
        ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
        ctx.globalAlpha = 1;
        return ctx;
    }

    function colors() {
        const css = getComputedStyle(document.documentElement);
        const v = k => css.getPropertyValue(k).trim();
        return {
            bg: v('--bg'), border: v('--border'), text: v('--text'), sec: v('--text-secondary'),
            muted: v('--text-muted'), accent: v('--accent'),
            light: document.documentElement.classList.contains('light'),
        };
    }

    // The pair whose terms are emphasised in the incidence view.
    function focusPair() {
        const h = state.hover;
        if (!h || h.kind !== 'pair' || samePair(h, state.pin)) return null;
        return h;
    }

    const shade = t => 0.3 + 0.7 * Math.abs(t.c) / degMax.get(t.deg);

    // Rows thinner than a device pixel: paint the strongest term per pixel
    // into a w × h image instead of drawing every row. Returns the widest
    // coefficient bar per pixel row.
    function rasterRows(canvas, w, h, rowPx, scrollPx, focus) {
        const n = model.n, cols = Math.min(n, w);
        const posBuf = new Float32Array(cols * h), negBuf = new Float32Array(cols * h);
        const bars = new Float32Array(h);
        const r0 = Math.max(0, Math.floor(scrollPx / rowPx));
        const r1 = Math.min(rows.length, Math.ceil((scrollPx + h) / rowPx));
        for (let r = r0; r < r1; r++) {
            const t = rows[r], y = Math.floor(r * rowPx - scrollPx);
            if (y < 0 || y >= h) continue;
            const dim = focus && !contains(t, focus) ? 0.13 : 1, a = shade(t) * dim;
            const buf = t.c < 0 ? negBuf : posBuf, base = y * cols;
            for (const p of t.p) {
                const k = base + (cols === n ? p : Math.floor(p * cols / n));
                if (a > buf[k]) buf[k] = a;
            }
            const bar = Math.abs(t.c) / degMax.get(t.deg) * dim * (t.c < 0 ? -1 : 1);
            if (Math.abs(bar) > Math.abs(bars[y])) bars[y] = bar;
        }
        canvas.width = w;
        canvas.height = h;
        const image = new ImageData(w, h), data = image.data;
        const gap = w / n >= 7 * dprNow();
        for (let x = 0; x < w; x++) {
            const col = cols === n ? Math.floor(x * n / w) : x;
            if (gap && Math.floor((x + 1) * n / w) !== col) continue;
            for (let y = 0; y < h; y++) {
                const a = posBuf[y * cols + col], b = negBuf[y * cols + col];
                if (!a && !b) continue;
                const c = a >= b ? POS : NEG, k = 4 * (y * w + x);
                data[k] = c[0]; data[k + 1] = c[1]; data[k + 2] = c[2];
                data[k + 3] = Math.round(255 * Math.max(a, b));
            }
        }
        canvas.getContext('2d').putImageData(image, 0, 0);
        return bars;
    }

    function paintIncidence(g, c) {
        const ctx = prep(incLayer, g.W, g.H), n = model.n, rh = state.rowH, dpr = dprNow();
        const snap = v => Math.round(v * dpr) / dpr;
        const bodyH = Math.min(g.gridH, totalH());
        ctx.clearRect(0, 0, g.W, g.H);
        ctx.textBaseline = 'middle';
        ctx.font = '10.5px ' + MONO;
        if (!rows.length) {
            ctx.fillStyle = c.muted;
            ctx.textAlign = 'center';
            ctx.fillText('No terms for the selected degrees', g.W / 2, g.H / 2);
            return;
        }
        ctx.fillStyle = c.bg;
        ctx.fillRect(g.gridX, g.gridY, g.gridW, bodyH);
        ctx.save();
        ctx.beginPath();
        ctx.rect(0, g.gridY, g.miniX - 6, bodyH);
        ctx.clip();

        // Degree groups.
        groups.forEach((grp, k) => {
            const y0 = g.gridY + grp.start * rh - state.scroll, y1 = g.gridY + grp.end * rh - state.scroll;
            if (y1 < g.gridY || y0 > g.gridY + g.gridH) return;
            if (k % 2) {
                ctx.fillStyle = c.text;
                ctx.globalAlpha = 0.04;
                ctx.fillRect(g.gridX, y0, g.gridW, y1 - y0);
                ctx.globalAlpha = 1;
            }
            if (rh >= LABEL_H) return;
            const top = Math.max(y0, g.gridY), room = Math.min(y1, g.gridY + g.gridH) - top;
            ctx.fillStyle = c.muted;
            ctx.fillRect(g.gridX - 4, y0 + 1, 2, Math.max(1, y1 - y0 - 2));
            if (room < 13) return;
            ctx.textAlign = 'right';
            ctx.fillStyle = c.sec;
            ctx.fillText('degree ' + grp.deg, g.gridX - 12, top + 8);
            if (room < 28) return;
            ctx.fillStyle = c.muted;
            const count = grp.end - grp.start;
            ctx.fillText(int(count) + (count === 1 ? ' term' : ' terms'), g.gridX - 12, top + 22);
        });

        // Column guides.
        const guide = g.colW >= 7 ? 1 : g.colW >= 1.4 ? 5 : 0;
        if (guide) {
            ctx.strokeStyle = c.text;
            ctx.globalAlpha = 0.07;
            ctx.lineWidth = 1;
            ctx.beginPath();
            for (let p = guide; p < n; p += guide) {
                const x = Math.round(g.gridX + p * g.colW) - 0.5;
                ctx.moveTo(x, g.gridY);
                ctx.lineTo(x, g.gridY + bodyH);
            }
            ctx.stroke();
            ctx.globalAlpha = 1;
        }

        const focus = focusPair();
        if (rh * dpr < 1) {
            const w = Math.round(g.gridW * dpr), h = Math.round(bodyH * dpr);
            const bars = rasterRows(scratch, w, h, rh * dpr, state.scroll * dpr, focus);
            ctx.drawImage(scratch, g.gridX, g.gridY, g.gridW, bodyH);
            for (let y = 0; y < h; y++) {
                if (!bars[y]) continue;
                ctx.fillStyle = rgb(bars[y] < 0 ? NEG : POS);
                ctx.fillRect(g.coefX, g.gridY + y / dpr, Math.max(1, BAR_W * Math.abs(bars[y])), 1 / dpr);
            }
        } else {
            const r0 = Math.max(0, Math.floor(state.scroll / rh));
            const r1 = Math.min(rows.length, Math.ceil((state.scroll + g.gridH) / rh));
            const gapX = g.colW >= 7 ? 1 : 0, gapY = rh >= 5 ? 1 : 0;
            const chars = Math.floor((g.gridX - 14) / 6.4);
            for (let r = r0; r < r1; r++) {
                const t = rows[r], y = snap(g.gridY + r * rh - state.scroll);
                const h = Math.max(1 / dpr, snap(g.gridY + (r + 1) * rh - state.scroll) - y - gapY);
                const dim = focus && !contains(t, focus) ? 0.13 : 1;
                ctx.fillStyle = rgb(t.c < 0 ? NEG : POS);
                ctx.globalAlpha = shade(t) * dim;
                for (const p of t.p) {
                    const x = snap(g.gridX + p * g.colW);
                    ctx.fillRect(x, y, Math.max(1 / dpr, snap(g.gridX + (p + 1) * g.colW) - x - gapX), h);
                }
                ctx.globalAlpha = dim;
                ctx.fillRect(g.coefX, y, Math.max(1, BAR_W * Math.abs(t.c) / degMax.get(t.deg)), h);
                if (rh >= LABEL_H) {
                    let label = monomial(t, 12);
                    for (let keep = 11; label.length > chars && keep > 1; keep--) label = monomial(t, keep);
                    ctx.fillStyle = c.sec;
                    ctx.textAlign = 'right';
                    ctx.fillText(label, g.gridX - 8, y + rh / 2);
                    ctx.textAlign = 'left';
                    ctx.fillStyle = c.text;
                    ctx.fillText(fmt(t.c), g.coefX + BAR_W + 6, y + rh / 2, g.miniX - g.coefX - BAR_W - 14);
                }
            }
        }
        ctx.restore();
    }

    function drawIncidence() {
        const g = incGeom();
        if (!g.W) return;
        const c = colors(), n = model.n, rh = state.rowH, dpr = dprNow();
        const focus = focusPair();
        const key = [version, rh, state.scroll, g.W, g.H, dpr, c.light, focus ? focus.i + ',' + focus.j : ''].join('/');
        if (key !== incKey) {
            incKey = key;
            paintIncidence(g, c);
        }
        const ctx = prep(inc, g.W, g.H);
        ctx.clearRect(0, 0, g.W, g.H);
        ctx.drawImage(incLayer, 0, 0, g.W, g.H);
        if (!rows.length) return;
        const bodyH = Math.min(g.gridH, totalH());
        const hovered = state.hover && state.hover.kind === 'term' ? state.hover.term : null;

        // Header: variable labels.
        ctx.textBaseline = 'middle';
        ctx.font = '10.5px ' + MONO;
        ctx.fillStyle = c.muted;
        ctx.textAlign = 'right';
        ctx.fillText('term', g.gridX - 8, g.head / 2);
        ctx.textAlign = 'left';
        ctx.fillText('coeff', g.coefX, g.head / 2);
        ctx.textAlign = 'center';
        if (hovered) {
            ctx.fillStyle = c.text;
            let last = -Infinity;
            for (const p of hovered.p) {
                const x = g.gridX + (p + 0.5) * g.colW;
                if (x - last < String(order[p] + model.base).length * 7 + 4) continue;
                ctx.fillText(order[p] + model.base, x, g.head / 2);
                last = x;
            }
        } else {
            const every = Math.max(1, Math.ceil((String(n).length * 7 + 6) / g.colW));
            ctx.fillStyle = c.sec;
            for (let p = every - 1; p < n; p += every) {
                const label = String(order[p] + model.base), x = g.gridX + (p + 0.5) * g.colW;
                if (x + label.length * 3.5 > g.coefX - 4) break;
                ctx.fillText(label, x, g.head / 2);
            }
        }

        // Hovered term: its row and its variables' columns.
        if (hovered) {
            const r = rows.indexOf(hovered);
            if (r >= 0) {
                const y = g.gridY + r * rh - state.scroll;
                ctx.save();
                ctx.beginPath();
                ctx.rect(0, g.gridY, g.miniX - 6, bodyH);
                ctx.clip();
                ctx.fillStyle = c.text;
                ctx.globalAlpha = 0.07;
                if (hovered.p.length <= 64) {
                    for (const p of hovered.p) ctx.fillRect(g.gridX + p * g.colW, g.gridY, Math.max(1, g.colW), bodyH);
                }
                ctx.globalAlpha = rh < 3 ? 0.55 : 0.12;
                ctx.fillRect(0, y, g.miniX - 6, Math.max(1, rh));
                ctx.restore();
            }
        }

        // Minimap, once the rows no longer fit.
        if (totalH() <= g.gridH + 1) return;
        const mKey = [version, c.light, g.miniW, g.gridH, dpr].join('/');
        if (mKey !== miniKey) {
            miniKey = mKey;
            const h = Math.round(g.gridH * dpr);
            rasterRows(miniLayer, Math.round(g.miniW * dpr), h, h / rows.length, 0, null);
        }
        ctx.fillStyle = c.bg;
        ctx.fillRect(g.miniX, g.gridY, g.miniW, g.gridH);
        ctx.globalAlpha = focus ? 0.3 : 0.85;
        ctx.drawImage(miniLayer, g.miniX, g.gridY, g.miniW, g.gridH);
        ctx.globalAlpha = 1;
        if (focus) {
            // Mark where the hovered pair's terms sit in the full list.
            ctx.fillStyle = c.text;
            const h = g.gridH / rows.length;
            rows.forEach((t, r) => { if (contains(t, focus)) ctx.fillRect(g.miniX, g.gridY + r * h, g.miniW, Math.max(1.5, h)); });
        }
        const scale = g.gridH / totalH();
        const vy = g.gridY + state.scroll * scale, vh = Math.max(4, g.gridH * scale);
        ctx.fillStyle = 'rgba(37, 99, 235, 0.14)';
        ctx.fillRect(g.miniX, vy, g.miniW, vh);
        ctx.strokeStyle = c.accent;
        ctx.lineWidth = 1.5;
        ctx.strokeRect(g.miniX + 0.75, vy + 0.75, g.miniW - 1.5, vh - 1.5);
    }

    // ── Interaction view ───────────────────────────────────────────────
    function matGeom() {
        const S = mat.clientWidth, size = Math.max(40, S - PAD - 4);
        const step = size / state.span;
        return { S, size, step, exact: step * dprNow() >= EXACT_PX };
    }

    function zoomMatrix(span, p, q) {
        const n = model.n;
        if (p === undefined) { p = state.top + state.span / 2; q = state.left + state.span / 2; }
        state.span = Math.max(Math.min(n, 2), Math.min(n, Math.round(span)));
        state.top = Math.max(0, Math.min(n - state.span, Math.round(p - state.span / 2)));
        state.left = Math.max(0, Math.min(n - state.span, Math.round(q - state.span / 2)));
        schedule();
    }

    function paintMatrix(geom, c) {
        const { S, size, step, exact } = geom;
        const ctx = prep(matLayer, S, S), n = model.n, dpr = dprNow();
        const snap = v => Math.round(v * dpr) / dpr;
        const { span, top, left } = state;
        ctx.clearRect(0, 0, S, S);
        ctx.fillStyle = c.bg;
        ctx.fillRect(PAD, PAD, size, size);
        ctx.font = '10.5px ' + MONO;
        ctx.textBaseline = 'middle';
        if (!inter.pairs) {
            ctx.fillStyle = c.muted;
            ctx.textAlign = 'center';
            ctx.fillText('Too many interacting pairs to draw.', PAD + size / 2, PAD + size / 2 - 8);
            ctx.fillText('Untick high degrees to reduce them.', PAD + size / 2, PAD + size / 2 + 8);
            return;
        }

        const digits = String(n - 1 + model.base).length;
        const every = Math.max(1, Math.ceil((digits * 7 + 8) / step));
        ctx.fillStyle = c.sec;
        for (let k = every - 1; k < span; k += every) {
            const mid = PAD + (k + 0.5) * step;
            ctx.textAlign = 'right';
            ctx.fillText(order[top + k] + model.base, PAD - 6, mid);
            ctx.textAlign = 'center';
            ctx.fillText(order[left + k] + model.base, mid, PAD - 13);
        }

        const values = inter.pairs[state.measure], max = inter.pairs.max[state.measure] || 1;
        if (exact) {
            const gap = step >= 8 ? 1 : 0;
            ctx.textAlign = 'center';
            for (let a = 0; a < span; a++) {
                for (let b = 0; b < span; b++) {
                    const i = order[top + a], j = order[left + b];
                    let value, intensity;
                    if (i === j) {
                        value = inter.diag.count[i];
                        if (!value) continue;
                        intensity = value / inter.maxDiag;
                        ctx.fillStyle = c.text;
                        ctx.globalAlpha = 0.08 + 0.3 * intensity;
                    } else {
                        const k = pairIndex(inter, i, j);
                        if (k === undefined) continue;
                        value = values[k];
                        intensity = Math.abs(value) / max;
                        ctx.fillStyle = rgb(value < 0 ? NEG : POS);
                        ctx.globalAlpha = 0.12 + 0.88 * intensity;
                    }
                    const x = snap(PAD + b * step), y = snap(PAD + a * step);
                    ctx.fillRect(x, y, Math.max(1 / dpr, snap(PAD + (b + 1) * step) - x - gap),
                        Math.max(1 / dpr, snap(PAD + (a + 1) * step) - y - gap));
                    ctx.globalAlpha = 1;
                    if (step >= 26) {
                        ctx.fillStyle = i === j ? c.sec : c.light || intensity > 0.6 ? '#101723' : '#f5f8ff';
                        ctx.fillText(fmt(value), x + step / 2, y + step / 2 + 0.5, step - 5);
                    }
                }
            }
        } else {
            // More variables than pixels: each bin shows its strongest pair.
            const bins = Math.max(1, Math.min(span, Math.floor(size * dpr / 2)));
            const buf = new Float64Array(bins * bins);
            const { I, J } = inter.pairs;
            const put = (p, q, v) => {
                if (p < top || q < left || p >= top + span || q >= left + span) return;
                const k = Math.floor((p - top) * bins / span) * bins + Math.floor((q - left) * bins / span);
                if (Math.abs(v) >= Math.abs(buf[k])) buf[k] = v || 1e-300;
            };
            for (let k = 0; k < I.length; k++) {
                const p = pos[I[k]], q = pos[J[k]];
                put(p, q, values[k]);
                put(q, p, values[k]);
            }
            scratch.width = scratch.height = bins;
            const image = new ImageData(bins, bins), data = image.data;
            for (let k = 0; k < buf.length; k++) {
                if (!buf[k]) continue;
                const col = buf[k] < 0 ? NEG : POS;
                data[4 * k] = col[0]; data[4 * k + 1] = col[1]; data[4 * k + 2] = col[2];
                data[4 * k + 3] = Math.round(255 * (0.12 + 0.88 * Math.min(1, Math.abs(buf[k]) / max)));
            }
            scratch.getContext('2d').putImageData(image, 0, 0);
            ctx.imageSmoothingEnabled = false;
            ctx.drawImage(scratch, PAD, PAD, size, size);
        }

        // Component borders once variables are grouped by component.
        if (state.varOrder !== 'natural' && comps.list.length > 1 && comps.list.length <= 400) {
            ctx.strokeStyle = c.text;
            ctx.globalAlpha = 0.35;
            ctx.lineWidth = 1;
            ctx.save();
            ctx.beginPath();
            ctx.rect(PAD, PAD, size, size);
            ctx.clip();
            // One square per component on the diagonal.
            let start = 0;
            for (const vars of comps.list) {
                const side = vars.length * step;
                if (side >= 3) {
                    ctx.strokeRect(Math.round(PAD + (start - left) * step) + 0.5, Math.round(PAD + (start - top) * step) + 0.5,
                        Math.round(side) - 1, Math.round(side) - 1);
                }
                start += vars.length;
            }
            ctx.restore();
            ctx.globalAlpha = 1;
        }
    }

    function drawInteraction() {
        const geom = matGeom(), { S, size, step, exact } = geom;
        if (!S) return;
        const c = colors(), dpr = dprNow();
        const key = [version, state.measure, state.span, state.top, state.left, S, dpr, c.light].join('/');
        if (key !== matKey) {
            matKey = key;
            paintMatrix(geom, c);
        }
        const ctx = prep(mat, S, S);
        ctx.clearRect(0, 0, S, S);
        ctx.drawImage(matLayer, 0, 0, S, S);
        $('hubo-mat-in').disabled = state.span <= Math.min(model.n, 2);
        $('hubo-mat-out').disabled = state.span >= model.n;
        $('hubo-mat-fit').textContent = state.span >= model.n ? 'Fit' : 'Fit · ' + Number((model.n / state.span).toPrecision(3)) + '×';
        if (!inter.pairs || !exact) return;

        const gap = step >= 8 ? 1 : 0;
        const box = (i, j, width) => {
            const a = pos[i] - state.top, b = pos[j] - state.left;
            if (a < 0 || b < 0 || a >= state.span || b >= state.span) return;
            ctx.strokeStyle = c.text;
            ctx.lineWidth = width;
            ctx.strokeRect(PAD + b * step, PAD + a * step, Math.max(3, step - gap), Math.max(3, step - gap));
        };
        const h = state.hover;
        if (h && h.kind === 'term' && h.term.deg <= 16) {
            for (const a of h.term.vars) for (const b of h.term.vars) if (a !== b) box(a, b, 1.5);
        }
        if (state.pin) {
            box(state.pin.i, state.pin.j, 2);
            box(state.pin.j, state.pin.i, 2);
        }
        if (h && h.kind === 'pair') {
            const a = pos[h.i] - state.top, b = pos[h.j] - state.left;
            if (step < 26) {
                ctx.strokeStyle = c.text;
                ctx.lineWidth = 1;
                ctx.globalAlpha = 0.4;
                ctx.beginPath();
                ctx.moveTo(PAD, PAD + (a + 0.5) * step);
                ctx.lineTo(PAD + size, PAD + (a + 0.5) * step);
                ctx.moveTo(PAD + (b + 0.5) * step, PAD);
                ctx.lineTo(PAD + (b + 0.5) * step, PAD + size);
                ctx.stroke();
                ctx.globalAlpha = 1;
            }
            box(h.i, h.j, 2);
        }
    }

    // ── Side panel, legend, chip ───────────────────────────────────────
    function renderSide() {
        const n = model.n, total = model.terms.length;
        let lo = Infinity, hi = 0;
        for (let v = 0; v < n; v++) {
            const k = inter.diag.count[v];
            if (!k) continue;
            lo = Math.min(lo, k);
            hi = Math.max(hi, k);
        }
        const unused = comps.unused.length;
        const facts = [
            ['Variables', int(n) + ' · ' + (model.domain === 'spin' ? 'spin ±1' : 'binary 0/1')],
            ['Terms', active.length === total ? int(total) : int(active.length) + ' of ' + int(total)],
            ['Max degree', profile.length ? profile[profile.length - 1].deg : 0],
            ['Constant', fmt(model.offset)],
            ['Terms per variable', !hi ? '0' : (lo === hi ? fmt(lo) : fmt(lo) + ' to ' + fmt(hi))],
        ];
        if (unused) facts.push(['Unused variables', int(unused)]);
        if (inter.pairs) {
            const all = n * (n - 1) / 2, share = all ? 100 * inter.pairs.I.length / all : 0;
            facts.push(['Interacting pairs', int(inter.pairs.I.length) + ' · ' + (share >= 99.95 ? '100' : share.toPrecision(2)) + '%']);
        }
        facts.push(['Components', int(comps.list.length) +
            (comps.list.length > 1 ? ' · largest ' + int(comps.list[0].length) : '')]);
        if (band !== null) facts.push(['Bandwidth', int(band)]);
        for (const [key, value] of model.meta) facts.push([escapeHtml(key), escapeHtml(value)]);
        $('hubo-facts').innerHTML = facts.map(f => '<dt>' + f[0] + '</dt><dd>' + f[1] + '</dd>').join('');
        $('hubo-warnings').innerHTML = models.source.warnings.map(w => '<p class="hubo-note">' + escapeHtml(w) + '</p>').join('');

        $('hubo-degrees').innerHTML = profile.map(d => {
            const all = binomial(n, d.deg), share = 100 * d.count / all;
            const on = state.degrees.has(d.deg);
            return '<tr class="' + (on ? '' : 'off') + '">' +
                '<td><label><input type="checkbox" data-deg="' + d.deg + '"' + (on ? ' checked' : '') + '> ' + d.deg + '</label></td>' +
                '<td>' + int(d.count) + '</td>' +
                '<td title="' + int(d.count) + ' of ' + fmt(all) + ' possible monomials">' +
                    (share >= 99.95 ? '100%' : share >= 0.01 ? share.toPrecision(2) + '%' : '<0.01%') + '</td>' +
                '<td title="' + fmt(d.min) + ' to ' + fmt(d.max) + '">' +
                    (d.min === d.max ? brief(d.min) : brief(d.min) + ' … ' + brief(d.max)) + '</td></tr>';
        }).join('');

        for (const b of $('hubo-vars').querySelectorAll('button')) {
            b.setAttribute('aria-pressed', String(b.dataset.value === state.varOrder));
            if (b.dataset.value === 'rcm') {
                b.disabled = !inter.pairs;
                b.title = inter.pairs ? 'Reverse Cuthill–McKee: keeps interacting variables close' : 'Needs the interaction pairs, which are too many here';
            }
        }
        for (const b of $('hubo-domain').querySelectorAll('button')) {
            const other = models[b.dataset.value];
            b.setAttribute('aria-pressed', String(b.dataset.value === model.domain));
            b.disabled = other === null;
            b.title = other === null ? 'The expansion into this domain is too large'
                : b.dataset.value === models.source.domain ? 'As stored in the file' : 'Converted with s = 1 − 2x';
            b.querySelector('small').textContent = other ? int(other.terms.length) : other === null ? 'n/a' : '…';
        }
        const v = sym();
        $('hubo-formula').innerHTML = 'min &nbsp;d + Σ<sub>T</sub> c<sub>T</sub> ∏<sub>i∈T</sub> ' + v + '<sub>i</sub>, &nbsp;' +
            v + ' ∈ ' + (model.domain === 'spin' ? '{−1, +1}' : '{0, 1}') + '<sup>n</sup>';

        const signed = state.measure === 'sum', max = inter.pairs ? inter.pairs.max[state.measure] : 0;
        $('hubo-leg-lo').textContent = signed ? fmt(-max) : '0';
        $('hubo-leg-hi').textContent = (signed && max ? '+' : '') + fmt(max);
        $('hubo-leg-bar').dataset.signed = signed;

        const chip = $('hubo-pin');
        chip.hidden = !state.pin;
        if (state.pin) {
            const i = Math.min(state.pin.i, state.pin.j), j = Math.max(state.pin.i, state.pin.j);
            $('hubo-pin-text').textContent = 'Terms containing ' + name(i) + (i === j ? '' : ' and ' + name(j)) + ' · ' + int(rows.length);
        }
        $('hubo-inc-count').textContent = int(rows.length) + ' × ' + int(n);
    }

    function showTip(html, x, y) {
        tip.innerHTML = html;
        tip.classList.add('visible');
        const w = tip.offsetWidth, h = tip.offsetHeight;
        tip.style.left = Math.max(8, Math.min(window.innerWidth - w - 8, x + 14)) + 'px';
        tip.style.top = Math.max(8, y + 16 + h > window.innerHeight ? y - h - 10 : y + 16) + 'px';
    }
    const hideTip = () => tip.classList.remove('visible');

    function termTip(t) {
        return '<strong>' + fmt(t.c) + ' · ' + monomial(t, 14) + '</strong>' +
            '<span>degree ' + t.deg + (t.deg > 1 && t.deg <= 8 ? ' · gaps ' + t.g.join(', ') : '') + '</span>';
    }

    function pairTip(i, j) {
        const head = '<strong>' + (i === j ? name(i) : name(i) + ' · ' + name(j)) + '</strong>';
        const k = i === j ? i : pairIndex(inter, i, j);
        const from = i === j ? inter.diag : inter.pairs;
        if (k === undefined || !from.count[k]) return head + '<span>no shared term</span>';
        const count = from.count[k];
        return head +
            '<span>' + (i === j ? 'appears in ' : 'together in ') + fmt(count) + (count === 1 ? ' term' : ' terms') + '</span>' +
            '<span>Σ|c| = ' + fmt(from.abs[k]) + ' · Σc = ' + fmt(from.sum[k]) + '</span>' +
            '<span class="hint">' + (samePair({ i, j }, state.pin) ? 'Click to release' : 'Click to list these terms') + '</span>';
    }

    // ── Drawing loop ───────────────────────────────────────────────────
    function schedule() {
        if (frame || !model) return;
        frame = requestAnimationFrame(() => {
            frame = 0;
            if (section.classList.contains('hidden')) return;
            drawIncidence();
            drawInteraction();
        });
    }

    function setHover(next) {
        const a = state.hover, b = next;
        const same = a === b || (a && b && a.kind === b.kind && a.term === b.term && a.i === b.i && a.j === b.j);
        state.hover = next;
        if (!same) schedule();
    }

    // ── Events: incidence ──────────────────────────────────────────────
    let drag = null;
    function incPoint(e) {
        const b = inc.getBoundingClientRect();
        return { x: e.clientX - b.left, y: e.clientY - b.top };
    }
    function scrollMini(y) {
        const g = incGeom();
        state.scroll = (y - g.gridY) / g.gridH * totalH() - g.gridH / 2;
        clampScroll();
        schedule();
    }
    inc.addEventListener('pointerdown', e => {
        const g = incGeom(), p = incPoint(e);
        if (totalH() <= g.gridH + 1) return;
        inc.setPointerCapture(e.pointerId);
        if (p.x >= g.miniX) { drag = { mini: true }; scrollMini(p.y); }
        else drag = { y: p.y, scroll: state.scroll };
    });
    inc.addEventListener('pointermove', e => {
        if (!model) return;
        const g = incGeom(), p = incPoint(e);
        if (drag) {
            if (drag.mini) scrollMini(p.y);
            else { state.scroll = drag.scroll - (p.y - drag.y); clampScroll(); schedule(); }
            hideTip();
            return;
        }
        const scrolls = totalH() > g.gridH + 1;
        const r = Math.floor((p.y - g.gridY + state.scroll) / state.rowH);
        const inside = p.x < g.miniX - 6 && p.y >= g.gridY && p.y < g.gridY + g.gridH && r >= 0 && r < rows.length;
        inc.style.cursor = !scrolls ? 'default' : p.x >= g.miniX ? 'pointer' : 'grab';
        if (!inside) { setHover(null); hideTip(); return; }
        setHover({ kind: 'term', term: rows[r] });
        showTip(termTip(rows[r]), e.clientX, e.clientY);
    });
    const endDrag = () => { drag = null; };
    inc.addEventListener('pointerup', endDrag);
    inc.addEventListener('pointercancel', endDrag);
    inc.addEventListener('pointerleave', () => { if (!drag) { setHover(null); hideTip(); } });
    inc.addEventListener('wheel', e => {
        if (!model) return;
        const g = incGeom(), p = incPoint(e);
        if (e.ctrlKey || e.metaKey) {
            e.preventDefault();
            zoomRows(Math.exp(-e.deltaY * 0.01), p.y - g.gridY);
            return;
        }
        const before = state.scroll;
        state.scroll += e.deltaY;
        clampScroll();
        if (state.scroll !== before) { e.preventDefault(); hideTip(); schedule(); }
    }, { passive: false });
    $('hubo-inc-in').onclick = () => zoomRows(1.8);
    $('hubo-inc-out').onclick = () => zoomRows(1 / 1.8);
    $('hubo-inc-fit').onclick = () => { fit(); schedule(); };

    // ── Events: interaction ────────────────────────────────────────────
    let pan = null;
    function matPoint(e) {
        const b = mat.getBoundingClientRect(), { step } = matGeom();
        const a = Math.floor((e.clientY - b.top - PAD) / step), c = Math.floor((e.clientX - b.left - PAD) / step);
        if (a < 0 || c < 0 || a >= state.span || c >= state.span) return null;
        return { p: state.top + a, q: state.left + c };
    }
    mat.addEventListener('pointerdown', e => {
        if (!model || !matPoint(e)) return;
        mat.setPointerCapture(e.pointerId);
        pan = { x: e.clientX, y: e.clientY, top: state.top, left: state.left, moved: false };
    });
    mat.addEventListener('pointermove', e => {
        if (!model || !inter.pairs) return;
        const geom = matGeom();
        if (pan) {
            const dx = pan.x - e.clientX, dy = pan.y - e.clientY;
            if (!pan.moved && Math.abs(dx) + Math.abs(dy) < 5) return;
            pan.moved = true;
            const n = model.n;
            state.top = Math.max(0, Math.min(n - state.span, pan.top + Math.round(dy / geom.step)));
            state.left = Math.max(0, Math.min(n - state.span, pan.left + Math.round(dx / geom.step)));
            hideTip();
            schedule();
            return;
        }
        const at = matPoint(e);
        if (!at) { setHover(null); hideTip(); return; }
        if (!geom.exact) {
            setHover(null);
            showTip('<strong>near ' + name(order[at.p]) + ' · ' + name(order[at.q]) + '</strong>' +
                '<span class="hint">Click to zoom in</span>', e.clientX, e.clientY);
            return;
        }
        const i = order[at.p], j = order[at.q];
        setHover({ kind: 'pair', i, j });
        showTip(pairTip(i, j), e.clientX, e.clientY);
    });
    mat.addEventListener('pointerup', e => {
        const moved = pan && pan.moved, at = matPoint(e);
        const started = !!pan;
        pan = null;
        if (!started || moved || !at || !inter.pairs) return;
        if (!matGeom().exact) { zoomMatrix(state.span / 4, at.p + 0.5, at.q + 0.5); hideTip(); return; }
        const cell = { i: order[at.p], j: order[at.q] };
        const k = cell.i === cell.j ? inter.diag.count[cell.i] : pairIndex(inter, cell.i, cell.j) !== undefined;
        if (!k) return;
        state.pin = samePair(cell, state.pin) ? null : cell;
        rebuild(true);
        showTip(pairTip(cell.i, cell.j), e.clientX, e.clientY);
    });
    mat.addEventListener('pointercancel', () => { pan = null; });
    mat.addEventListener('pointerleave', () => { if (!pan) { setHover(null); hideTip(); } });
    $('hubo-mat-in').onclick = () => zoomMatrix(state.span / 2);
    $('hubo-mat-out').onclick = () => zoomMatrix(state.span * 2);
    $('hubo-mat-fit').onclick = () => zoomMatrix(model.n);
    $('hubo-pin').onclick = () => { state.pin = null; rebuild(true); };

    // ── Events: controls ───────────────────────────────────────────────
    function bindSwitch(id, key, apply) {
        const buttons = [...$(id).querySelectorAll('button[data-value]')];
        const sync = () => buttons.forEach(b => b.setAttribute('aria-pressed', String(b.dataset.value === state[key])));
        buttons.forEach(b => {
            b.onclick = () => {
                if (state[key] === b.dataset.value) return;
                state[key] = b.dataset.value;
                sync();
                apply();
            };
        });
        return sync;
    }
    bindSwitch('hubo-vars', 'varOrder', () => rebuild(false));
    const syncTerms = bindSwitch('hubo-terms', 'termOrder', () => rebuild(false));
    const syncMeasure = bindSwitch('hubo-measure', 'measure', () => { renderSide(); schedule(); });
    for (const b of $('hubo-domain').querySelectorAll('button')) {
        b.onclick = () => { if (models[b.dataset.value] && model.domain !== b.dataset.value) setModel(models[b.dataset.value]); };
    }
    $('hubo-degrees').addEventListener('change', e => {
        const deg = Number(e.target.dataset.deg);
        if (e.target.checked) state.degrees.add(deg);
        else state.degrees.delete(deg);
        rebuild(true);
    });

    // Both plots share one height; the interaction matrix is square.
    new ResizeObserver(() => {
        if (!model) return;
        const side = mat.clientWidth;
        if (side) inc.style.height = side + 'px';
        clampScroll();
        schedule();
    }).observe(mat);
    new ResizeObserver(() => { if (model) { clampScroll(); schedule(); } }).observe(inc);
    new MutationObserver(schedule).observe(document.documentElement, { attributes: true, attributeFilter: ['class'] });

    // ── Entry points ───────────────────────────────────────────────────
    function show(parsed, file) {
        models = { source: parsed, [parsed.domain]: parsed };
        state.varOrder = 'natural';
        state.termOrder = 'shape';
        state.measure = 'count';
        syncTerms();
        syncMeasure();
        document.body.classList.add('hubo-mode');
        section.classList.remove('hidden');
        $('hubo-name').textContent = parsed.name;
        const download = $('hubo-download');
        if (download.href) URL.revokeObjectURL(download.href);
        download.href = URL.createObjectURL(file);
        download.download = file.name;
        inc.style.height = (mat.clientWidth || 520) + 'px';
        setModel(parsed);
        // The other domain can take a moment to expand; fill it in after
        // the first paint.
        setTimeout(() => {
            if (models.source !== parsed) return;
            models[parsed.domain === 'bin' ? 'spin' : 'bin'] = convert(parsed);
            renderSide();
        }, 30);
        if (document.fonts && document.fonts.ready) document.fonts.ready.then(() => { incKey = matKey = ''; schedule(); });
    }

    function hide() {
        section.classList.add('hidden');
        document.body.classList.remove('hubo-mode');
        hideTip();
    }

    return Object.assign(api, { show, hide });
})();

if (typeof module !== 'undefined') module.exports = hubo;
