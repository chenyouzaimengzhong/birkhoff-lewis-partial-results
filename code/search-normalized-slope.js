"use strict";

const assert = require("node:assert/strict");
const {execFileSync} = require("node:child_process");
const {readFileSync} = require("node:fs");
const {adj, antiprism, independentPartitionCounts, shift} = require("./verify-small-triangulations");
const transitionCache = new Map();

function graph6(line) {
  const codes = [...line].map(c => c.charCodeAt(0) - 63);
  const extended = codes[0] === 63;
  const n = extended ? (codes[1] << 12) + (codes[2] << 6) + codes[3] : codes[0];
  const start = extended ? 4 : 1;
  const edges = [];
  let bit = 0;
  for (let v = 1; v < n; v++) {
    for (let u = 0; u < v; u++, bit++) {
      if (codes[start + Math.floor(bit / 6)] & (32 >> (bit % 6))) edges.push([u, v]);
    }
  }
  return adj(n, edges);
}

function triangleCount(graph) {
  let count = 0;
  graph.forEach((neighbors, v) => {
    for (const u of neighbors) {
      if (u >= v) continue;
      for (const w of graph[u]) if (w < u && neighbors.has(w)) count++;
    }
  });
  return count;
}

function vertexOrder(graph) {
  const small = graph.length <= 30;
  const neighborMasks = small && graph.map(row => [...row].reduce((mask,v) => mask | (1<<v), 0));
  function popcount(mask) {
    mask -= (mask >>> 1) & 0x55555555;
    mask = (mask & 0x33333333) + ((mask >>> 2) & 0x33333333);
    return Math.imul((mask + (mask >>> 4)) & 0x0f0f0f0f, 0x01010101) >>> 24;
  }
  let best;
  for (let v = 0; v < graph.length; v++) {
    for (const u of graph[v]) {
      if (u >= v) continue;
      for (const w of graph[u]) {
        if (w >= u || !graph[v].has(w)) continue;
        const order = [v,u,w];
        const remaining = graph.map(neighbors => neighbors.size);
        const used = new Uint8Array(graph.length);
        for (const vertex of order) used[vertex] = 1;
        for (const vertex of order) for (const i of graph[vertex]) remaining[i]--;
        let active = order.filter(i => remaining[i] > 0);
        let width = active.length, cost = 3 ** width;
        while (order.length < graph.length && (!best || cost < best.cost)) {
          let chosen, score = Infinity;
          const expiring = active.filter(v => remaining[v] === 1);
          const expiringMask = small && expiring.reduce((mask,v) => mask | (1<<v), 0);
          for (let i = 0; i < graph.length; i++) {
            if (used[i]) continue;
            const released = small ? popcount(neighborMasks[i] & expiringMask) :
              expiring.reduce((count,v) => count + Number(graph[i].has(v)), 0);
            const key = 1000 * (Number(remaining[i] > 0) - released) +
              100 * Number(remaining[i] === graph[i].size) + remaining[i];
            if (key < score) { chosen = i; score = key; }
          }
          order.push(chosen);
          used[chosen] = 1;
          for (const i of graph[chosen]) remaining[i]--;
          active = [...active, chosen].filter(i => remaining[i] > 0);
          width = Math.max(width, active.length);
          cost += 3 ** active.length;
        }
        if (order.length === graph.length && (!best || cost < best.cost)) best = {order, width, cost};
        // A frontier of eight is cheap for the sizes enumerated below.
        // Try the other starting triangles only if needed.
        if (small && best?.width <= 8) return best;
      }
    }
  }
  return best;
}

// Fix the colors on a triangle. Store partitions of the live vertices
// into color classes. A newly appearing class has q-k possible colors
// when the frontier uses k colors, including colors forgotten earlier.
function numericTransitions(liveCount, forbiddenMask, retained, input) {
  const labels = [];
  let blocked = 0, classes = 0;
  for (let j = 0; j < liveCount; j++) {
    const label = input % 16;
    labels.push(label);
    classes = Math.max(classes, label+1);
    if (forbiddenMask & (1<<j)) blocked |= 1<<label;
    input = Math.floor(input / 16);
  }
  const moves = [];
  for (let color = 0; color <= classes; color++) {
    if (blocked & (1<<color)) continue;
    labels[liveCount] = color;
    const rename = [];
    let distinct = 0, output = 0;
    for (let i = retained.length-1; i >= 0; i--) {
      const label = labels[retained[i]];
      rename[label] ??= distinct++;
      output = output * 16 + rename[label];
    }
    moves.push(output, color === classes ? 4 - classes : null);
  }
  return moves;
}

function exactCoefficients(graph, order, numeric = false) {
  let live = order.slice(0, 3);
  const position = [];
  order.forEach((v, i) => { position[v] = i; });
  const last = graph.map(neighbors => Math.max(...[...neighbors].map(v => position[v])));
  const d = order.length - 3;
  let exponent = 2;
  for (let i = 3; i < order.length; i++) {
    const width = order.slice(0, i).filter(v => last[v] >= i).length;
    // The sum of absolute coefficients grows by at most
    // k + |4-k| + 1 when the live vertices use k <= width colors.
    exponent += Math.ceil(Math.log2(Math.max(5, 2*width-3)));
  }
  const bits = BigInt(exponent);
  const base = 1n << bits;
  let states = new Map([[numeric ? 0x012 : "012", 1n]]);
  for (let i = 3; i < order.length; i++) {
    const vertex = order[i];
    const forbidden = live.map(v => graph[vertex].has(v));
    const retained = [...live, vertex].flatMap((v, j) => last[v] > i ? [j] : []);
    const next = new Map();
    if (numeric) {
      const mask = forbidden.reduce((m, f, j) => f ? m | (1<<j) : m, 0);
      const retainMask = retained.reduce((m,j) => m | (1<<j), 0);
      const signature = (retainMask << 11) | (1 << live.length) | mask;
      if (!transitionCache.has(signature)) transitionCache.set(signature, new Map());
      const table = transitionCache.get(signature);
      for (const [key, polynomial] of states) {
        let moves = table.get(key);
        if (!moves) {
          moves = numericTransitions(live.length, mask, retained, key);
          table.set(key, moves);
        }
        for (let j = 0; j < moves.length; j += 2) {
          const output = moves[j], constant = moves[j+1];
          const contribution = constant === null ? polynomial : polynomial * (base + BigInt(constant));
          next.set(output, (next.get(output) ?? 0n) + contribution);
        }
      }
    } else {
      for (const [key, polynomial] of states) {
        const labels = [...key].map(c => c.charCodeAt(0) - 48);
        const classes = 1 + Math.max(-1, ...labels);
        const blocked = new Set(labels.filter((_, j) => forbidden[j]));
        for (let color = 0; color <= classes; color++) {
          if (blocked.has(color)) continue;
          labels[live.length] = color;
          const renaming = new Map();
          const out = retained.map(j => {
            const label = labels[j];
            if (!renaming.has(label)) renaming.set(label, String.fromCharCode(48 + renaming.size));
            return renaming.get(label);
          }).join("");
          const contribution = color === classes ? polynomial * (base + BigInt(4-classes)) : polynomial;
          next.set(out, (next.get(out) ?? 0n) + contribution);
        }
      }
    }
    live = retained.map(j => j === live.length ? vertex : live[j]);
    states = next;
  }
  assert.equal(states.size, 1);
  // Evaluate at a power of two and recover signed coefficients. The
  // bound above makes each coefficient strictly smaller than base/2.
  let packed = states.get(numeric ? 0 : "");
  const coefficients = [];
  for (let j = 0; j <= d; j++) {
    let c = packed & (base-1n);
    if (c >= base/2n) c -= base;
    coefficients.push(c);
    packed = (packed-c) >> bits;
  }
  assert.equal(packed, 0n);
  return coefficients;
}

function slope(coefficients) {
  const d = coefficients.length - 1;
  return coefficients.slice(0, -1).map((c, j) => BigInt(d - j) * c - BigInt(j + 1) * coefficients[j+1]);
}

function intervalSign(w) {
  const d = w.length - 1;
  const factorial = [1n];
  for (let i = 1; i <= d; i++) factorial.push(BigInt(i) * factorial[i-1]);
  const bernstein = [];
  for (let i = 0; i <= d; i++) {
    let scale = factorial[d];
    let sum = 0n;
    for (let k = 0; k <= i; k++) {
      sum += scale * w[k];
      if (k < i) scale = scale * BigInt(i - k) / BigInt(d - k);
    }
    bernstein.push(sum);
  }
  function subdivide(row, left, denominator, depth) {
    if (row[0] < 0n) return {negativeAt: [left, denominator]};
    if (row[d] < 0n) return {negativeAt: [left + 1, denominator]};
    if (row.every(c => c >= 0n)) return {nonnegative: true};
    if (depth === 0) return {unresolved: true};
    const lo = [], hi = [];
    for (let i = 0; i <= d; i++) {
      lo.push(row[0] << BigInt(d-i));
      hi.unshift(row.at(-1) << BigInt(d-i));
      row = row.slice(1).map((c, j) => c + row[j]);
    }
    const a = subdivide(lo, 2 * left, 2 * denominator, depth - 1);
    if (a.negativeAt) return a;
    const b = subdivide(hi, 2 * left + 1, 2 * denominator, depth - 1);
    return b.negativeAt || b.unresolved ? b : a;
  }
  return subdivide(bernstein, 0, 1, 18);
}

function check(graph, id, stats) {
  const n = graph.length;
  assert(graph.every(row => row.size >= 5));
  assert.equal(graph.reduce((sum, row) => sum + row.size, 0), 6*n-12);
  assert.equal(triangleCount(graph), 2*n-4);
  const {order, width} = vertexOrder(graph);
  stats.maxWidth = Math.max(stats.maxWidth, width);
  const p = exactCoefficients(graph, order, n <= 26 && width <= 10);
  const w = slope(p);
  assert.equal(p.at(-1), 1n);
  assert.equal(w.at(-1), 0n);
  assert.equal(w.at(-2), BigInt(2 * (n - 4)));
  stats.checked++;
  if (w.every(c => c >= 0n)) return;
  stats.coefficientFailures++;
  const result = intervalSign(w);
  if (result.negativeAt) stats.intervalFailures++;
  if (result.unresolved) stats.unresolved++;
  if (stats.coefficientFailures === 1 || result.negativeAt || result.unresolved) {
    const edgeList = graph.flatMap((row, v) => [...row].filter(u => u < v).map(u => [u,v]));
    console.log(JSON.stringify({n,id,result,w:w.map(String),edgeList}));
  }
}

function randomStrip(n, width, random) {
  const rings = (n-(width === 4 ? 16 : 2))/width;
  const edges = [];
  for (let layer = 0; layer < rings; layer++) {
    for (let i = 0; i < width; i++) {
      const v = layer * width + i;
      const next = layer * width + (i+1)%width;
      edges.push([v,next]);
      if (width > 4 && layer === 0) edges.push([v,n-2]);
      if (width > 4 && layer === rings-1) edges.push([v,n-1]);
      if (layer < rings-1) {
        edges.push([v,v+width]);
        const forward = layer === 0 || layer === rings-2 || random() < 0.5;
        edges.push(forward ? [v,next+width] : [next,v+width]);
      }
    }
  }
  if (width === 4) {
    const [removed, ...cap] = antiprism(5);
    const [u, v] = removed;
    const neighbors = adj(12, cap);
    const [a,b] = [...neighbors[u]].filter(w => neighbors[v].has(w));
    const rim = [u,a,v,b];
    for (let side = 0; side < 2; side++) {
      const labels = [];
      rim.forEach((w,i) => { labels[w] = side*(rings-1)*width+i; });
      let next = rings*width + side*8;
      for (let i = 0; i < 12; i++) if (labels[i] === undefined) labels[i] = next++;
      edges.push(...cap.map(([w,z]) => [labels[w], labels[z]]));
    }
  }
  return adj(n, edges);
}

function mutate(graph, steps, random) {
  for (let i = 0; i < steps; i++) {
    const u = Math.floor(random()*graph.length);
    const neighbors = [...graph[u]];
    const v = neighbors[Math.floor(random()*neighbors.length)];
    if (neighbors.length < 6 || graph[v].size < 6) continue;
    const [a,b] = neighbors.filter(w => graph[v].has(w));
    if (graph[a].has(b)) continue;
    graph[u].delete(v);
    graph[v].delete(u);
    graph[a].add(b);
    graph[b].add(a);
    if (triangleCount(graph) === 2*graph.length-4) continue;
    graph[a].delete(b);
    graph[b].delete(a);
    graph[u].add(v);
    graph[v].add(u);
  }
}

function seededRandom(seed) {
  let state = seed;
  return () => {
    state ^= state << 13;
    state ^= state >>> 17;
    state ^= state << 5;
    return (state >>> 0) / 2**32;
  };
}

module.exports = {graph6, triangleCount, vertexOrder, exactCoefficients, slope, intervalSign};
if (require.main !== module) return;

for (const size of [5,6,7]) {
  const edges = antiprism(size);
  const n = 2 * size + 2, graph = adj(n, edges);
  const {order} = vertexOrder(graph);
  const expected = shift(n, independentPartitionCounts(n, edges), 3);
  assert.deepEqual(exactCoefficients(graph, order), expected);
  assert.deepEqual(exactCoefficients(graph, order, true), expected);
}
assert.deepEqual(intervalSign([1n,-2n,2n]), {nonnegative: true});
assert.deepEqual(intervalSign([1n,-8n,8n]), {negativeAt: [1,2]});

const [mode, ...args] = process.argv.slice(2);
const newStats = () => ({checked:0, coefficientFailures:0, intervalFailures:0, unresolved:0, maxWidth:0});
if (mode === "plantri" || mode === "graph6") {
  const [program, ...orders] = args;
  const expected = [1,0,1,1,3,4,12,23,73,191,649,2054,7209,24963,89376];
  for (const spec of orders) {
    const [order, startText, endText] = spec.split(":");
    const stats = newStats();
    const raw = mode === "plantri" ?
      execFileSync(program, ["-c4m5g", order], {encoding:"utf8", maxBuffer:32*1024*1024}) :
      readFileSync(`${program}${order}.g6`, "utf8");
    const lines = raw.replace(/^>>graph6<</, "").trim().split(/\r?\n/).filter(Boolean);
    if (expected[Number(order)-12] !== undefined) {
      assert.equal(lines.length, expected[Number(order)-12]);
    }
    const start = Number(startText ?? 0), end = Number(endText ?? lines.length);
    assert(Number.isInteger(start) && Number.isInteger(end) && start >= 0 && start <= end && end <= lines.length);
    for (const [i, line] of lines.slice(start,end).entries()) {
      check(graph6(line), line, stats);
      if ((i+1) % 500 === 0) console.log(JSON.stringify({order, start, end, ...stats, partial:true}));
    }
    console.log(JSON.stringify({order, ...(start !== 0 || end !== lines.length ? {start,end} : {}), ...stats}));
  }
} else if (mode === "sample") {
  const [count = "10", ...orders] = args;
  const random = seededRandom(20261201);
  for (const value of orders) {
    const n = Number(value);
    const stats = newStats();
    const widths = [4,5,6,7,8].filter(width => (n-(width === 4 ? 16 : 2))%width === 0);
    assert(widths.length);
    for (let i = 0; i < Number(count); i++) {
      let graph;
      do {
        graph = randomStrip(n, widths[i % widths.length], random);
      } while (graph.some(row => row.size < 5));
      mutate(graph, Math.floor(n/2), random);
      check(graph, i, stats);
    }
    console.log(JSON.stringify({order:n, ...stats}));
  }
} else {
  throw new Error("Use plantri <executable>, graph6 <filename prefix>, or sample <count>, followed by orders.");
}
