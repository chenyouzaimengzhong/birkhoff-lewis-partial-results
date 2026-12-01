"use strict";

const assert = require("node:assert/strict");
const {readFileSync} = require("node:fs");
const {join} = require("node:path");
const {adj} = require("./verify-small-triangulations");
const {graph6, vertexOrder, exactCoefficients, intervalSign} = require("./search-normalized-slope");

const classCounts = [1,0,1,1,3,4,12,23,73,191,649,2054,7209,24963,89376];
const orderLimit = Number(process.argv[2] ?? 26);
assert(Number.isInteger(orderLimit) && orderLimit >= 20 && orderLimit <= 26);
const maxInterior = orderLimit - 12;
const at = (f, j) => f[j] ?? 0n;

function* squareDiagonals(graph) {
  const masks = graph.map(row => [...row].reduce((m,v) => m | (1<<v), 0));
  for (let u = 0; u < graph.length; u++) {
    for (let v = u+1; v < graph.length; v++) {
      if (graph[u].has(v)) continue;
      // Require u to be the least vertex of the square.
      let common = masks[u] & masks[v] & ~((1<<(u+1))-1);
      while (common) {
        const bit = common & -common;
        const a = 31-Math.clz32(bit);
        common ^= bit;
        let others = common & ~masks[a];
        while (others) {
          const next = others & -others;
          yield [[u,v],[a,31-Math.clz32(next)]];
          others ^= next;
        }
      }
    }
  }
}

function componentsOutsideRim(graph, rim) {
  const seen = new Set(rim);
  const components = [];
  for (let v = 0; v < graph.length; v++) {
    if (seen.has(v)) continue;
    const component = [v];
    seen.add(v);
    for (const u of component) {
      for (const w of graph[u]) {
        if (seen.has(w)) continue;
        seen.add(w);
        component.push(w);
      }
    }
    components.push(component);
  }
  return components;
}

function fixedColorExtension(graph,rim,interior,colors) {
  // Identify equal boundary colors and complete the remaining classes
  // to a clique. Divide its chromatic polynomial by (q)_k.
  const fixedColors = [...new Set(colors)];
  const k = fixedColors.length;
  const labels = new Map(rim.map((v,j) => [v,fixedColors.indexOf(colors[j])]));
  interior.forEach((v,j) => { labels.set(v,k+j); });
  const edges = [];
  for (const [u,i] of labels) {
    for (const v of graph[u]) {
      if (v <= u || !labels.has(v)) continue;
      const j = labels.get(v);
      assert.notEqual(i,j);
      edges.push([i,j]);
    }
  }
  for (let j = 1; j < k; j++) for (let i = 0; i < j; i++) edges.push([i,j]);
  const quotientGraph = adj(interior.length+k,edges);
  const {order,width} = vertexOrder(quotientGraph);
  const f = exactCoefficients(quotientGraph,order,width <= 10);
  if (k === 2) {
    return Array.from({length:f.length+1}, (_,j) => 2n*at(f,j)+at(f,j-1));
  }
  if (k === 3) return f;
  const quotient = [];
  f.forEach((c,j) => { quotient.push(c-at(quotient,j-1)); });
  assert.equal(quotient.pop(),0n);
  if (k === 4) return quotient;
  assert.equal(k,5);
  assert.equal(quotient.shift(),0n);
  return quotient;
}

function boundaryPolynomials(graph, diagonals, interior) {
  const vectors = [[0,1,2,3],[0,0,1,2],[0,1,2,2],[0,0,1,1]]
    .map(colors => fixedColorExtension(graph,diagonals.flat(),interior,colors));
  const [F,B,C,E] = vectors;
  assert(F.every((f,j) => f+E[j] === B[j]+C[j]));
  return vectors;
}

module.exports = {classCounts, componentsOutsideRim, fixedColorExtension};
if (require.main !== module) return;

let squares = 0;
const stats = new Map();
for (let n = 12; n <= orderLimit; n++) {
  const path = join(__dirname,"反例搜尋資料",`plantri-${n}.g6`);
  const lines = readFileSync(path,"utf8").trim().split(/\r?\n/).filter(Boolean);
  assert.equal(lines.length,classCounts[n-12]);
  let orderSquares = 0;
  for (const line of lines) {
    const graph = graph6(line);
    for (const diagonals of squareDiagonals(graph)) {
      const sides = componentsOutsideRim(graph,diagonals.flat());
      assert.equal(sides.length,2);
      orderSquares++;
      for (const interior of sides) {
        if (interior.length > maxInterior) continue;
        const r = interior.length;
        if (!stats.has(r)) stats.set(r,{instances:0, negative:0, unresolved:0, bernstein:0});
        const stat = stats.get(r);
        stat.instances++;
        const polynomials = boundaryPolynomials(graph, diagonals, interior);
        if (polynomials.every(f => f.every(c => c >= 0n))) continue;
        stat.bernstein++;
        const signs = polynomials.map(intervalSign);
        if (signs.some(sign => sign.negativeAt || sign.unresolved)) {
          if (signs.some(sign => sign.negativeAt)) stat.negative++;
          if (signs.some(sign => sign.unresolved)) stat.unresolved++;
          console.log(JSON.stringify({n,r,line,diagonals,interior,signs,
            polynomials:polynomials.map(p => p.map(String))}));
        }
      }
    }
  }
  squares += orderSquares;
  console.log(JSON.stringify({order:n, classes:lines.length, squares:orderSquares}));
}
console.log(JSON.stringify({squares,maxInterior,stats:Object.fromEntries(stats)}));
assert([...stats.values()].every(stat => stat.negative === 0 && stat.unresolved === 0));
if (orderLimit === 26) {
  assert.equal(squares,21820);
  assert.equal([...stats.values()].reduce((sum,stat) => sum+stat.instances,0),43640);
  assert([...stats.values()].every(stat => stat.bernstein === 0));
}
