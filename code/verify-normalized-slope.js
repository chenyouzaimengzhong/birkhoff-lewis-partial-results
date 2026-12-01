"use strict";

const assert = require("node:assert/strict");
const {adj, antiprism, enumerateSmallTriangulations, independentPartitionCounts, shift} =
  require("./verify-small-triangulations.js");

const maxOrder = Number(process.argv[2] ?? 18);
const expectedCounts = [1, 0, 1, 1, 3, 4, 12, 23, 73, 191];
const coefficients = (n, edges) => shift(n, independentPartitionCounts(n, edges), 3);

function inducedFourCycleCount(graph) {
  // Each induced square has two unordered pairs of opposite vertices.
  let oppositePairs = 0;
  for (let u = 0; u < graph.length; u++) {
    for (let v = u + 1; v < graph.length; v++) {
      if (graph[u].has(v)) continue;
      const common = [...graph[u]].filter(w => graph[v].has(w));
      for (let i = 0; i < common.length; i++) {
        for (let j = 0; j < i; j++) {
          if (!graph[common[i]].has(common[j])) oppositePairs++;
        }
      }
    }
  }
  return oppositePairs / 2;
}

for (const [order, graphs] of Object.entries(enumerateSmallTriangulations(maxOrder))) {
  const n = Number(order);
  const d = n - 3;
  assert.equal(graphs.length, expectedCounts[n - 12]);
  for (const edges of graphs) {
    const p = coefficients(n, edges);
    const w = p.slice(0, -1).map((v, j) =>
      BigInt(d - j) * v - BigInt(j + 1) * p[j + 1]);
    assert.equal(w[d - 1], 0n);
    assert.equal(w[d - 2], BigInt(2 * (n - 4)));
    const squares = inducedFourCycleCount(adj(n, edges));
    assert.equal(w[d - 3], BigInt((2 * n - 22) * (n - 4) + 3 * squares + 6 * (n - 3)));
    assert(w.every(c => c >= 0n), `Slope coefficient failure: ${JSON.stringify(edges)}`);
  }
  console.log(`Order ${order}: ${graphs.length} classes passed.`);
}

const edges = antiprism(5);
const neighbors = adj(12, edges);
const initial = coefficients(12, edges);
for (let i = 0; i < edges.length; i++) {
  const [u, v] = edges[i];
  const opposite = [...neighbors[u]].filter(w => neighbors[v].has(w));
  assert.equal(opposite.length, 2);
  const flipped = coefficients(12, edges.map((e, j) => i === j ? opposite : e));
  assert.deepEqual(flipped.map((value, j) => value - initial[j]),
    [2n, 14n, 28n, 21n, 7n, 4n, 2n, 0n, 0n, 0n]);
}
console.log("Verified all 30 icosahedral edge flips.");
