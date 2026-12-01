"use strict";

const assert = require("node:assert/strict");
const {adj, antiprism, independentPartitionCounts, shift} = require("./verify-small-triangulations");

const n = 12;
const icosahedron = antiprism(5);
const graph = adj(n, icosahedron);

function fixedExtension(edges, equalPairs, distinctPairs, boundaryColors) {
  const representatives = Array.from({length: n}, (_, vertex) => vertex);
  for (const [u, v] of equalPairs) representatives[v] = u;
  const labels = [...new Set(representatives)];
  const quotient = [...edges, ...distinctPairs].map(([u, v]) =>
    [labels.indexOf(representatives[u]), labels.indexOf(representatives[v])]);
  assert(quotient.every(([u, v]) => u !== v));
  const counts = independentPartitionCounts(labels.length, quotient);
  assert(counts.slice(0, boundaryColors).every(count => count === 0n));
  return shift(labels.length, counts, boundaryColors);
}

const baseline = [1n, 8n, 28n, 56n, 70n, 56n, 28n, 8n, 1n]; // (1+x)^8
let lowestResidual = null;
for (const [u, v] of icosahedron) {
  const rimDiagonal = [u, v];
  const otherDiagonal = [...graph[u]].filter(w => graph[v].has(w));
  assert.equal(otherDiagonal.length, 2);
  assert(!graph[otherDiagonal[0]].has(otherDiagonal[1]));
  const patch = icosahedron.filter(([a, b]) => !(a === u && b === v));
  const a = fixedExtension(patch, [], [rimDiagonal, otherDiagonal], 4);
  const b = fixedExtension(patch, [rimDiagonal], [otherDiagonal], 3);
  const c = fixedExtension(patch, [otherDiagonal], [rimDiagonal], 3);
  const d = fixedExtension(patch, [rimDiagonal, otherDiagonal], [], 2);
  assert(a.every((value, i) => value + d[i] === b[i] + c[i]));

  for (const extension of [a, b, c, d]) {
    const residual = extension.map((value, i) => value - baseline[i]);
    // Replacing x^j by x^i for a negative coefficient and i < j
    // gives a lower bound on 0 <= x <= 1.
    for (let i = residual.length - 1; i > 0; i--) {
      if (residual[i] < 0n) {
        residual[i - 1] += residual[i];
        residual[i] = 0n;
      }
    }
    assert(residual.every(value => value >= 0n));
    if (lowestResidual === null || residual[0] < lowestResidual) lowestResidual = residual[0];
  }
}
console.log(`Verified four boundary patterns for all ${icosahedron.length} edge deletions.`);
console.log(`Every extension is at least (q-3)^8 + ${lowestResidual} on [4, 5].`);
