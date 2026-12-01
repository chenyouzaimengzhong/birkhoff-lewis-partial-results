"use strict";

const assert = require("node:assert/strict");
const {readFileSync} = require("node:fs");
const {join} = require("node:path");
const {adj, independentPartitionCounts, shift} = require("./verify-small-triangulations");
const {graph6, triangleCount, vertexOrder, exactCoefficients, slope} = require("./search-normalized-slope");

function edges(graph) {
  return graph.flatMap((row, u) => [...row].filter(v => v > u).map(v => [u,v]));
}

function shrink(graph, remove, keep) {
  const label = v => v === remove ?
    (keep === undefined ? -1 : keep - Number(keep > remove)) :
    v - Number(v > remove);
  return adj(graph.length-1, edges(graph).map(([u,v]) => [label(u),label(v)])
    .filter(([u,v]) => u >= 0 && v >= 0 && u !== v));
}

function coefficients(graph, independent) {
  const n = graph.length;
  const {order, width} = vertexOrder(graph);
  const result = exactCoefficients(graph, order, width <= 10);
  if (independent) assert.deepEqual(result, shift(n, independentPartitionCounts(n,edges(graph)), 3));
  return result;
}

const at = (f, j) => f[j] ?? 0n;
let tested = 0;
for (const n of [12,14,15,16,17,18,19,20]) {
  const file = join(__dirname, "反例搜尋資料", `plantri-${n}.g6`);
  const inputs = readFileSync(file,"utf8").trim().split(/\r?\n/);
  let count = 0;
  for (const input of inputs) {
    const initial = graph6(input);
    const initialEdges = edges(initial);
    for (const [u,v] of initialEdges) {
      if (initial[u].size !== 5 && initial[v].size !== 5) continue;
      const common = [...initial[u]].filter(w => initial[v].has(w));
      assert.equal(common.length, 2);
      const [a,b] = common;
      if (initial[a].has(b)) continue;
      const flipped = adj(n, initialEdges.filter(([p,q]) => p !== u || q !== v).concat([[a,b]]));
      if (triangleCount(flipped) !== 2*n-4) continue;
      const z = flipped[u].size === 4 ? u : v;
      const rim = [...flipped[z]];
      const opposite = rim.flatMap((p,i) =>
        rim.slice(i+1).filter(q => !flipped[p].has(q)).map(q => [p,q]));
      assert.equal(opposite.length, 2);
      const disk = shrink(flipped,z);
      const identified = opposite.map(pair => {
        const [p,q] = pair.map(w => w - Number(w > z));
        assert(!disk[p].has(q));
        return shrink(disk,q,p);
      });
      const H = coefficients(disk,n === 12);
      const [A,B] = identified.map(g => coefficients(g,n === 12));
      const deltaTwice = H.map((c,j) => 4n*(at(A,j)+at(B,j)) + at(A,j-1)+at(B,j-1) - 2n*c);
      assert(deltaTwice.every(c => c >= 0n), JSON.stringify({n,input,u,v,opposite}));
      if (n === 12) {
        const f = coefficients(flipped,true);
        assert(f.every((c,j) => c === at(H,j-1)+at(A,j)+at(B,j)));
        assert(slope(f).every(c => c >= 0n));
      }
      count++;
    }
  }
  tested += count;
  console.log(`Order ${n}: ${count} flips passed.`);
}
assert.equal(tested,5534);
console.log("All 5,534 degree-four remainders have nonnegative coefficients.");
