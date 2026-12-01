"use strict";

const assert = require("node:assert/strict");
const size = 6;
const rim = Array.from({length: size}, (_, vertex) => vertex);
const diagonals = rim.flatMap(u => rim.filter(v => u + 1 < v && v - u < size - 1)
  .map(v => [u, v]));

function crosses([u, v], [x, y]) {
  return (u < x && x < v && v < y) || (x < u && u < y && y < v);
}

const patterns = [];
function enumerate(pattern, maximumLabel) {
  if (pattern.length === size) {
    if (pattern[0] !== pattern.at(-1)) patterns.push(pattern);
    return;
  }
  for (let label = 0; label <= maximumLabel + 1; label++) {
    if (label !== pattern.at(-1)) {
      enumerate([...pattern, label], Math.max(maximumLabel, label));
    }
  }
}
enumerate([0], 0);
assert.equal(patterns.length, 41);
module.exports = {rim,diagonals,patterns,crosses,polygonFaces};
if (require.main !== module) return;

const witness = new Map([
  ["010203", -434n], ["010232", -200n], ["010234", 150n],
  ["012034", -434n], ["012103", -200n], ["012131", -434n],
  ["012134", 150n], ["012304", 150n], ["012314", 975n],
  ["012321", -85n], ["012324", 470n], ["012341", 470n],
  ["012342", 975n], ["012343", 150n], ["012345", -382n],
]);

const noncrossingPatterns = patterns.filter(pattern => !diagonals.some(([u, v]) =>
  pattern[u] === pattern[v] && diagonals.some(([x, y]) =>
    pattern[x] === pattern[y] && pattern[u] !== pattern[x] && crosses([u, v], [x, y]))));
assert.deepEqual([...witness.keys()], noncrossingPatterns.map(pattern => pattern.join("")));

// The weight includes the falling factorial (9/2)_k. Scale it by 64.
const weights = patterns.map(pattern => {
  const used = Math.max(...pattern) + 1;
  let falling = 1n << BigInt(size - used);
  for (let i = 0; i < used; i++) falling *= BigInt(9 - 2 * i);
  const coefficient = noncrossingPatterns.reduce((sum, partition) =>
    sum + (partition.every((label, u) => partition.every((other, v) =>
      label !== other || pattern[u] === pattern[v])) ? witness.get(partition.join("")) : 0n), 0n);
  return falling * coefficient;
});

function distinct(pattern, vertices) {
  return new Set(vertices.map(vertex => pattern[vertex])).size;
}

function polygonFaces(chords) {
  const faces = [rim];
  for (const [u, v] of chords) {
    const index = faces.findIndex(face => face.includes(u) && face.includes(v));
    const face = faces[index];
    const [first, last] = [face.indexOf(u), face.indexOf(v)].sort((a, b) => a - b);
    faces.splice(index, 1, face.slice(first, last + 1), face.slice(last).concat(face.slice(0, first + 1)));
  }
  return faces;
}

let evaluated = 0;
let minimum = 0n;
function check(chords, equalities, spokes) {
  const value = patterns.reduce((sum, pattern, index) => {
    const compatible = chords.every(([u, v], position) =>
      (pattern[u] === pattern[v]) === Boolean(equalities & (1 << position)));
    if (!compatible) return sum;
    const multiplier = spokes === null ? 4n : 2n * BigInt(9 - 2 * distinct(pattern, spokes));
    return sum + weights[index] * multiplier;
  }, 0n);
  assert(value >= 0n, JSON.stringify({chords, equalities, spokes}));
  if (evaluated === 0 || value < minimum) minimum = value;
  evaluated++;
}

function checkChordSets(start, chords) {
  const faces = polygonFaces(chords);
  for (let equalities = 0; equalities < 1 << chords.length; equalities++) {
    check(chords, equalities, null);
    for (const face of faces) {
      for (let mask = 0; mask < 1 << face.length; mask++) {
        const spokes = face.filter((_, i) => mask & (1 << i));
        check(chords, equalities, spokes);
      }
    }
  }
  for (let i = start; i < diagonals.length; i++) {
    if (chords.every(chord => !crosses(chord, diagonals[i]))) {
      checkChordSets(i + 1, [...chords, diagonals[i]]);
    }
  }
}
checkChordSets(0, []);

const adjacentFive = patterns.reduce((sum, pattern, index) => {
  const first = BigInt(9 - 2 * distinct(pattern, [0, 1, 2, 3]));
  const second = BigInt(9 - 2 * distinct(pattern, [0, 3, 4, 5]));
  const both = BigInt(9 - 2 * distinct(pattern, rim));
  return sum + weights[index] * (first * second - 2n * both);
}, 0n);
assert.equal(adjacentFive, -24666390n);
console.log(`At q=9/2, ${evaluated} cap evaluations have minimum ${minimum}/256.`);
console.log(`Adjacent-five cap: ${adjacentFive}/256.`);
