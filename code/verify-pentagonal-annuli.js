"use strict";

const assert = require("node:assert/strict");
const {pentagonChecks} = require("./verify-small-pentagon-disks");

// Coefficients are in ascending powers of x = q - 4.
function add(left, right) {
  return Array.from({length: Math.max(left.length, right.length)}, (_, i) =>
    (left[i] ?? 0n) + (right[i] ?? 0n));
}

function multiply(left, right) {
  const product = Array(left.length + right.length - 1).fill(0n);
  for (let i = 0; i < left.length; i++) {
    for (let j = 0; j < right.length; j++) {
      product[i + j] += left[i] * right[j];
    }
  }
  return product;
}

function scale(polynomial, factor) {
  return polynomial.map(coefficient => coefficient * BigInt(factor));
}

function subtract(left, right) {
  return add(left, scale(right, -1));
}

function power(base, exponent) {
  let result = [1n];
  for (let i = 0; i < exponent; i++) result = multiply(result, base);
  return result;
}

function certifyNonnegative(polynomial) {
  // A negative multiple of x^k is bounded below by the same multiple
  // of x^(k - 1) on 0 <= x <= 1.
  const bound = polynomial.slice();
  for (let i = bound.length - 1; i > 0; i--) {
    if (bound[i] < 0n) {
      bound[i - 1] += bound[i];
      bound[i] = 0n;
    }
  }
  assert(bound.every(coefficient => coefficient >= 0n), polynomial.join(", "));
}

const rim = [0, 1, 2, 3, 4];

function visitInnerPatterns(outer, orientation, collect) {
  const fixedColors = new Set(outer).size;
  function visit(inner, newColors, weight) {
    const i = inner.length;
    if (i === outer.length) {
      collect(inner, weight);
      return;
    }
    const previous = (i + 4) % 5;
    const neighbors = [outer[i]];
    if (orientation & (1 << i)) neighbors.push(outer[(i + 1) % 5]);
    if (!(orientation & (1 << previous))) neighbors.push(outer[previous]);
    for (let color = 0; color <= fixedColors + newColors; color++) {
      if (neighbors.includes(color) ||
          color === inner.at(-1) || (i === 4 && color === inner[0])) continue;
      if (color === fixedColors + newColors) {
        const available = [BigInt(4 - fixedColors - newColors), 1n];
        visit([...inner, color], newColors + 1, multiply(weight, available));
      } else {
        visit([...inner, color], newColors, weight);
      }
    }
  }
  visit([], 0, [1n]);
}

function countInnerPatterns(outer) {
  const counts = [[0n], [0n], [0n]];
  visitInnerPatterns(outer, 31, (inner, weight) => {
    const index = 5 - new Set(inner).size;
    counts[index] = add(counts[index], weight);
  });
  return counts;
}

// Use coordinates (a, z), where a fixes five distinct rim colors,
// b fixes a four-color pattern and z = 5b - 3a.
function transferRow(outer) {
  const [five, four, three] = countInnerPatterns(outer);
  return [add(add(scale(five, 5), scale(four, 3)), three), add(four, scale(three, 2))];
}

const rowA = transferRow([0, 1, 2, 3, 4]);
const rowB = transferRow([0, 1, 0, 2, 3]);
const rowZ = rowB.map((entry, index) => subtract(scale(entry, 5), scale(rowA[index], 3)));
const matrix = [rowA, rowZ]; // Five times the transfer matrix.
assert(matrix.flat().every(entry => entry.every(coefficient => coefficient >= 0n)));

const s = [1n, 1n];
const s5 = power(s, 5);
for (let j = 0; j < 2; j++) {
  // The quantities M = a + z/s and C = a + 2z each gain a factor s^5.
  const m = add(multiply(s, rowA[j]), rowZ[j]);
  certifyNonnegative(subtract(m, scale(j === 0 ? multiply(s, s5) : s5, 5)));
  const c = add(rowA[j], scale(rowZ[j], 2));
  certifyNonnegative(subtract(c, scale(s5, j === 0 ? 5 : 10)));
}

// A wheel begins with a = q - 5 and z = 2q - 5. Add one annulus.
const wheel = [[-1n, 1n], [3n, 2n]];
const initial = matrix.map(row => {
  const scaled = add(multiply(row[0], wheel[0]), multiply(row[1], wheel[1]));
  assert(scaled.every(coefficient => coefficient % 5n === 0n));
  return scaled.map(coefficient => coefficient / 5n);
});
assert(initial.flat().every(coefficient => coefficient >= 0n));
const [a, z] = initial;
// The central vertex and the first inner ring give r = 6.
certifyNonnegative(subtract(add(multiply(s, a), z), power(s, 7)));
certifyNonnegative(subtract(add(a, scale(z, 2)), power(s, 7)));

console.log("Five times the transfer matrix in (a, z) coordinates:");
for (const row of matrix) console.log(row.map(entry => `[${entry.join(", ")}]`).join(" "));
console.log(`Wheel plus one annulus: a = [${a}], z = [${z}].`);
console.log("Verified the base bounds and both annulus inequalities on [4, 5].");

// On a general rim use f = a + sum d_i [color_i = color_(i+2)].
function extendBoundary(boundary, orientation) {
  function response(outer) {
    let total = [0n];
    visitInnerPatterns(outer, orientation, (inner, weight) => {
      const extension = rim.reduce((sum, i) =>
        inner[i] === inner[(i + 2) % 5] ? add(sum, boundary[i + 1]) : sum, boundary[0]);
      total = add(total, multiply(weight, extension));
    });
    return total;
  }
  const allDistinct = response(rim);
  const differences = rim.map(i => {
    const outer = rim.slice();
    outer[(i + 2) % 5] = i;
    const labels = [...new Set(outer)];
    return subtract(response(outer.map(color => labels.indexOf(color))), allDistinct);
  });
  return [allDistinct, ...differences];
}

const orientations = [0, 1, 5];
const bit = (orientation, i) => (orientation >> i) & 1;
for (let layer = 0; layer < orientations.length; layer++) {
  for (const i of rim) {
    const previous = (i + 4) % 5;
    const inward = layer === 0 ? 1 : 2 + bit(orientations[layer - 1], previous) -
      bit(orientations[layer - 1], i);
    const outward = 2 + bit(orientations[layer], i) - bit(orientations[layer], previous);
    assert(2 + inward + outward >= 5);
  }
}
const generalWheel = [wheel[0], ...rim.map(() => [1n])];
const mixed = orientations.reduce(extendBoundary, generalWheel);

// At q = 161/40, x = 1/40. Evaluate a exactly over 40^16.
const numerator = mixed[0].reduce((sum, coefficient, i) =>
  sum + coefficient * 40n ** BigInt(mixed[0].length - 1 - i), 0n);
assert.equal(numerator, -100121063101525928830418639n);

const cSum = add(scale(mixed[0], 5), scale(mixed.slice(1).reduce(add, [0n]), 2));
certifyNonnegative(subtract(cSum, power(s, 17)));
console.log(`Mixed orientations ${orientations}: a(161/40) = ${numerator}/40^16.`);
console.log("Every interior vertex has degree at least five, and C >= (q-3)^17 on [4, 5].");
const [mixedA,...differences] = mixed;
const mixedB = differences.map(d => add(mixedA,d));
const {wheel:wheelCheck} = pentagonChecks(mixedA,mixedB,16);
assert(wheelCheck.every(result => result.nonnegative));
console.log("The sixteen-interior-vertex mixed annuli also pass the wheel replacement criterion.");
