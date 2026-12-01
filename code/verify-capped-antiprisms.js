"use strict";

const assert = require("node:assert/strict");

// Polynomial coefficients are in ascending powers of x = s - 1.
function add(left, right) {
  return Array.from({length: Math.max(left.length, right.length)}, (_, i) =>
    (left[i] ?? 0n) + (right[i] ?? 0n));
}

function multiply(left, right) {
  const result = Array(left.length + right.length - 1).fill(0n);
  for (let i = 0; i < left.length; i++) {
    for (let j = 0; j < right.length; j++) {
      result[i + j] += left[i] * right[j];
    }
  }
  return result;
}

function power(base, exponent) {
  let result = [1n];
  for (let i = 0; i < exponent; i++) result = multiply(result, base);
  return result;
}

function scale(factor, polynomial) {
  return polynomial.map(coefficient => factor * coefficient);
}

const x = [0n, 1n];
const s = [1n, 1n];
const s1 = [2n, 1n];
const s2 = [3n, 1n];
const j = [5n, 5n, 1n]; // s² + 3s + 1
const b = multiply(s, s);
const c = multiply(s, s1);
const traces = [[4n], x, multiply(x, x), add(power(x, 3), scale(3n, b))];

for (let k = 4; k <= 13; k++) {
  traces[k] = add(add(multiply(x, traces[k - 1]), multiply(b, traces[k - 3])),
    multiply(c, traces[k - 4]));
}

for (let k = 10; k <= 13; k++) {
  const linearTarget = multiply(multiply(s2, s1), power(s, k - 1));
  const oscillatoryTarget = scale(2n, multiply(j, power(s, k - 5)));
  const difference = add(multiply(s2, traces[k]),
    scale(-1n, add(linearTarget, oscillatoryTarget)));
  while (difference.at(-1) === 0n) difference.pop();
  const prefix = difference.slice(0, -3);
  const tail = difference.slice(-3);
  assert(prefix.every(value => value >= 0n));
  assert.deepEqual(tail.slice(1), [-2n, -1n]);
  assert(tail.reduce((sum, value) => sum + value) > 0n);
  console.log(`k=${k}: coefficients ${difference.join(", ")}`);
}

function directTrace(q, differentPoles, length) {
  const states = [];
  for (let a = 1; a < q; a++) {
    for (let b = 0; b < q; b++) {
      if (a !== b && b !== Number(differentPoles)) states.push([a, b]);
    }
  }
  const transitions = states.map(([a, b]) => states.flatMap(([c, d], index) =>
    a !== c && a !== d && b !== d ? [index] : []));
  let trace = 0n;
  for (let start = 0; start < states.length; start++) {
    let counts = Array(states.length).fill(0n);
    counts[start] = 1n;
    for (let i = 0; i < length; i++) {
      const next = Array(states.length).fill(0n);
      for (let from = 0; from < states.length; from++) {
        for (const to of transitions[from]) next[to] += counts[from];
      }
      counts = next;
    }
    trace += counts[start];
  }
  return trace;
}

for (let q = 4; q <= 8; q++) {
  const s = BigInt(q - 3);
  const r = s + 2n;
  const u = [4n, s - 1n, (s - 1n) ** 2n, (s - 1n) ** 3n + 3n * s * s];
  const waves = [2n, -1n];
  for (let k = 2; k <= 24; k++) {
    if (k >= 4) u[k] = (s - 1n) * u[k - 1] + s * s * u[k - 3] + s * (s + 1n) * u[k - 4];
    waves[k] = -waves[k - 1] - s * waves[k - 2];
  }
  for (let m = 5; m <= 12; m++) {
    const k = 2 * m;
    const same = s ** BigInt(k) + (s + 1n) * waves[k] + r * r - 3n * r + 1n;
    const different = u[k] + s * waves[k] + s * s + s - 1n;
    assert.equal(directTrace(q, false, m), same, `Equal poles at q=${q}, m=${m}`);
    assert.equal(directTrace(q, true, m), different, `Distinct poles at q=${q}, m=${m}`);
  }
}
console.log("Verified 80 fixed-pole counts by direct transfer.");
