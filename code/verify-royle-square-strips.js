"use strict";

const assert = require("node:assert/strict");

function evaluate(coefficients, x) {
  return coefficients.reduceRight((value, c) => value * x + BigInt(c), 0n);
}

// Royle, arXiv:math/0511304, Table 1: factors left after removing
// (q)_5 from column 1 and (q)_4 (q-3) from column 4, highest degree first.
const capTwo = [1,-28,362,-2846,15036,-55448,142716,-246724,258889,-124884];
const capFour = [1,-34,538,-5246,35148,-170548,613920,-1645010,3222645,-4397342,3753346,-1511254];
function translateToFour(descending) {
  let polynomial = [BigInt(descending[0])];
  for (const coefficient of descending.slice(1)) {
    const next = [BigInt(coefficient), ...polynomial];
    polynomial.forEach((c, i) => next[i] += 4n * c);
    polynomial = next;
  }
  return polynomial;
}

const two = translateToFour(capTwo);
assert(two.every(c => c >= 0n));
const four = translateToFour(capFour);
let choose = 1n;
const surplus = four.map((c, j) => {
  const diff = c - choose;
  choose = choose * BigInt(11 - j) / BigInt(j + 1);
  return diff;
});
assert.deepEqual(surplus, [17n,119n,359n,688n,932n,818n,462n,194n,37n,3n,-1n,0n]);

const matrix = [
  [[2,5,4,1], [0,0,2,3,1]],
  [[0,1,2,1], [2,8,8,3,1]],
];

// Independently reconstruct the two rows by enumerating actual colorings
// of one annulus with its outer colors fixed. Four inner vertices give
// degree at most four, so five distinct arguments determine every entry.
function twiceTransferRow(q, outer) {
  const row = [0n, 0n];
  function visit(inner) {
    const i = inner.length;
    if (i === 4) {
      const distinct = new Set(inner).size;
      row[0] += BigInt(4 - distinct);
      row[1] += BigInt(distinct - 2);
      return;
    }
    for (let c = 0; c < q; c++) {
      if (c === outer[i] || c === outer[(i+1)%4] ||
          c === inner.at(-1) || (i === 3 && c === inner[0])) continue;
      visit([...inner, c]);
    }
  }
  visit([]);
  return row;
}
for (let q = 4; q <= 8; q++) {
  const x = BigInt(q - 4);
  for (const [i, outer] of [[0, [0,1,0,1]], [1, [0,1,2,3]]]) {
    assert.deepEqual(twiceTransferRow(q, outer), matrix[i].map(p => 2n * evaluate(p, x)));
  }
}
// Check both columns of the growth identity after clearing the factor s.
// The resulting polynomials have degree at most five.
for (let x = 0n; x <= 5n; x++) {
  const s = 1n + x;
  const [[a,b],[c,d]] = matrix.map(row => row.map(p => evaluate(p, x)));
  assert.equal(a + s*c - s**4n, s*s);
  assert.equal(b + s*d - s**5n, s*(1n + 2n*x)**2n);
}

// The degree-four slope remainder has the sign of D = beta*E - alpha*F.
// In the annulus, beta*D' = U*D + N*F. Check the two polynomials
// of degree at most eight at nine arguments.
const U = [20,62,70,34,6];
const N = [0,0,140,390,408,200,46,4];
for (let x = 0n; x <= 8n; x++) {
  const s = x+1n;
  const alpha = x*(s+1n), beta = s*s+4n*s+5n;
  const [[a,b],[c,d]] = matrix.map(row => row.map(p => evaluate(p,x)));
  const u = beta*a-alpha*c;
  assert.equal(u,evaluate(U,x));
  assert.equal(alpha*u+beta*(beta*b-alpha*d),evaluate(N,x));
}
// The starting cap gives D of degree at most fourteen.
const startingD = [0,284,2458,9014,19072,26984,27870,21714,12668,5472,1736,386,54,4];
for (let x = 0n; x <= 14n; x++) {
  const s = x+1n;
  const E = x*s*(s+1n)*evaluate(two,x), F = s*evaluate(four,x);
  assert.equal((s*s+4n*s+5n)*E-x*(s+1n)*F,evaluate(startingD,x));
}

// Compare a row's entry ratio with L=(1-x)/(3+x) and U=(8-x)/(4+x).
// Positive determinant makes the ratio after transfer increasing in
// the starting ratio. The boundary polynomials certify invariance.
for (let x = 0n; x <= 8n; x++) {
  const s = x+1n;
  const [[a,b],[c,d]] = matrix.map(row => row.map(p => evaluate(p,x)));
  const ratioDifference = (num,den) => den*(a*num+c*den)-num*(b*num+d*den);
  assert.equal(a*d-b*c,evaluate([4,26,64,78,50,16,2],x));
  assert.equal(ratioDifference(1n-x,3n+x),evaluate([0,0,16,28,16,4],x));
  assert.equal(ratioDifference(8n-x,4n+x),evaluate([0,-80,-228,-204,-44,12],x));
  assert.equal((3n+x)*(s+1n)-(1n-x)*s*s,evaluate([5,4,2,1],x));
  assert.equal((4n+x)*(s+1n)-(8n-x)*s*s,evaluate([0,-9,-5,1],x));
}

function derivativeAt(polynomial,x) {
  return evaluate(polynomial.slice(1).map((c,j) => BigInt(j+1)*c),x);
}
const lowerBase = [172,1556,5600,11616,16998,18224,13274,6464,2244,480,48,-4];
const upperBase = [16,948,7092,22448,39072,42786,32434,17528,6280,1364,168,-12];
for (let x = 0n; x <= 13n; x++) {
  const s = x+1n;
  const eFactor = x*s*(s+1n);
  const wE = 12n*eFactor*evaluate(two,x) -
    s*((3n*x*x+6n*x+2n)*evaluate(two,x) + eFactor*derivativeAt(two,x));
  const wF = 11n*s*evaluate(four,x)-s*s*derivativeAt(four,x);
  assert.equal((3n+x)*wF+(1n-x)*wE,evaluate(lowerBase,x));
  assert.equal((4n+x)*wF+(8n-x)*wE,evaluate(upperBase,x));
}
console.log("Checked both cap polynomials and the entire one-layer matrix.");
console.log("Verified the degree-four slope remainder for the cap and its propagation through every layer.");
console.log("Verified the ratio interval and base derivative certificates for all Royle strips.");
