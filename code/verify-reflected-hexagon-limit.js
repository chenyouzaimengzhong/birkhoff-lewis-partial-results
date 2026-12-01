"use strict";

const assert = require("node:assert/strict");
const {rim,diagonals,patterns,crosses,polygonFaces} = require("./verify-adjacent-five-obstruction");

// All arithmetic is at q=9/2, so s=q-3=3/2. Divide each cap response
// by s^(interior vertices minus independent boundary identifications).
// Store the resulting normalized cap vector with scale 24.
function normalizedCap(chords,equalities,spokes) {
  const representative = rim.slice();
  function root(v) {
    return representative[v] === v ? v : root(representative[v]);
  }
  let merges = 0;
  chords.forEach(([u,v],j) => {
    if (!(equalities & (1<<j))) return;
    const a = root(u), b = root(v);
    if (a !== b) {
      representative[a] = b;
      merges++;
    }
  });
  const exponent = BigInt(Number(spokes !== null)-merges);
  const timesS = exponent >= 0n ? 2n**exponent : 3n**(-exponent);
  const overS = exponent >= 0n ? 3n**exponent : 2n**(-exponent);
  return patterns.map(p => {
    if (!chords.every(([u,v],j) => (p[u] === p[v]) === Boolean(equalities & (1<<j)))) return 0n;
    const doubled = spokes === null ? 2n : BigInt(9-2*new Set(spokes.map(v=>p[v])).size);
    const numerator = 12n*doubled*timesS;
    assert.equal(numerator%overS,0n);
    return numerator/overS;
  });
}

const patternIndex = new Map(patterns.map((p,i)=>[p.join(","),i]));
function orbitSum(vector) {
  return patterns.map(p => {
    let sum = 0n;
    for (const offset of rim) {
      for (const dir of [-1,1]) {
        const tuple = rim.map(i=>p[(offset+dir*i+6)%6]);
        const labels = [...new Set(tuple)];
        const key = tuple.map(c=>labels.indexOf(c)).join(",");
        sum += vector[patternIndex.get(key)];
      }
    }
    return sum;
  });
}

const fan = [[0,2],[0,3],[0,4]];
const witnessCaps = [
  [18n,fan,5],
  [26n,[[0,2],[0,3]],2],
  [49n,fan,1],
  [7n,[[0,2],[0,3],[3,5]],1],
];
const vectors = witnessCaps.map(([,chords,eq])=>orbitSum(normalizedCap(chords,eq,null)));
// Scale 24 * 12 * 100 for the orbit average and convex weights.
const g = patterns.map((_,i)=>vectors.reduce((total,v,j)=>total+witnessCaps[j][0]*v[i],0n));
const weights = patterns.map(p => {
  const used = Math.max(...p)+1;
  let weight = 2n**BigInt(6-used);
  for (let j=0;j<used;j++) weight *= BigInt(9-2*j);
  return weight;
});
const dot = (a,b) => a.reduce((sum,v,i)=>sum+v*b[i]*weights[i],0n);
const norm = dot(g,g);
let minimum, tested = 0;
function test(chords,eq,spokes) {
  const cap = normalizedCap(chords,eq,spokes);
  if (cap.every(c=>c===0n)) return;
  const pairing = dot(g,cap);
  if (minimum === undefined || pairing < minimum) minimum = pairing;
  tested++;
}
function enumerate(chords,first) {
  const faces = polygonFaces(chords);
  for (let eq=0;eq<1<<chords.length;eq++) {
    test(chords,eq,null);
    for (const face of faces) {
      for (let mask=0;mask<1<<face.length;mask++) {
        test(chords,eq,face.filter((_,j)=>mask&(1<<j)));
      }
    }
  }
  for (let i=first;i<diagonals.length;i++) {
    if (chords.every(chord=>!crosses(chord,diagonals[i]))) {
      enumerate(chords.concat([diagonals[i]]),i+1);
    }
  }
}
enumerate([],0);
assert.equal(tested,5441);

// In unscaled coordinates, m^2 > (K*s^3) * ||g||^2. The vector
// f=(K*s^3)*g/m passes every cap lower bound, yet ||f||^2<K*s^3.
// Here K*s^3=8505/64, and the factor of 64 cancels the weight scale.
const threshold = 24n**2n * 8505n * norm;
assert(minimum>0n && minimum**2n>threshold);
console.log({tested,minimum:String(minimum),norm:String(norm),
  deficitRatio:Number(threshold)/Number(minimum**2n)});

// On the whole interval the cap coefficients below interpolate linearly
// between two nonnegative weight vectors of total 100.
const plus = (a,b) => Array.from({length:Math.max(a.length,b.length)}, (_,i)=>(a[i]??0n)+(b[i]??0n));
const scale = (p,k) => p.map(c=>c*k);
function multiply(a,b) {
  return a.reduce((p,v,i)=>plus(p,Array(i).fill(0n).concat(scale(b,v))),[0n]);
}
const {intervalSign} = require("./search-normalized-slope");
const powersOfS = [[1n],[1n,1n],[1n,2n,1n],[1n,3n,3n,1n]];
const allCaps = witnessCaps.map(([,chords,eq])=>[chords,eq]).concat([
  [[[0,2],[0,3],[3,5]],5],
  [fan,0],
]);
const exponents = [2,1,1,1,2,0];
const starts = [18n,26n,49n,7n,0n,0n];
const ends = [7n,23n,34n,15n,5n,16n];
const orbitCounts = allCaps.map(([chords,eq],j) => {
  const e = BigInt(exponents[j]);
  const divisor = 24n*3n**e/2n**e;
  return orbitSum(normalizedCap(chords,eq,null)).map(c=>{
    assert.equal(c%divisor,0n);
    return c/divisor;
  });
});

// Each row is (s+1)*(q)_j/K in powers of x=q-4, for j=2,..,6.
const scaledWeights = [[1n],[2n,1n],[2n,3n,1n],[0n,2n,3n,1n],[0n,-2n,-1n,2n,1n]];
const numerator = patterns.reduce((sum,p,i)=>{
  const vector = allCaps.reduce((acc,_,j)=>{
    const weight = [starts[j],ends[j]-starts[j]];
    return plus(acc,scale(multiply(weight,powersOfS[exponents[j]]),orbitCounts[j][i]));
  },[0n]);
  return plus(sum,multiply(scaledWeights[Math.max(...p)-1],multiply(vector,vector)));
},[0n]);
const denominator = scale(multiply(powersOfS[3],[2n,1n]),1200n**2n);
const bound = plus(scale(denominator,10n),scale(numerator,-9n));
assert.deepEqual(bound.slice(0,9),[175680n,1578672n,1210680n,-1221408n,231264n,
  1993896n,438912n,-328536n,-89208n]);
assert(bound.slice(9).every(c=>c===0n));
assert(intervalSign(bound).nonnegative);
console.log("On the full interval the interpolated exterior has squared norm at most (10/9)*K*s^3.");

// A boundary vertex of degree five yields two degree-four bonuses in the
// fan expansion. Clear s^4*(s+1) from the resulting Cauchy-Schwarz margin.
const s = powersOfS[1], s2 = powersOfS[2], s4 = multiply(s2,s2);
const sPlusOne = [2n,1n], sPlusTwo = [3n,1n];
const zTimesSPlusOne = plus(multiply(sPlusOne,
  plus(multiply(sPlusTwo,multiply(sPlusTwo,sPlusTwo)),sPlusTwo)),[1n]);
const augmented = plus(plus(multiply(s2,[5n,5n,1n]),s),[1n]);
const marginDenominator = multiply(multiply(s4,s),zTimesSPlusOne);
const margin = plus(multiply(sPlusOne,multiply(augmented,augmented)),
  scale(marginDenominator,-1n));
assert.deepEqual(margin.slice(0,8),[37n,106n,98n,-11n,-83n,-60n,-18n,-2n]);
assert(margin.slice(8).every(c=>c===0n));
const stronger = plus(scale(margin,100n),scale(marginDenominator,-1n));
assert.deepEqual(stronger,[3639n,10209n,8714n,-2811n,-9981n,-7066n,-2236n,-311n,-16n,-1n]);
// Move all negative terms to degree two. The resulting concave quadratic
// is positive at both ends, hence on the whole interval.
assert(stronger.slice(3).every(c=>c<=0n));
assert(stronger.slice(2).reduce((sum,c)=>sum+c,0n)<0n);
assert(stronger[0]>0n && stronger.reduce((sum,c)=>sum+c,0n)>0n);
console.log("Both degree-four bonuses certify a mirror ratio greater than 101/100.");

function power(polynomial,exponent) {
  let result = [1n];
  for (let i=0;i<exponent;i++) result=multiply(result,polynomial);
  return result;
}

function choose(n,k) {
  let value = 1n;
  for (let j=1;j<=k;j++) value=value*BigInt(n+1-j)/BigInt(j);
  return value;
}

// Set s=1+x/d with x in [0,1] and clear d^(2k+3). Compute the
// mirror margin with all fan branches that contain the first chord
// obtaining an additional factor s^(-2).
function fanMargin(k,d) {
  const S=[d,1n], S1=plus(S,[d]), S2=plus(S,[2n*d]), S3=plus(S,[3n*d]);
  function pathTerm(length,extra) {
    let term=[0n];
    for (let j=0;j<=Math.floor((length+1)/2);j++) {
      term=plus(term,scale(power(S,k-extra-j),choose(length+1-j,j)*d**BigInt(extra+j)));
    }
    return term;
  }
  const fanFactor=plus(pathTerm(k-3,0),pathTerm(k-5,3));
  const cycle=plus(power(S2,k),scale(S2,BigInt((-1)**k)*d**BigInt(k-1)));
  const lhs=multiply(multiply(S1,multiply(S2,S3)),multiply(fanFactor,fanFactor));
  return plus(lhs,scale(multiply(power(S,k+3),cycle),-1n));
}
for (const [k,d] of [[5,1n],[6,1n],[7,2n],[8,5n],[9,40n]]) {
  const certificate=fanMargin(k,d);
  assert(intervalSign(certificate).nonnegative);
  console.log(`The degree-five boundary bonus proves the mirror bound for k=${k} and 4 <= q <= 4+1/${d}.`);
}
