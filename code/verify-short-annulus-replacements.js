"use strict";

const assert = require("node:assert/strict");
const {adj} = require("./verify-small-triangulations");
const {fixedColorExtension} = require("./verify-small-square-disks");
const {pentagonChecks} = require("./verify-small-pentagon-disks");
const {intervalSign} = require("./search-normalized-slope");

const vertices = n => Array.from({length:n}, (_,i) => i);
function cycle(n,start) {
  return vertices(n).map(i => [start+i,start+(i+1)%n]);
}
function diagonal(n,i,start) {
  return [start+i,start+(i+2)%n];
}
function generators(n) {
  if (n === 3) return [{type:"triangle", r:0}];
  const index = vertices(n === 4 ? 2 : 5);
  const caps = index.flatMap(i => [{type:"fill",i,r:0},{type:"merge",i,r:-1}]);
  if (n === 5) caps.push({type:"wheel",r:1});
  return caps;
}

function* annuli(inner,outer) {
  const length = inner+outer;
  for (let mask = 0; mask < 1<<length; mask++) {
    const word = mask.toString(2).padStart(length,"0");
    if (word.replace(/0/g,"").length !== inner) continue;
    if ([...word].some((_,j) => word > word.slice(j)+word.slice(0,j))) continue;
    let i = 0, j = 0;
    const edges = [];
    for (const letter of word) {
      edges.push([outer+i%inner,j%outer]);
      if (letter === "1") i++;
      else j++;
    }
    if (new Set(edges.map(edge => edge.join(","))).size !== length) continue;
    yield {word,edges:[...cycle(outer,0),...cycle(inner,outer),...edges]};
  }
}

function withCap(inner,outer,annulus,cap) {
  const edges = annulus.edges.slice();
  if (cap.type === "fill") {
    edges.push(diagonal(inner,cap.i,outer));
    if (inner === 5) edges.push(diagonal(inner,(cap.i+2)%5,outer));
  }
  if (cap.type === "wheel") {
    for (const i of vertices(inner)) edges.push([outer+i,outer+inner]);
  }
  if (cap.type === "merge") {
    const [keep,drop] = diagonal(inner,cap.i,outer).sort((a,b) => a-b);
    const label = v => (v === drop ? keep : v)-Number(v>drop);
    return adj(inner+outer-1,edges.map(([u,v]) => [label(u),label(v)]));
  }
  return adj(inner+outer+Number(cap.type === "wheel"),edges);
}

const at = (p,j) => p[j]??0n;
function nonnegative(p) {
  return p.every(c => c>=0n) || intervalSign(p).nonnegative === true;
}
function binomial(degree) {
  const p = [1n];
  for (let j = 0; j < degree; j++) p.push(p[j]*BigInt(degree-j)/BigInt(j+1));
  return p;
}
function sumTerms(terms,weights) {
  return vertices(Math.max(...terms.map(p=>p.length))).map(j =>
    terms.reduce((total,p,i)=>total+BigInt(weights[i])*at(p,j),0n));
}

function certified(f,outer,r,requireMass = true) {
  const rim = vertices(outer);
  const a = f(rim);
  if (outer === 3) {
    return nonnegative(requireMass ? sumTerms([a,binomial(r)],[1,-1]) : a);
  }
  const b = vertices(outer === 4 ? 2 : 5).map(i => {
    const pattern = rim.slice();
    pattern[(i+2)%outer] = i;
    return f(pattern);
  });
  if (outer === 5) return pentagonChecks(a,b,r).wheel.every(result => result.nonnegative);
  const e = f([0,1,0,1]);
  assert(sumTerms([a,e,...b],[1,1,-1,-1]).every(c=>c===0n));
  return [a,...b,e].every(nonnegative) &&
    (!requireMass || nonnegative(sumTerms([a,[0n,...a],e,binomial(r+1)],[1,1,1,-1])));
}

const stats = [];
for (const inner of [3,4,5]) {
  for (const outer of [3,4,5]) {
    const cases = [...annuli(inner,outer)];
    const caps = generators(inner);
    const failures = [];
    for (const annulus of cases) {
      for (const cap of caps) {
        const graph = withCap(inner,outer,annulus,cap);
        const r = graph.length-outer;
        assert.equal(r,inner+cap.r);
        const f = colors => fixedColorExtension(graph,vertices(outer),vertices(r).map(i=>outer+i),colors);
        if (!certified(f,outer,r)) failures.push({word:annulus.word,cap});
      }
    }
    stats.push({inner,outer,annuli:cases.length,caps:caps.length,failures:failures.length});
    console.log(JSON.stringify({...stats.at(-1),firstFailure:failures[0]}));
  }
}

function* sharedPathStrips(p,t) {
  const length = p+t-2;
  for (let mask = 0; mask < 1<<length; mask++) {
    const word = length === 0 ? "" : mask.toString(2).padStart(length,"0");
    if (word.replace(/0/g,"").length !== p-1) continue;
    const contacts = vertices(p).map(() => []);
    let i = 0, j = 0;
    contacts[i].push(j);
    for (const step of word) {
      if (step === "1") i++;
      else j++;
      contacts[i].push(j);
    }
    yield {word,contacts};
  }
}

function capValue(cap,colors) {
  const n = colors.length;
  const equal = i => colors[i] === colors[(i+2)%n];
  if (cap.type === "wheel") return [BigInt(4-new Set(colors).size),1n];
  if (cap.type === "merge") return [equal(cap.i) ? 1n : 0n];
  if (cap.type === "fill" && (equal(cap.i) || (n === 5 && equal((cap.i+2)%5)))) return [0n];
  return [1n];
}

function shiftedResponse(shared,strip,cap,colors) {
  const labels = [...new Set(colors)];
  const named = colors.map(c => labels.indexOf(c));
  const old = named.slice(0,shared);
  const kept = old.length;
  const result = Array(strip.contacts.length+2).fill(0n);
  function collect(weight) {
    const value = capValue(cap,old);
    weight.forEach((c,j) => value.forEach((v,k) => { result[j+k] += c*v; }));
  }
  function visit(nextColor,weight) {
    const i = old.length-kept;
    if (i === strip.contacts.length) { collect(weight); return; }
    const blocked = new Set(strip.contacts[i].map(j => named[shared+j]));
    blocked.add(old.at(-1));
    if (i === strip.contacts.length-1) blocked.add(old[0]);
    for (let c = 0; c <= nextColor; c++) {
      if (blocked.has(c)) continue;
      const fresh = c === nextColor;
      const factor = BigInt(4-nextColor);
      const nextWeight = fresh ? [...weight,0n].map((v,j) => factor*v+at(weight,j-1)) : weight;
      old.push(c);
      visit(nextColor+Number(fresh),nextWeight);
      old.pop();
    }
  }
  visit(labels.length,[1n]);
  while (result.length > 1 && result.at(-1) === 0n) result.pop();
  return result;
}

let stripCases = 0;
const stripFailures = [];
for (const inner of [3,4,5]) {
  for (const outer of [3,4,5]) {
    for (let shared = 2; shared < Math.min(inner,outer); shared++) {
      const p = inner-shared, t = outer-shared;
      for (const strip of sharedPathStrips(p,t)) {
        for (const cap of generators(inner)) {
          stripCases++;
          const f = colors => shiftedResponse(shared,strip,cap,colors);
          if (!certified(f,outer,p+cap.r)) stripFailures.push({inner,outer,shared,word:strip.word,cap});
        }
      }
    }
  }
}
console.log(JSON.stringify({stripCases,stripFailures:stripFailures.length,firstStripFailure:stripFailures[0]}));

let extensionCases = 0, closingCases = 0, vanishing = 0;
for (const n of [3,4]) {
  for (const cap of generators(n)) {
    const extend = colors => colors[0] === colors[n-1] ? [0n] : capValue(cap,colors.slice(0,-1));
    assert(certified(extend,n+1,cap.r));
    extensionCases++;
  }
}
for (const n of [4,5]) {
  for (const cap of generators(n)) {
    const close = colors => shiftedResponse(n-1,{contacts:[[]]},cap,colors);
    assert(certified(close,n-1,cap.r+1,false));
    if (!certified(close,n-1,cap.r+1)) {
      const neighborPair = cap.i === n-2 || (n === 4 && cap.i === 0);
      assert(cap.type === "merge" && neighborPair);
      vanishing++;
    }
    closingCases++;
  }
}
assert.deepEqual(stats.map(row=>row.annuli),[3,4,6,4,9,13,6,13,25]);
assert(stats.every(row=>row.failures===0));
assert.equal(stats.reduce((sum,row)=>sum+row.annuli*row.caps,0),601);
assert.equal(stripCases,189);
assert.deepEqual(stripFailures,[]);
assert.deepEqual({extensionCases,closingCases,vanishing},{extensionCases:5,closingCases:15,vanishing:2});
console.log(JSON.stringify({extensionCases,closingCases,vanishing}));
