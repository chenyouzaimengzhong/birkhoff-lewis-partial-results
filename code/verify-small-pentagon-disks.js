"use strict";

const assert = require("node:assert/strict");
const {readFileSync} = require("node:fs");
const {join} = require("node:path");
const {graph6, intervalSign} = require("./search-normalized-slope");
const {classCounts, componentsOutsideRim, fixedColorExtension} = require("./verify-small-square-disks");

function* members(mask) {
  while (mask) {
    const bit = mask & -mask;
    yield 31-Math.clz32(bit);
    mask ^= bit;
  }
}

function* inducedPentagons(graph) {
  const masks = graph.map(row => [...row].reduce((mask,v) => mask | (1<<v),0));
  for (let a = 0; a < graph.length; a++) {
    const above = ~((1<<(a+1))-1);
    for (const b of members(masks[a] & above)) {
      for (const c of members(masks[b] & above & ~masks[a])) {
        for (const d of members(masks[c] & above & ~(masks[a] | masks[b]))) {
          const last = masks[d] & masks[a] & ~((1<<(b+1))-1) & ~(masks[b] | masks[c]);
          for (const e of members(last)) yield [a,b,c,d,e];
        }
      }
    }
  }
}

function linear(polynomials,weights) {
  return Array.from({length:Math.max(...polynomials.map(p => p.length))}, (_,j) =>
    polynomials.reduce((v,p,i) => v+BigInt(weights[i])*(p[j]??0n),0n));
}

function coefficientsOfOnePlusX(degree) {
  const coefficients = [1n];
  for (let j = 0; j < degree; j++) {
    coefficients.push(coefficients[j]*BigInt(degree-j)/BigInt(j+1));
  }
  return coefficients;
}

function sign(poly) {
  if (poly.every(c => c >= 0n)) return {nonnegative:true};
  return intervalSign(poly);
}

function clearWheelWeight(form,a,coefficient) {
  // (1-x) * form + coefficient(x) * a.
  return linear([form,[0n,...form],a,[0n,...a]],[1,-1,...coefficient]);
}

function pentagonChecks(a,b,r) {
  const linearForms = b.map(form => ({form,c:[0,1]}));
  for (let i = 0; i < 5; i++) {
    const j = (i+1)%5;
    linearForms.push({form:linear([b[i],b[j],a],[1,1,-1]),c:[1,1]});
  }
  for (let mask = 1; mask < 32; mask++) {
    const subset = [...members(mask)];
    if (subset.length < 3) continue;
    linearForms.push({form:linear([a,...subset.map(i => b[i])],
      [2-subset.length,...Array(subset.length).fill(1)]),c:[subset.length-2,2]});
  }
  const rawCone = linearForms.map(({form}) => sign(form));
  const target = coefficientsOfOnePlusX(r+1);
  const massForm = linear([[0n,...a],a,...b,target],[1,-2,1,1,1,1,1,-1]);
  const mass = sign(massForm);
  return {
    cone:[sign(a),...rawCone], mass,
    wheel:[...rawCone,mass,
      ...linearForms.map(({form,c}) => sign(clearWheelWeight(form,a,c))),
      sign(clearWheelWeight(massForm,a,[1,0]))],
  };
}

module.exports = {pentagonChecks};
if (require.main !== module) return;

const stats = new Map();
for (let n = 13; n <= 26; n++) {
  const file = join(__dirname,"反例搜尋資料",`plantri-${n}.g6`);
  const lines = readFileSync(file,"utf8").trim().split(/\r?\n/).filter(Boolean);
  assert.equal(lines.length,classCounts[n-12]);
  const count = {instances:0,coneFailures:0,massFailures:0,wheelFailures:0,unresolved:0};
  for (const line of lines) {
    const graph = graph6(line);
    for (const rim of inducedPentagons(graph)) {
      const sides = componentsOutsideRim(graph,rim);
      assert.equal(sides.length,2);
      for (let side = 0; side < 2; side++) {
        const interior = sides[side], r = interior.length;
        if (r < 2 || sides[1-side].length !== 6) continue;
        count.instances++;
        const labels = [0,1,2,3,4];
        const a = fixedColorExtension(graph,rim,interior,labels);
        const b = labels.map(i => {
          const colors = labels.slice();
          colors[(i+2)%5] = i;
          return fixedColorExtension(graph,rim,interior,colors);
        });
        const {cone,mass,wheel} = pentagonChecks(a,b,r);
        const badCone = cone.find(result => result.negativeAt);
        const badWheel = wheel.findIndex(result => result.negativeAt);
        const unresolved = [...cone,...wheel].some(result => result.unresolved);
        if (unresolved) count.unresolved++;
        if (badCone) count.coneFailures++;
        if (mass.negativeAt) count.massFailures++;
        if (badWheel >= 0) count.wheelFailures++;
        if ((badWheel >= 0 && count.wheelFailures === 1) ||
            (mass.negativeAt && count.massFailures === 1) || unresolved) {
          console.log(JSON.stringify({n,r,line,rim,interior,badCone,mass,badWheel,witness:wheel[badWheel],
            a:a.map(String),b:b.map(p => p.map(String))}));
        }
      }
    }
  }
  stats.set(n-11,count);
  console.log(JSON.stringify({r:n-11,...count}));
}
console.log(JSON.stringify(Object.fromEntries(stats)));
const totals = [...stats.values()].reduce((acc,count) => ({
  instances:acc.instances+count.instances,
  coneFailures:acc.coneFailures+count.coneFailures,
  massFailures:acc.massFailures+count.massFailures,
  wheelFailures:acc.wheelFailures+count.wheelFailures,
  unresolved:acc.unresolved+count.unresolved,
}),{instances:0,coneFailures:0,massFailures:0,wheelFailures:0,unresolved:0});
assert.deepEqual(totals,{instances:35958,coneFailures:5040,massFailures:0,wheelFailures:0,unresolved:0});
console.log(JSON.stringify({totals}));
