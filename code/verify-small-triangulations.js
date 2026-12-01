// Run with Node.js. This checks orders 12 through 21 using exact integers.
// The polynomial tested is P_G(4+x)/[(4+x)(3+x)(2+x)] - (1+x)^(n-3).
"use strict";

function independentPartitionCounts(n, edges) {
  const nbr=Array(n).fill(0);
  for(const [u,v] of edges){nbr[u]|=1<<v;nbr[v]|=1<<u;}
  const cached=new Map([[0,[1]]]);
  function f(mask) {
    if(cached.has(mask))return cached.get(mask);
    const first=mask&-mask, root=31-Math.clz32(first), rest=mask^first;
    const p=Array(1+mask.toString(2).replace(/0/g,"").length).fill(0);
    function visit(left,remaining){
      const q=f(remaining);
      for(let k=0;k<q.length;k++)p[k+1]+=q[k];
      while(left) {
        const bit=left&-left;left^=bit;
        visit(left&~nbr[31-Math.clz32(bit)],remaining^bit);
      }
    }
    visit(rest&~nbr[root],rest);
    cached.set(mask,p);
    return p;
  }
  return f((1<<n)-1).map(c=>{if(!Number.isSafeInteger(c))throw Error("unsafe integer");return BigInt(c);});
}
function shift(n, coefficients, drop) {
  let falling=[1n], result=Array(n-drop+1).fill(0n);
  for (let k=drop;k<=n;k++) {
    for (let j=0;j<falling.length;j++) result[j]+=coefficients[k]*falling[j];
    const next=Array(falling.length+1).fill(0n);
    for(let j=0;j<falling.length;j++) { next[j]+=BigInt(4-k)*falling[j]; next[j+1]+=falling[j]; }
    falling=next;
  }
  return result;
}

function antiprism(m) {
  const e=[];
  for(let i=0;i<m;i++) {
    const a=i, an=(i+1)%m, b=m+i, bn=m+(i+1)%m;
    e.push([2*m,a],[2*m+1,b],[a,an],[b,bn],[a,b],[a,bn]);
  }
  return e;
}
function adj(n, edges) {
  const a=Array.from({length:n},()=>new Set());
  for(const [u,v] of edges) {a[u].add(v);a[v].add(u);}
  return a;
}
function refinedPair(a,b) {
  let colors = [a,b].map(g=>g.map(r=>r.size));
  for(let i=0;i<a.length;i++) {
    const mapping=new Map();
    const cols=colors.map((cs,j)=>cs.map((c,v)=>{
      const g=j?b:a;
      const key=c+':'+[...g[v]].map(w=>cs[w]).sort((x,y)=>x-y).join(',');
      if(!mapping.has(key)) mapping.set(key,mapping.size);
      return mapping.get(key);
    }));
    if(cols[0].slice().sort().join(',')!==cols[1].slice().sort().join(',')) return false;
    colors=cols;
  }
  const matched=Array(a.length).fill(-1),used=new Set();
  function match() {
    let options=null, vertex=-1;
    for(let i=0;i<a.length;i++) if(matched[i]===-1) {
      const choices=b.map((_,j)=>j).filter(j=>!used.has(j)&&colors[0][i]===colors[1][j]&&matched.every((k,l)=>k===-1||a[i].has(l)===b[j].has(k)));
      if(!options||choices.length<options.length){options=choices;vertex=i;}
      if(options.length===0)return false;
    }
    if(!options)return true;
    for(const choice of options) {
      matched[vertex]=choice;used.add(choice);
      if(match())return true;
      matched[vertex]=-1;used.delete(choice);
    }
    return false;
  }
  return match();
}
function splitSix(n,e) {
  const a=adj(n,e), next=[];
  for(let v=0;v<n;v++) {
    if(a[v].size!==6)continue;
    const neighbors=[...a[v]];
    if(neighbors.some(w=>neighbors.filter(x=>a[w].has(x)).length!==2))continue;
    const ring=[neighbors[0]];
    while(ring.length<6)ring.push(neighbors.find(w=>!ring.includes(w)&&a[ring.at(-1)].has(w)));
    for(let i=0;i<3;i++) {
      const p=ring[i],q=ring[i+3], transfer=[ring[(i+4)%6],ring[(i+5)%6]];
      next.push(e.map(([u,w])=>[u===v&&transfer.includes(w)?n:u,w===v&&transfer.includes(u)?n:w]).concat([[n,v],[n,p],[n,q]]));
    }
  }
  return next;
}

function insertPair(n,e) {
  const a=adj(n,e), faces=[], next=[];
  for(let u=0;u<n;u++)for(const v of a[u])if(v>u)for(const w of a[v])if(w>v&&a[u].has(w))faces.push([u,v,w]);
  if(faces.length!==2*n-4) return [];
  const neighbors=faces.map(f=>faces.flatMap((g,j)=>f.filter(v=>g.includes(v)).length===2?[j]:[]));
  let patches=faces.map((_,i)=>[i]);
  for(let k=1;k<4;k++) {
    const seen=new Set(), larger=[];
    for(const f of patches)for(const i of f)for(const j of neighbors[i])if(!f.includes(j)) {
      const v=[...f,j].sort((u,w)=>u-w), key=v.join(',');
      if(!seen.has(key)){seen.add(key);larger.push(v);}
    }
    patches=larger;
  }
  for(const patch of patches) {
    const incidences=new Map();
    for(const i of patch) {
      const [u,v,w]=faces[i];
      for(const [x,y] of [[u,v],[u,w],[v,w]]) {
        const key=x*n+y;
        incidences.set(key,(incidences.get(key)||0)+1);
      }
    }
    const boundary=[...incidences].filter(([_,c])=>c===1).map(([key])=>[Math.floor(key/n),key%n]);
    const nodes=[...new Set(boundary.flat())];
    if(boundary.length!==6||nodes.length!==6||new Set(patch.flatMap(i=>faces[i])).size!==6)continue;
    const link=adj(n,boundary);
    if(nodes.some(v=>link[v].size!==2))continue;
    const ring=[nodes[0]];
    while(ring.length<6) {
      const neighbor=[...link[ring.at(-1)]].find(v=>!ring.includes(v));
      if(neighbor===undefined)break;
      ring.push(neighbor);
    }
    if(ring.length!==6)continue;
    const e0=e.filter(([u,v])=>incidences.get(Math.min(u,v)*n+Math.max(u,v))!==2);
    for(let i=0;i<3;i++) {
      const ep=e0.concat([[n,n+1]]);
      for(let j=0;j<4;j++)ep.push([n,ring[(i+j)%6]],[n+1,ring[(i+3+j)%6]]);
      if(adj(n+2,ep).every(r=>r.size>=5))next.push(ep);
    }
  }
  return next;
}


function edgeFlips(n,e) {
  const a=adj(n,e), next=[];
  for(let i=0;i<e.length;i++) {
    const [u,v]=e[i];
    if(a[u].size<6||a[v].size<6)continue;
    const opp=[...a[u]].filter(w=>a[v].has(w));
    if(opp.length!==2||a[opp[0]].has(opp[1]))continue;
    next.push(e.map((edge,j)=>i===j?opp:edge));
  }
  return next;
}

function difference(n, edges) {
  const p=shift(n,independentPartitionCounts(n,edges),3), result=[];
  let choose=1n;
  for(let k=0;k<=n-3;k++) {
    result.push(p[k]-choose);
    choose=choose*BigInt(n-3-k)/BigInt(k+1);
  }
  return result;
}

// Counts from Brinkmann and McKay, Construction of planar triangulations
// with minimum degree 5, Table 1 (C4-5 column).
const expected = {12: 1, 13: 0, 14: 1, 15: 1, 16: 3, 17: 4, 18: 12, 19: 23, 20: 73, 21: 191};

function isSphereTriangulation(n, edges) {
  const graph = adj(n, edges);
  if (edges.length !== 3 * n - 6 || graph.some((row, vertex) =>
    row.has(vertex) || row.size < 5)) return false;
  if (graph.reduce((sum, row) => sum + row.size, 0) !== 2 * edges.length) return false;

  const reached = new Set([0]);
  for (const vertex of reached) {
    for (const neighbor of graph[vertex]) reached.add(neighbor);
  }
  if (reached.size !== n) return false;

  // Each collection of triangles incident to a vertex must form one cycle.
  // These cycles certify a closed connected surface of Euler characteristic 2.
  for (const row of graph) {
    const link = new Map([...row].map(u => [u, [...graph[u]].filter(v => row.has(v))]));
    if ([...link.values()].some(neighbors => neighbors.length !== 2)) return false;
    const visited = new Set([row.values().next().value]);
    for (const vertex of visited) {
      for (const neighbor of link.get(vertex)) visited.add(neighbor);
    }
    if (visited.size !== row.size) return false;
  }
  return true;
}

function enumerateSmallTriangulations(maxOrder = 21) {
  if (!Number.isInteger(maxOrder) || maxOrder < 14 || maxOrder > 21) {
    throw new RangeError("Expected a maximum order from 14 through 21");
  }
  const all = {12: [antiprism(5)], 13: [], 14: [antiprism(6)]};
  for (let n = 15; n <= maxOrder; n++) {
    const graphs = [];
    const indexed = [];
    function add(edges) {
      const graph = adj(n, edges);
      if (indexed.some(other => refinedPair(graph, other))) return;
      graphs.push(edges);
      indexed.push(graph);
    }
    for (const parent of all[n - 1]) {
      for (const edges of splitSix(n - 1, parent)) add(edges);
    }
    for (const parent of all[n - 2]) {
      for (const edges of insertPair(n - 2, parent)) add(edges);
    }
    for (const graph of graphs) {
      for (const edges of edgeFlips(n, graph)) add(edges);
    }
    all[n] = graphs.filter(edges => isSphereTriangulation(n, edges));
  }

  return all;
}

function verifySmallTriangulations() {
  for (const [order, graphs] of Object.entries(enumerateSmallTriangulations())) {
    const n = Number(order);
    if (graphs.length !== expected[n]) {
      throw new Error(`Order ${n}: found ${graphs.length} classes, expected ${expected[n]}`);
    }
    const minima = [];
    for (const graph of graphs) {
      if (!isSphereTriangulation(n, graph)) throw new Error(`Invalid triangulation at order ${n}`);
      difference(n, graph).forEach((coefficient, degree) => {
        if (coefficient < 0n) throw new Error(`Negative coefficient at order ${n}, degree ${degree}`);
        if (minima[degree] === undefined || coefficient < minima[degree]) minima[degree] = coefficient;
      });
    }
    console.log(`n=${n}: ${graphs.length} classes; coefficient minima [${minima.join(", ")}]`);
  }
}

if (require.main === module) verifySmallTriangulations();

module.exports = {adj, antiprism, independentPartitionCounts, shift, enumerateSmallTriangulations};
