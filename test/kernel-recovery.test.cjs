// Run with Node.js 18 or later. All character and lattice arithmetic is exact.
'use strict';
const assert = require('node:assert/strict');

const maxSource = 4;
const maxTarget = maxSource + 2;
const parity = n => n % 2 ? -1n : 1n;

function gcd(a, b) {
  return b === 0 ? a : gcd(b, a % b);
}

// Exponents of eigenvalues are fractions modulo 1. Every orbit of degree d
// under x -> -2x has denominator dividing |(-2)^d - 1|.
function eigenvalueOrbits(bound) {
  const orders = Array.from({length: bound}, (_, i) => Math.abs((-2) ** (i + 1) - 1));
  const modulus = orders.reduce((a,b) => a * b / gcd(a,b), 1);
  const orbits = [], index = new Map();
  for (const order of orders) {
    for (let j = 0; j < order; j++) {
      const start = j * (modulus / order);
      if (index.has(start)) continue;
      const orbit = {start, degree: 0};
      let x = start;
      do {
        index.set(x, orbits.length);
        orbit.degree++;
        x = (modulus - (2 * x) % modulus) % modulus;
      } while (x !== start);
      orbits.push(orbit);
    }
  }
  for (const o of orbits) o.inverse = index.get((modulus - o.start) % modulus);
  return {orbits, index, modulus};
}

function partitions(n, max = n) {
  if (n === 0) return [[]];
  const result = [];
  for (let i = Math.min(n,max); i > 0; i--) {
    for (const tail of partitions(n-i, i)) result.push([i, ...tail]);
  }
  return result;
}

function wallTypes(orbits, bound) {
  const lists = Array.from({length: bound+1}, () => []);
  function extend(i, rank, parts) {
    if (i === orbits.length) {
      lists[rank].push({rank, parts});
      return;
    }
    const degree = orbits[i].degree;
    for (let size = 0; rank + size*degree <= bound; size++) {
      for (const p of partitions(size)) extend(i+1,rank+size*degree,[...parts,p]);
    }
  }
  extend(0,0,[]);
  return lists;
}

function homDimension(a,b) {
  let dim = 0;
  for (const x of a) for (const y of b) dim += Math.min(x,y);
  return dim;
}

function unsignedKernel(g,h,orbits) {
  let fixed = 0;
  for (const [i,o] of orbits.entries())
    fixed += o.degree * homDimension(g.parts[i],h.parts[o.inverse]);
  return (-2n) ** BigInt(fixed);
}

function groupOrder(rank) {
  let size = 2n ** BigInt(rank*(rank-1)/2);
  for (let i = 1; i <= rank; i++) size *= 2n ** BigInt(i) - parity(i);
  return size;
}

// Wall's positive centralizer order, computed independently of Hall inversion.
function centralizer(type,orbits) {
  let size = 1n;
  for (const [i,p] of type.parts.entries()) {
    let exponent = homDimension(p,p);
    const counts = new Map();
    for (const a of p) counts.set(a, (counts.get(a) || 0) + 1);
    for (const count of counts.values()) {
      for (let j = 1; j <= count; j++) {
        const k = orbits[i].degree*j;
        size *= 2n ** BigInt(k) - parity(k);
        exponent -= j;
      }
    }
    size *= 2n ** BigInt(orbits[i].degree*exponent);
  }
  return size;
}

function gaussian(n,k,q) {
  if (k < 0 || k > n) return 0n;
  if (k === 0 || k === n) return 1n;
  return gaussian(n-1,k-1,q) + q ** BigInt(k) * gaussian(n-1,k,q);
}

// Birkhoff's subgroup-type polynomial. Duality counts quotients as well.
function quotientPolynomial(ambient, quotient, q) {
  if (quotient.some((part,i) => part > (ambient[i] || 0))) return 0n;
  let result = 1n;
  for (let j = 1; j <= (quotient[0] || 0); j++) {
    const a = ambient.filter(x => x >= j).length;
    const b = quotient.filter(x => x >= j).length;
    const next = quotient.filter(x => x > j).length;
    result *= q ** BigInt(next*(a-b)) * gaussian(a-next,b-next,q);
  }
  return result;
}

function quotientCount(type, image, orbits) {
  let count = 1n;
  for (let i = 0; i < orbits.length; i++) {
    if (!image.parts[i].length) continue;
    count *= quotientPolynomial(type.parts[i], image.parts[i], (-2n) ** BigInt(orbits[i].degree));
    if (count === 0n) break;
  }
  return count;
}

// Integral row Hermite normal form. The input rows generate a lattice of
// functions on source classes. Euclidean elimination uses only unimodular
// row operations, including the reductions above each positive pivot.
function rowHermite(input) {
  const rows = input.map(row => row.slice());
  const width = rows[0].length;
  let pivot = 0;
  function subtract(i,j,q,start) {
    for (let k = start; k < width; k++) rows[i][k] -= q*rows[j][k];
  }
  for (let j = 0; j < width && pivot < rows.length; j++) {
    const candidate = rows.findIndex((row,i) => i >= pivot && row[j] !== 0n);
    if (candidate < 0) continue;
    [rows[pivot],rows[candidate]] = [rows[candidate],rows[pivot]];
    for (let i = pivot+1; i < rows.length; i++) {
      while (rows[i][j] !== 0n) {
        subtract(i,pivot,rows[i][j]/rows[pivot][j],j);
        if (rows[i][j] !== 0n) [rows[pivot],rows[i]] = [rows[i],rows[pivot]];
      }
    }
    if (rows[pivot][j] < 0n) rows[pivot] = rows[pivot].map(x => -x);
    for (let i = 0; i < pivot; i++) {
      const value = rows[i][j], divisor = rows[pivot][j];
      let q = value/divisor;
      if (value%divisor < 0n) q--;
      subtract(i,pivot,q,j);
    }
    pivot++;
  }
  return rows.slice(0,pivot);
}

function checkEndpoint(rank, lists, orbits) {
  const sources = lists[rank];
  const columns = types => types.map(h => sources.map(g => unsignedKernel(g,h,orbits)));
  const allRanks = rowHermite(columns(lists.slice(0,rank+1).flat()));
  assert.deepEqual(rowHermite(columns(lists[2*rank])),allRanks);
  assert.equal(allRanks.length,sources.length);
  const previous = rowHermite(columns(lists[2*rank-1]));
  if (rank === 1) {
    assert.equal(previous.length,2);
    console.log('rank 1: full target lattice at 2; target 1 has rank 2 of 3');
    return;
  }
  assert.equal(previous.length,sources.length);
  const determinant = hnf => hnf.reduce((value,row,i) => value*row[i],1n);
  const index = rank === 2 ? 3n : 6n;
  assert.equal(determinant(previous),index*determinant(allRanks));
  console.log('rank %d: full target lattice at %d; target %d has index %s',
    rank,2*rank,2*rank-1,index.toString());
}

function checkRecovery(rank, lists, orbits) {
  const sources = lists[rank];
  const small = lists.slice(0,rank+1).flat();
  const kernels = small.map(h => sources.map(g => unsignedKernel(g,h,orbits)));
  const injections = [], inverses = [];
  for (const [i,h] of small.entries()) {
    const coefficients = Array(i+1).fill(0n);
    coefficients[i] = 1n;
    assert.equal(quotientCount(h,h,orbits),1n);
    for (let j = 0; j < i; j++) {
      const c = quotientCount(h,small[j],orbits);
      if (!c) continue;
      assert(small[j].rank < h.rank);
      for (let k = 0; k <= j; k++) coefficients[k] -= c*inverses[j][k];
    }
    inverses.push(coefficients);
    const injection = sources.map((_,j) => coefficients.reduce((sum,a,k) => sum+a*kernels[k][j],0n));
    injections.push(injection);
    if (h.rank !== rank) continue;
    const matching = sources.findIndex(g => orbits.every((o,j) =>
      String(h.parts[o.inverse]) === String(g.parts[j])));
    assert(matching >= 0);
    for (const [j,g] of sources.entries()) {
      const delta = j === matching ? centralizer(g,orbits) : 0n;
      assert.equal(injection[j],parity(rank)*delta);
      // Undo both signs to recover the positive class indicator with signed Weil columns.
      let signedSum = 0n;
      for (let k = 0; k <= i; k++) {
        const sign = parity(rank*small[k].rank);
        const kernel = sign*kernels[k][j];
        signedSum += parity(rank)*coefficients[k]*sign*kernel;
      }
      assert.equal(signedSum,delta);
    }
  }
  // Every higher-rank column checked here is an integral combination of the
  // low-rank injection rows, hence of the low-rank Weil columns.
  let extra = 0;
  for (const h of lists.slice(rank+1).flat()) {
    const reconstructed = Array(sources.length).fill(0n);
    for (const [i,t] of small.entries()) {
      const c = quotientCount(h,t,orbits);
      if (c) for (let j = 0; j < sources.length; j++) reconstructed[j] += c*injections[i][j];
    }
    assert.deepEqual(reconstructed,sources.map(g => unsignedKernel(g,h,orbits)));
    extra++;
  }
  const order = groupOrder(rank);
  let total = 0n;
  for (const g of sources) {
    const size = centralizer(g,orbits);
    assert.equal(order%size,0n);
    total += order/size;
  }
  assert.equal(total,order);
  console.log('rank %d: %d indicators, %d small columns, %d higher-rank columns checked',
    rank,sources.length,small.length,extra);
}

// Independently enumerate U_1 and U_2. A unit vector in F4^2 has exactly one
// nonzero entry, so U_2 consists of its diagonal and antidiagonal matrices.
const mul = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]];
function matrices(n) {
  if (n === 1) return [1,2,3].map(x => [[x]]);
  const result = [];
  for (const a of [1,2,3]) for (const b of [1,2,3])
    result.push([[a,0],[0,b]],[[0,a],[b,0]]);
  return result;
}

function matrixProduct(a,b) {
  return a.map(row => b[0].map((_,j) => row.reduce((v,x,k) => v^mul[x][b[k][j]],0)));
}
function nullity(matrix) {
  const a = matrix.map(row => row.slice());
  let rank = 0;
  for (let j = 0; j < a.length; j++) {
    const p = a.findIndex((row,i) => i >= rank && row[j]);
    if (p === -1) continue;
    [a[p],a[rank]] = [a[rank],a[p]];
    const inverse = [0,1,3,2][a[rank][j]];
    for (let k = j; k < a.length; k++) a[rank][k] = mul[inverse][a[rank][k]];
    for (let i = rank+1; i < a.length; i++) {
      const factor = a[i][j];
      for (let k = j; k < a.length; k++) a[i][k] ^= mul[factor][a[rank][k]];
    }
    rank++;
  }
  return a.length-rank;
}

function identify(matrix, types, orbitData) {
  const rank = matrix.length;
  const parts = orbitData.orbits.map(() => []);
  for (const [exponent, root] of [1,2,3].entries()) {
    const shifted = matrix.map((row,i) => row.map((x,j) => x ^ (i === j ? root : 0)));
    const eigenspace = nullity(shifted);
    const primary = nullity(matrixProduct(shifted,shifted));
    if (!eigenspace) continue;
    parts[orbitData.index.get(exponent*orbitData.modulus/3)] =
      primary > eigenspace ? [2] : Array(eigenspace).fill(1);
  }
  const type = types[rank].find(g => JSON.stringify(g.parts) === JSON.stringify(parts));
  assert(type);
  return type;
}

function checkMatrices(lists,data) {
  const examples = [];
  for (let rank = 1; rank <= 2; rank++) {
    const group = matrices(rank);
    const seen = new Set();
    for (const g of group) {
      const type = identify(g,lists,data);
      seen.add(type);
      const size = group.filter(h => String(matrixProduct(g,h)) === String(matrixProduct(h,g))).length;
      assert.equal(BigInt(size),centralizer(type,data.orbits));
      examples.push({g,type});
    }
    assert.equal(seen.size,lists[rank].length);
  }
  for (const {g,type} of examples) for (const {g:h,type:other} of examples) {
    const n = h.length, total = n*g.length;
    const shifted = Array.from({length: total},(_,i) => Array.from({length: total},(_,j) =>
      mul[g[Math.floor(i/n)][Math.floor(j/n)]][h[i%n][j%n]] ^ Number(i===j)));
    assert.equal((-2n) ** BigInt(nullity(shifted)),unsignedKernel(type,other,data.orbits));
  }
  console.log('Direct F4 matrices: %d centralizers and %d tensor kernels checked',
    examples.length,examples.length ** 2);
}

const data = eigenvalueOrbits(maxTarget);
const lists = wallTypes(data.orbits,maxTarget);
assert.deepEqual(lists.map(types => types.length),[1,3,9,24,60,141,324]);
checkMatrices(lists,data);
for (let r = 1; r <= maxSource; r++) checkRecovery(r,lists,data.orbits);
for (let r = 1; r <= 3; r++) checkEndpoint(r,lists,data.orbits);
