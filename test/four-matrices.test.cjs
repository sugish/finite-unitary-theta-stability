'use strict';
// Run with Node.js 18 or later. No packages or data files are required.
const assert = require('node:assert/strict');

// F4 = F2[alpha]/(alpha^2+alpha+1), with entries 0, 1, alpha, alpha+1.
const mul = [[0,0,0,0], [0,1,2,3], [0,2,3,1], [0,3,1,2]];
const bar = [0,1,3,2];
function square(n, entry) {
  return Array.from({length: n}, (_, i) => Array.from({length: n}, (_, j) => entry(i,j)));
}
const identity = n => square(n, (i,j) => Number(i === j));
const adjoint = a => square(a.length, (i,j) => bar[a[j][i]]);
function product(a,b) {
  return square(a.length, (i,j) => {
    let entry = 0;
    for (let k = 0; k < a.length; k++) entry ^= mul[a[i][k]][b[k][j]];
    return entry;
  });
}
function checkUnitary(a) {
  assert.deepEqual(product(adjoint(a),a), identity(a.length));
}
function directSum(blocks) {
  const matrix = identity(blocks.reduce((n, b) => n + b.length, 0));
  let offset = 0;
  for (const b of blocks) {
    for (let i = 0; i < b.length; i++) {
      for (let j = 0; j < b.length; j++) matrix[offset+i][offset+j] = b[i][j];
    }
    offset += b.length;
  }
  return matrix;
}

function hermitian(v,w) {
  return v.reduce((sum, x, i) => sum ^ mul[bar[x]][w[i]], 0);
}
function smallUnitaryGroup(n) {
  const vectors = Array.from({length: 4**n}, (_, a) =>
    Array.from({length: n}, (_, i) => (a >> (2*i)) & 3)).filter(v => hermitian(v,v) === 1);
  const group = [];
  function extend(rows) {
    if (rows.length === n) {
      group.push(rows);
      return;
    }
    for (const v of vectors) {
      if (rows.every(w => hermitian(v,w) === 0)) extend([...rows,v]);
    }
  }
  extend([]);
  return group;
}

// The input may be overwritten. Gaussian elimination uses x^-1 = bar(x) for x != 0.
function nullity(matrix) {
  const n = matrix.length;
  let rank = 0;
  for (let j = 0; j < n; j++) {
    let pivot = rank;
    while (pivot < n && matrix[pivot][j] === 0) pivot++;
    if (pivot === n) continue;
    [matrix[rank],matrix[pivot]] = [matrix[pivot],matrix[rank]];
    const inverse = bar[matrix[rank][j]];
    for (let k = j; k < n; k++) matrix[rank][k] = mul[matrix[rank][k]][inverse];
    for (let i = rank + 1; i < n; i++) {
      const c = matrix[i][j];
      for (let k = j; k < n; k++) matrix[i][k] ^= mul[c][matrix[rank][k]];
    }
    rank++;
  }
  return n - rank;
}
function tensorFixedDimension(g,h) {
  const n = h.length, dimension = g.length * n;
  const tensorMinusIdentity = square(dimension, (i,j) =>
    mul[g[Math.floor(i/n)][Math.floor(j/n)]][h[i%n][j%n]] ^ Number(i === j));
  return nullity(tensorMinusIdentity);
}
function kernel(g,h) {
  const sign = (g.length * h.length) % 2 ? -1n : 1n;
  return sign * (-2n)**BigInt(tensorFixedDimension(g,h));
}

// Character values [a,b] represent a+b*zeta_3. All character arithmetic is integral.
function addWeightedConjugate(sum,[a,b],weight) {
  sum[0] += weight * (a-b);
  sum[1] -= weight * b;
}
function liftAt(source, order, target) {
  const sum = [0n,0n], denominator = BigInt(order);
  for (const {matrix, size, value} of source) {
    addWeightedConjugate(sum, value, BigInt(size) * kernel(matrix,target));
  }
  return sum.map(x => {
    assert.equal(x % denominator, 0n);
    return x / denominator;
  });
}
// Record the terms in the Weil average before division by |U_4|. Since the
// source rank is even, the multiplier in a row of fixed dimension e is (-2)^e.
function rankFourPacket(source, target) {
  const rows = new Map();
  for (const {matrix, size, value} of source) {
    const e = tensorFixedDimension(matrix,target);
    if (!rows.has(e)) {
      rows.set(e, {fixedDimension: e, classes: 0, elements: 0, conjugateCharacterSum: [0n,0n]});
    }
    const row = rows.get(e);
    row.classes++;
    row.elements += size;
    addWeightedConjugate(row.conjugateCharacterSum, value, BigInt(size));
  }
  return [...rows.values()].sort((a,b) => a.fixedDimension-b.fixedDimension).map(row => ({
    ...row, numeratorContribution: row.conjugateCharacterSum.map(x => x * (-2n)**BigInt(row.fixedDimension)),
  }));
}

// Keys are exact base-four integers for a fixed size up to 4 by 4.
function key(matrix) {
  let result = 0;
  for (const row of matrix) for (const x of row) result = 4*result + x;
  return result;
}
function orbit(start, actions, visited) {
  const members = [start];
  visited.add(key(start));
  for (let i = 0; i < members.length; i++) {
    for (const action of actions) {
      const next = action(members[i]), index = key(next);
      if (!visited.has(index)) {
        visited.add(index);
        members.push(next);
      }
    }
  }
  return members;
}
function rankFourClasses() {
  const id = identity(4);
  const generators = [
    [id[1],id[2],id[3],id[0]],
    [id[1],id[0],id[2],id[3]],
    directSum([[[2]],identity(3)]),
    directSum([[[1,1,1],[1,2,3],[1,3,2]],[[1]]]),
  ];
  for (const g of generators) checkUnitary(g);
  const group = orbit(id, generators.map(g => x => product(x,g)), new Set());
  // This is |U_4(2)| = 2^6 (2+1)(4-1)(8+1)(16-1).
  assert.equal(group.length, 77760);
  const conjugations = generators.map(g => {
    const inverse = adjoint(g);
    return x => product(product(g,x),inverse);
  });
  const seen = new Set(), classes = [];
  for (const matrix of group) {
    if (seen.has(key(matrix))) continue;
    const size = orbit(matrix,conjugations,seen).length;
    classes.push({matrix,size});
  }
  assert.equal(classes.length, 60);
  assert.equal(seen.size, group.length);
  assert.equal(classes.reduce((total,c) => total+c.size, 0), group.length);
  return classes;
}

const chiValues = [null, [1n,0n], [0n,1n], [-1n,-1n]];
const source = smallUnitaryGroup(1).map(matrix => ({matrix, size: 1, value: chiValues[matrix[0][0]]}));
const rankTwo = smallUnitaryGroup(2).map(matrix => ({matrix, size: 1, value: liftAt(source,3,matrix)}));
const rankThree = smallUnitaryGroup(3).map(matrix => ({matrix, size: 1, value: liftAt(rankTwo,18,matrix)}));
assert.deepEqual([source.length, rankTwo.length, rankThree.length], [3,18,648]);
assert.deepEqual(liftAt(source,3,identity(2)), [1n,0n]);
assert.deepEqual(liftAt(rankTwo,18,identity(3)), [6n,0n]);
const rankFour = rankFourClasses();
for (const c of rankFour) c.value = liftAt(rankThree,648,c.matrix);
assert.deepEqual(rankFour.find(c => key(c.matrix) === key(identity(4))).value, [45n,0n]);

const fixedSpacePacket = rankFourPacket(rankFour,identity(1));
const sums = fixedSpacePacket.map(row => row.conjugateCharacterSum);
const expected = [11520n,-16920n,6210n,-855n,45n];
assert.deepEqual(fixedSpacePacket.map(row => row.fixedDimension), [0,1,2,3,4]);
assert.deepEqual(fixedSpacePacket.map(row => row.classes), [27,20,9,3,1]);
assert.deepEqual(fixedSpacePacket.map(row => row.elements), [44224,29480,3930,125,1]);
assert.deepEqual(sums, expected.map(x => [x,0n]));
for (const {matrix, value} of source) assert.deepEqual(liftAt(rankFour,77760,matrix), value);
const witness = directSum([[[1]], [[2]], [[3,3,3],[3,2,1],[3,1,2]]]);
checkUnitary(witness);
const witnessValue = liftAt(rankFour,77760,witness);
assert.deepEqual(witnessValue, [1n,1n]);
const witnessPacket = rankFourPacket(rankFour,witness);
assert.deepEqual(witnessPacket.map(row => row.fixedDimension), [0,1,2,3,4]);
assert.deepEqual(witnessPacket.map(row => row.classes), [3,8,9,15,25]);
assert.deepEqual(witnessPacket.map(row => row.elements), [15552,23760,12420,14850,11178]);
assert.deepEqual(witnessPacket.map(row => row.conjugateCharacterSum),
  [0n,-3240n,-3510n,945n,5805n].map(x => [x,x]));
assert.deepEqual(witnessPacket.map(row => row.numeratorContribution),
  [0n,6480n,-14040n,-7560n,92880n].map(x => [x,x]));
assert.deepEqual(liftAt(rankFour,77760,identity(5)), [1056n,0n]);

// Compare the exact factored dimension and its predicted valuation with the original weights.
function v3(x) {
  assert(x > 0n);
  let exponent = 0;
  while (x % 3n === 0n) { x /= 3n; exponent++; }
  return exponent;
}
for (let n = 5n; n <= 100n; n++) {
  const t = (-2n)**n;
  const numerator = sums.reduceRight((poly,[coefficient]) => poly*t + coefficient, 0n);
  assert.equal(numerator % 77760n, 0n);
  const degree = numerator / 77760n;
  assert.equal(degree*1728n, (t-1n)*(t-4n)*(t*t-14n*t+64n));
  assert.equal(v3(degree), v3(n)+v3(n-2n));
}
console.log(JSON.stringify({
  rankFourGroupOrder: 77760, rankFourConjugacyClasses: rankFour.length,
  fixedSpaceCoefficients: sums.map(([x]) => x), fixedSpacePacket,
  reverseRankOneValues: chiValues.slice(1).map(v => v.map(Number)),
  rankFiveWitness: witness, rankFiveValue: witnessValue, rankFiveWitnessPacket: witnessPacket,
  rankFiveDimension: 1056, dimensionAndValuationRange: [5,100],
}, (_, x) => typeof x === 'bigint' ? x.toString() : x, 2));
