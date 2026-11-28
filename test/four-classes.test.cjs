// Run with Node.js 18 or later: node finite/check-four-classes.cjs
// Independent of the matrix enumeration in check-four-lifts.cjs.
'use strict';
const assert = require('node:assert/strict');

// Wall's parametrization: one Jordan partition on each eigenvalue orbit
// under x -> x^(-2). See https://doi.org/10.1017/S1446788700027622 .
// Source ranks are <= 4. Eigenvalue orders therefore divide 3, 9, or 15.
// Exponents modulo 45 describe all of them, with alpha represented by 15.
const eigenvalueModulus = 45;
const alphaExponent = 15;
const sourceRankLimit = 4;

function orbitRepresentative(exponent) {
  let value = exponent;
  let representative = exponent;
  let degree = 0;
  do {
    value = (eigenvalueModulus - (2 * value) % eigenvalueModulus) % eigenvalueModulus;
    representative = Math.min(representative, value);
    degree++;
  } while (value !== exponent);
  return {representative, degree};
}

function partitions(size, largest = size) {
  if (size === 0) return [[]];
  const result = [];
  for (let first = Math.min(largest, size); first > 0; first--) {
    for (const tail of partitions(size - first, first)) result.push([first, ...tail]);
  }
  return result;
}

function unitaryOrder(rank) {
  let order = 2n ** BigInt(rank * (rank - 1) / 2);
  for (let j = 1n; j <= rank; j++) order *= 2n ** j - (-1n) ** j;
  return order;
}

function block(exponent, partition) {
  const {representative, degree} = orbitRepresentative(exponent);
  const inverse = orbitRepresentative((eigenvalueModulus - exponent) % eigenvalueModulus);
  return {representative, degree, inverse: inverse.representative, partition};
}

function blockCentralizer({degree, partition}) {
  // If lambda' is the transpose partition, sum_i (lambda'_i)^2
  // equals sum_{a,b in lambda} min(a,b), counting ordered pairs.
  let exponent = 0;
  for (const a of partition) for (const b of partition) exponent += Math.min(a,b);
  const multiplicities = new Map();
  for (const a of partition) multiplicities.set(a, (multiplicities.get(a) || 0) + 1);
  let factors = 1n;
  for (const count of multiplicities.values()) {
    for (let j = 1; j <= count; j++) {
      const power = BigInt(degree * j);
      factors *= 2n ** power - (-1n) ** power;
      exponent -= j;
    }
  }
  return factors * 2n ** BigInt(degree * exponent);
}

function sourceClasses() {
  const orbits = [];
  for (let x = 0; x < eigenvalueModulus; x++) {
    const orbit = orbitRepresentative(x);
    if (x === orbit.representative && orbit.degree <= sourceRankLimit) orbits.push(orbit);
  }
  const classes = Array.from({length: sourceRankLimit + 1}, () => []);
  function extend(firstOrbit, rank, blocks, centralizer) {
    const order = unitaryOrder(rank);
    assert.equal(order % centralizer, 0n);
    classes[rank].push({blocks, size: order / centralizer});
    for (let i = firstOrbit; i < orbits.length; i++) {
      const {representative, degree} = orbits[i];
      for (let size = 1; rank + size * degree <= sourceRankLimit; size++) {
        for (const partition of partitions(size)) {
          const next = block(representative, partition);
          extend(i + 1, rank + size * degree, [...blocks, next], centralizer * blockCentralizer(next));
        }
      }
    }
  }
  extend(0, 0, [], 1n);
  for (let r = 1; r <= sourceRankLimit; r++)
    assert.equal(classes[r].reduce((sum, c) => sum + c.size, 0n), unitaryOrder(r));
  assert.deepEqual(classes.slice(1).map(list => list.length), [3, 9, 24, 60]);
  return classes;
}

function tensorFixedDimension(left, right) {
  // A fixed tensor is an intertwiner from the inverse transpose of the
  // left matrix to the right matrix. Each matched pair of Jordan blocks
  // contributes the smaller block length for each eigenvalue in the orbit.
  let dimension = 0;
  for (const x of left) for (const y of right) {
    if (x.representative !== y.inverse) continue;
    for (const a of x.partition) for (const b of y.partition)
      dimension += x.degree * Math.min(a,b);
  }
  return dimension;
}

// All character arithmetic uses integer coordinates for a + b*zeta.
function groupedWeights(source, target) {
  const groups = new Map();
  for (const c of source) {
    const j = tensorFixedDimension(c.blocks, target);
    const sum = groups.get(j) || {count: 0n, a: 0n, b: 0n};
    const [a,b] = c.value;
    sum.count += c.size;
    sum.a += c.size * (a - b);
    sum.b -= c.size * b;
    groups.set(j, sum);
  }
  return groups;
}

function lift(groups, sourceRank, targetRank) {
  // Gerardin: https://doi.org/10.1016/0021-8693(77)90394-5 .
  const sign = (-1n) ** BigInt(sourceRank * targetRank);
  let a = 0n, b = 0n;
  for (const [j,sum] of groups) {
    const kernel = sign * (-2n) ** BigInt(j);
    a += kernel * sum.a;
    b += kernel * sum.b;
  }
  const denominator = unitaryOrder(sourceRank);
  assert.equal(a % denominator, 0n);
  assert.equal(b % denominator, 0n);
  return [a / denominator, b / denominator];
}

function scalar(value, rank) {
  return [block(value, Array(rank).fill(1))];
}

const byRank = sourceClasses();
const chi = [[1n,0n], [0n,1n], [-1n,-1n]];
for (const c of byRank[1]) c.value = chi[c.blocks[0].representative / alphaExponent];
for (let r = 1; r < sourceRankLimit; r++) {
  for (const c of byRank[r + 1]) c.value = lift(groupedWeights(byRank[r], c.blocks), r, r + 1);
}
const initialDegrees = [2,3,4].map(r => lift(groupedWeights(byRank[r - 1], scalar(0,r)), r - 1, r));
assert.deepEqual(initialDegrees, [[1n,0n], [6n,0n], [45n,0n]]);

const rankFour = byRank[4];
const fixed = groupedWeights(rankFour, scalar(0,1));
const fixedTable = Array.from({length: 5}, (_,j) => fixed.get(j));
assert.deepEqual(fixedTable.map(row => row.count), [44224n,29480n,3930n,125n,1n]);
assert.deepEqual(fixedTable.map(row => [row.a,row.b]),
  [11520n,-16920n,6210n,-855n,45n].map(a => [a,0n]));
const reverse = [0,1,2].map(k => lift(groupedWeights(rankFour, scalar(k * alphaExponent,1)), 4, 1));
assert.deepEqual(reverse, chi);

// For the specified B, N=B-alpha^2*I has N^2 equal to alpha on the
// bottom-right 2-by-2 square, zero elsewhere, and N^3=0. Thus B has a
// single Jordan block of size 3 at alpha^2.
const witness = [block(0,[1]), block(alphaExponent,[1]), block(2 * alphaExponent,[3])];
const witnessWeights = groupedWeights(rankFour, witness);
const contributions = [...witnessWeights]
  .filter(([,sum]) => sum.a !== 0n || sum.b !== 0n)
  .sort(([j],[k]) => j - k)
  .map(([j,sum]) => [j,sum.a,sum.b]);
assert.deepEqual(contributions, [
  [1,-3240n,-3240n], [2,-3510n,-3510n], [3,945n,945n], [4,5805n,5805n]
]);
const witnessValue = lift(witnessWeights, 4, 5);
assert.deepEqual(witnessValue, [1n,1n]);
const rankFiveDegree = lift(groupedWeights(rankFour, scalar(0,5)), 4, 5);
assert.deepEqual(rankFiveDegree, [1056n,0n]);

console.log(JSON.stringify({
  sourceClassCounts: byRank.slice(1).map(list => list.length),
  initialDegrees, fixedTable, reverseRankOneValues: reverse,
  rankFiveWitnessWeights: contributions, rankFiveValue: witnessValue, rankFiveDegree
}, (_,v) => typeof v === 'bigint' ? v.toString() : v, 2));
