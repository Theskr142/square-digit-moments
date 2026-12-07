#!/usr/bin/env node
"use strict";
const assert = require("node:assert/strict");
const N = 10_000_000;
const composite = new Uint8Array(N);
composite[0] = composite[1] = 1;
for (let p = 2; p*p < N; p++)
  if (!composite[p])
    for (let q = p*p; q < N; q += p) composite[q] = 1;
const square = new Uint8Array(7*729 + 1);
for (let j = 0; j*j < square.length; j++) square[j*j] = 1;
let terms = 0, primes = 0, first;
for (let n = 1; n < N; n++) {
  let s = 0, t = 0, u = 0;
  for (let k = n; k; k = Math.floor(k/10)) {
    const d = k % 10;
    s += d; t += d*d; u += d*d*d;
  }
  if (square[s] && square[t] && square[u]) {
    terms++;
    if (!composite[n]) {
      primes++;
      first ??= [n,s,t,u];
    }
  }
}
assert.deepEqual([terms, primes, first], [1806,115,[1933,16,100,784]]);
let all = 0, primeMask = 0, cAll2 = 0, cPrime2 = 0;
for (let a = 0; a < 6; a++)
  for (let b = 0; b < 6; b++)
    for (let c = 0; c < 6; c++) {
      if ((b*b-a*a)%2 || (c*c-a*a)%6) continue;
      const twiceCos = a%3 ? -1 : 2;
      all++; cAll2 += twiceCos;
      if (a%3) { primeMask++; cPrime2 += twiceCos; }
    }
assert.deepEqual([all,primeMask,cAll2,cPrime2],[30,24,-12,-24]);
console.log({cutoffExclusive:N,terms,primes,first,all,primeMask,
  maskFourier:[cAll2/2,cPrime2/2]});
