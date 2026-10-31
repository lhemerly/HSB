// Numeric surface extraction only; these checks do not render the browser UI.
const {test} = require('node:test');
const assert = require('node:assert/strict');
const {direction, validate, surface} = require('../src/region.js');
const dims = [3,3,3], axes = [[2,0,0],[0,1,0],[0,0,1]];
const values = new Float32Array(27).fill(5);

test('BIPED patient directions preserve signs and identify oblique components', () => {
  assert.equal(direction([1,0,0]), 'L');
  assert.equal(direction([-1,0,0]), 'R');
  assert.equal(direction([0,1,0]), 'P');
  assert.equal(direction([0,-1,0]), 'A');
  assert.equal(direction([0,0,1]), 'S');
  assert.equal(direction([0,0,-1]), 'I');
  assert.equal(direction([0.7,-0.7,0]), 'LA');
  assert.equal(direction([0,0,0]), '?');
  assert.equal(direction([NaN,0,0]), '?');
});

test('full volume includes the outer shell and omits the interior', () => {
  const result = surface(values,dims,axes,[[0,2],[0,2],[0,2]],5);
  assert.equal(result.step, 1);
  assert.equal(result.positions.length / 3, 26);
});

test('cropped region is centered, scaled and thresholded without modifying source values', () => {
  const region = [[1,2],[1,2],[1,2]];
  const result = surface(values,dims,axes,region,5);
  assert.equal(result.positions.length / 3, 8);
  assert.deepEqual(Array.from(result.positions.slice(0,3)), [-0.75,-0.375,-0.375]);
  assert.equal(surface(values,dims,axes,region,6).positions.length, 0);
  assert.equal(surface(values,dims,axes,[[1,1],[1,1],[1,1]],5).positions.length, 3);
  assert.ok(values.every(v => v === 5));
});

test('invalid or out-of-range regions are rejected', () => {
  for (const region of [[[0,3],[0,2],[0,2]], [[2,1],[0,2],[0,2]], [[0,1.5],[0,2],[0,2]], [[NaN,1],[0,2],[0,2]]]) {
    assert.throws(() => validate(dims,region));
  }
  assert.throws(() => surface(values,dims,axes,[[0,2],[0,2],[0,2]],NaN));
});
