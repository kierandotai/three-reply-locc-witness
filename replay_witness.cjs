// Independent exact replay. Build the 16-by-16 operator from the four
// Werner eigenspaces and take full Born traces of the leaf matrices.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const d = JSON.parse(fs.readFileSync(path.join(__dirname, 'witness.json'), 'utf8'));

const asBig = row => row.map(BigInt);
function gcd(a, b) {
    if (a < 0n) a = -a;
    if (b < 0n) b = -b;
    while (b !== 0n) [a, b] = [b, a % b];
    return a;
}
function rational(n, d = 1n) {
    assert(d > 0n);
    const g = gcd(n, d);
    return [n / g, d / g];
}
const plus = ([a,b], [c,d]) => rational(a*d + c*b, b*d);
const neg = ([a,b]) => [-a,b];
const minus = (x, y) => plus(x, neg(y));
const times = ([a,b], [c,d]) => rational(a*c, b*d);
const cmp = (x, y) => minus(x,y)[0];
const scalar = n => rational(BigInt(n));
const string = ([n,d]) => d === 1n ? String(n) : `${n}/${d}`;
const zero = scalar(0);

const indices = n => Array.from({length:n}, (_, i) => i);
const from = (n, entry) => indices(n).map(i => indices(n).map(j => entry(i,j)));
const identity = n => from(n, (i,j) => scalar(i === j ? 1 : 0));
const addMatrix = (x, y) => from(x.length, (i,j) => plus(x[i][j], y[i][j]));
const subMatrix = (x, y) => from(x.length, (i,j) => minus(x[i][j], y[i][j]));
const scaleMatrix = (c, x) => from(x.length, (i,j) => times(c,x[i][j]));
const mulMatrix = (x, y) => from(x.length, (i,j) =>
    indices(x.length).reduce((s,k) => plus(s,times(x[i][k],y[k][j])), zero)
);
function projector(vec) {
    const norm = vec.reduce((s,x) => s + x*x, 0n);
    return from(vec.length, (i,j) => rational(vec[i]*vec[j], norm));
}
const complement = x => subMatrix(identity(x.length), x);
const flip = vec => vec.map((_,i) => vec[i^2]);
function checkProjector(x) {
    assert.deepEqual(x, from(x.length, (i,j) => x[j][i]));
    assert.deepEqual(mulMatrix(x,x), x);
}

const prior = rational(...asBig(d.triplet_prior));
const [res0, res1, resDen] = asBig(d.resource_schmidt_vector);
assert.equal(res0*res0 + res1*res1, resDen*resDen);
const werner = [
    [times(prior, rational(1n,3n)), [1,0,0,0]],
    [times(prior, rational(1n,3n)), [0,0,0,1]],
    [times(prior, rational(1n,3n)), [0,1,1,0]],
    [minus(prior, scalar(1)), [0,1,-1,0]],
];
function jointVector(tag) {
    return indices(16).map(index => {
        const siteA = index >> 2;
        const siteB = index & 3;
        const resourceA = siteA & 1;
        const resourceB = siteB & 1;
        if (resourceA !== resourceB) return 0n;
        return BigInt(tag[(siteA & 2) + (siteB >> 1)]) * [res0,res1][resourceA];
    });
}
const cross = werner.reduce((acc, [weight,tag]) =>
    addMatrix(acc, scaleMatrix(weight,projector(jointVector(tag)))), from(16, () => zero)
);

function born(a, b) {
    let total = zero;
    for (const i of indices(16)) {
        for (const j of indices(16)) {
            const leaf = times(a[i >> 2][j >> 2], b[i & 3][j & 3]);
            total = plus(total, times(leaf,cross[j][i]));
        }
    }
    return total;
}

const [q0,q1] = d.alice_rank_one_supports_branch_0.map(asBig);
const [h0,h1] = asBig(d.alice_readout_coefficients_for_plus_and_minus);
const [u0,u1,du] = asBig(d.bob_resource_u);
const [v0,v1,dv] = asBig(d.bob_resource_v);
const q = [q0,q1];
const bobRows = [1n, -1n].map(sign => [u0*dv,u1*dv,sign*v0*du,sign*v1*du]);
const firstBranches = [q,q.map(flip)].map(support =>
    addMatrix(...support.map(projector))
);
assert.deepEqual(addMatrix(...firstBranches), identity(4));
const leaves = [];
for (const branch of [0,1]) {
    const exchange = branch === 0 ? x => x : flip;
    const e = firstBranches[branch];
    checkProjector(e);
    const b = bobRows.map(v => projector(exchange(v)));
    b.push(complement(addMatrix(...b)));
    for (const effect of b) checkProjector(effect);
    for (const [j, sign] of [1n,-1n,0n].entries()) {
        const alice = sign === 0n
            ? from(4, () => zero)
            : projector(exchange(q0.map((x,i) => h0*x + sign*h1*q1[i])));
        const other = subMatrix(e,alice);
        checkProjector(alice);
        checkProjector(other);
        const n = born(alice,b[j]);
        const p = born(other,b[j]);
        assert(sign === 0n ? n[0] === 0n : n[0] < 0n);
        assert(p[0] > 0n);
        leaves.push([n,p]);
    }
}

const trace = leaves.reduce((s,[n,p]) => plus(s,plus(n,p)), zero);
assert.deepEqual(trace, minus(times(scalar(2), prior), scalar(1)));
const score = leaves.reduce((s,[n,p]) => plus(s,minus(p,n)), zero);
// Enclose L1 from above using the exact square-root radicand.
const a = times(minus(times(scalar(4), prior), scalar(3)), rational(1n,6n));
const b = times(minus(scalar(3),times(scalar(2), prior)), rational(1n,6n));
const [commuting, offset] = [times(b, rational(24n,25n)), times(a, rational(7n,25n))];
const radicand = times(scalar(4), plus(times(commuting,commuting), times(offset,offset)));
const upperEndpoint = rational(981559854998954n,1000000000000000n);
const upperTerm = minus(upperEndpoint,times(rational(2n,3n),prior));
assert(upperTerm[0] > 0n);
assert(cmp(times(upperTerm,upperTerm),radicand) > 0n);
const conservativeGain = minus(score, upperEndpoint);
const floor = rational(...asBig(d.certified_gain_floor));
assert(cmp(conservativeGain,floor) > 0n);

console.log(JSON.stringify({
    signed_leaf_traces: leaves.map(row => row.map(string)),
    score_exact: string(score),
    one_way_strict_upper: string(upperEndpoint),
    gain_strictly_above: string(conservativeGain),
    certified_gain_strictly_above: string(floor),
    completeness_and_sign_checks: true,
}, null, 2));
