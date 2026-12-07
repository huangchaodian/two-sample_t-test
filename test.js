/* 运行: node test.js  — 用已知参考值校验计算核心 */
const assert = require('assert');
const T = require('./two-sample-pvalue.js');
const near = (a, b, eps = 1e-4) => assert.ok(Math.abs(a - b) < eps, `${a} ≠ ${b}`);

near(2 * T.tSf(2.228, 10), 0.050012, 1e-5);      // t 分布表: df=10
near(2 * T.normSf(1.959964), 0.05, 1e-6);        // 正态分布
near(T.normCrit(0.975), 1.959964, 1e-5);

const w = T.ttest([1, 2, 3, 4, 5], [2, 4, 6, 8, 10]);
near(w.stat, -1.897367); near(w.df, 5.882353); near(w.p, 0.107531); near(w.crit, 2.458824);
near(w.ciLow, -6.887742); near(w.ciHigh, 0.887742);
const p = T.ttest([1, 2, 3, 4, 5], [2, 4, 6, 8, 10], { equalVar: true });
near(p.df, 8); near(p.p, 0.094350);
near(T.ttest([1, 2, 3, 4, 5], [2, 4, 6, 8, 10], { alt: 'less' }).p, 0.053766);
near(T.ttest([1, 2, 3, 4, 5], [2, 4, 6, 8, 10], { alt: 'greater' }).p, 0.946234);

const pr = T.proportionTest(30, 100, 45, 110);
near(pr.stat, -1.647772); near(pr.p, 0.099399); near(pr.ciLow, -0.237578); near(pr.ciHigh, 0.019397);

const u = T.mannwhitneyu([1, 2, 3, 4, 5], [2, 4, 6, 8, 10]);
near(u.stat, 1.471196); near(u.p, 0.141238); assert.strictEqual(u.u1, 5);
near(T.mannwhitneyu([1, 2, 3, 4, 5], [2, 4, 6, 8, 10], { alt: 'greater' }).p, 0.953654);
near(T.mannwhitneyu([1, 2, 3, 4, 5], [2, 4, 6, 8, 10], { alt: 'less' }).p, 0.070619);

assert.deepStrictEqual(T.parseNumbers('1, 2\n3;4  5'), [1, 2, 3, 4, 5]);

// 功效 (参考值来自 G*Power / 经典样本量公式)
near(T.ttestPower(0.5, 64, 64, 'two-sided', 0.05), 0.8015, 1e-4);
near(T.ttestPower(0.8, 26, 26, 'two-sided', 0.05), 0.8075, 1e-4);
near(T.ttestPower(0.2, 400, 400, 'two-sided', 0.05), 0.8065, 1e-4);
near(T.ttestPower(0, 64, 64, 'two-sided', 0.05), 0.05, 1e-12);
near(T.nctCdf(2, 10, 0), 1 - T.tSf(2, 10), 1e-12);
const pw1 = T.powerAnalysis(w, 0.8);
near(pw1.mde, 2.138334, 1e-5); assert.strictEqual(pw1.nRequired, 12); near(pw1.value, 0.356756, 1e-5);
const pw2 = T.powerAnalysis(pr, 0.8);
near(pw2.value, 0.376408, 1e-5); near(pw2.mde, 0.184234, 1e-5); assert.strictEqual(pw2.nRequired, 302);
const pw3 = T.powerAnalysis(u, 0.8);
near(pw3.value, 0.375857, 1e-5);
assert.strictEqual(pw3.mde, Infinity); // n=5/5 时即使 P(A>B)=1 也达不到 80%
near(T.powerAnalysis(T.mannwhitneyu([1, 2, 3, 4, 5, 6, 7, 8], [1, 2, 3, 4, 5, 6, 7, 8]), 0.8).mde, (1.959964 + 0.841621) / Math.sqrt(48), 1e-4);
assert.ok(pw2.curve.points.length > 100);
console.log('全部通过 ✔');
// 单侧功效与效应方向一致
assert.ok(T.powerAnalysis(T.ttest([1,2,3,4,5],[2,4,6,8,10], { alt: 'less' }), 0.8).value > 0.5);
assert.ok(T.powerAnalysis(T.ttest([1,2,3,4,5],[2,4,6,8,10], { alt: 'greater' }), 0.8).value < 0.05);
console.log('单侧功效方向 ✔');
