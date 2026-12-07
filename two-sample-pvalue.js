/* 双样本 P 值计算核心(纯 JS, 无依赖; 浏览器与 Node 均可用) */
(function (global) {
  'use strict';

  // ---------- 特殊函数 ----------
  const LG = [676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
    12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];

  function lnGamma(x) {
    if (x < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * x)) - lnGamma(1 - x);
    x -= 1;
    let a = 0.99999999999980993;
    const t = x + 7.5;
    for (let i = 0; i < 8; i++) a += LG[i] / (x + i + 1);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
  }

  function betacf(a, b, x) {
    const MAXIT = 300, EPS = 3e-14, FPMIN = 1e-300;
    const qab = a + b, qap = a + 1, qam = a - 1;
    let c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m;
      let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }

  /** 正则化不完全贝塔函数 I_x(a,b) */
  function betainc(a, b, x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(lnGamma(a + b) - lnGamma(a) - lnGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
    return 1 - bt * betacf(b, a, 1 - x) / b;
  }

  // ---------- 分布 ----------
  /** t 分布概率密度 */
  function tPdf(t, df) {
    const lg = lnGamma((df + 1) / 2) - lnGamma(df / 2) - 0.5 * Math.log(df * Math.PI);
    return Math.exp(lg - (df + 1) / 2 * Math.log(1 + t * t / df));
  }
  /** t 分布单侧生存函数 P(T > t) */
  function tSf(t, df) {
    const pTwo = betainc(df / 2, 0.5, df / (df + t * t));
    return t >= 0 ? pTwo / 2 : 1 - pTwo / 2;
  }
  /** 标准正态生存函数 P(Z > z)  (A&S 7.1.26 / Zelen–Severo, |误差| < 7.5e-8) */
  function normSf(z) {
    const t = 1 / (1 + 0.2316419 * Math.abs(z));
    const poly = t * (0.31938153 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
    const tail = poly * Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI);
    return z >= 0 ? tail : 1 - tail;
  }
  function normPdf(z) { return Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI); }
  function normCdf(z) { return 1 - normSf(z); }

  /** 非中心 t 分布 CDF P(T ≤ x), df=ν, ncp=δ (Lenth 1989, Algorithm AS 243) */
  function nctCdf(x, df, ncp) {
    if (Math.abs(ncp) < 1e-12) return 1 - tSf(x, df);
    if (x < 0) return 1 - nctCdf(-x, df, -ncp);
    const half = ncp * ncp / 2, lHalf = Math.log(half);
    const xx = x * x / (df + x * x), b = df / 2;
    // Poisson 权重 p_j = e^{-half}(δ²/2)^j / j!,  q_j = p_j · δ/√2 · Γ(j+1)/Γ(j+3/2)
    // 全部在对数空间计算: ncp 很大时 e^{-half} 会下溢为 0
    const lp = j => -half + j * lHalf - lnGamma(j + 1);
    const lq0 = Math.log(Math.abs(ncp) / Math.SQRT2);
    const wt = j => ({ p: Math.exp(lp(j)), q: Math.sign(ncp) * Math.exp(lp(j) + lnGamma(j + 1) + lq0 - lnGamma(j + 1.5)) });
    let { p, q } = wt(0);
    let a = 0.5, s = 0;
    let Pa = betainc(a, b, xx), Qa = betainc(a + 0.5, b, xx);
    // = I_x(a,b) - I_x(a+1,b); 在对数空间计算, 避免 x^a 下溢与 exp(-lB) 上溢相乘得到 NaN
    const lxx = Math.log(xx), l1xx = Math.log(1 - xx);
    const step = aa => Math.exp(aa * lxx + b * l1xx + lnGamma(aa + b) - lnGamma(aa) - lnGamma(b)) / aa;
    for (let j = 0; j < 1000; j++) {
      s += p * Pa + q * Qa;
      if (j > half && p + q < 1e-15) break;
      Pa -= step(a); Qa -= step(a + 0.5);
      a += 1;
      ({ p, q } = wt(j + 1));
    }
    return Math.min(1, normCdf(-ncp) + s / 2);
  }

  /** 分布分位数(二分法): 使 P(T > q) = 1 - p */
  /** 非中心 t 分布概率密度 (由 CDF 数值微分得到, 精度约 1e-6, 仅供绘图) */
  function nctPdf(x, df, ncp) {
    const h = 0.01 * Math.max(1, Math.abs(x));
    return Math.max(0, (nctCdf(x + h, df, ncp) - nctCdf(x - h, df, ncp)) / (2 * h));
  }

  function tCrit(p, df) {
    let lo = 0, hi = 1000;
    for (let i = 0; i < 200; i++) {
      const mid = (lo + hi) / 2;
      if (tSf(mid, df) > 1 - p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }
  function normCrit(p) {
    let lo = 0, hi = 50;
    for (let i = 0; i < 200; i++) {
      const mid = (lo + hi) / 2;
      if (normSf(mid) > 1 - p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  function pvalue(stat, sf, alt) {
    if (alt === 'two-sided') return Math.min(1, 2 * sf(Math.abs(stat)));
    if (alt === 'greater') return sf(stat);
    if (alt === 'less') return sf(-stat);
    throw new Error('alt 必须是 two-sided / greater / less');
  }
  /** 决策线与拒绝域 */
  function decision(crit, alt) {
    if (alt === 'two-sided') return { lines: [-crit, crit], regions: [[-Infinity, -crit], [crit, Infinity]] };
    if (alt === 'greater') return { lines: [crit], regions: [[crit, Infinity]] };
    return { lines: [-crit], regions: [[-Infinity, -crit]] };
  }

  // ---------- 描述统计 ----------
  function describe(xs) {
    const n = xs.length;
    if (n < 2) throw new Error('每组至少需要 2 个观测值');
    const m = xs.reduce((a, b) => a + b, 0) / n;
    const v = xs.reduce((a, b) => a + (b - m) * (b - m), 0) / (n - 1);
    return { mean: m, var: v, sd: Math.sqrt(v), n };
  }

  // ---------- 1. 两独立样本 t 检验 ----------
  function ttestFromStats(m1, v1, n1, m2, v2, n2, o) {
    o = Object.assign({ equalVar: false, alt: 'two-sided', alpha: 0.05 }, o || {});
    const diff = m1 - m2;
    let df, se;
    if (o.equalVar) {
      df = n1 + n2 - 2;
      const sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / df;
      se = Math.sqrt(sp2 * (1 / n1 + 1 / n2));
    } else {
      const se2 = v1 / n1 + v2 / n2;
      se = Math.sqrt(se2);
      df = se2 * se2 / (Math.pow(v1 / n1, 2) / (n1 - 1) + Math.pow(v2 / n2, 2) / (n2 - 1));
    }
    const t = se > 0 ? diff / se : 0;
    const p = pvalue(t, x => tSf(x, df), o.alt);
    const c = tCrit(1 - (o.alt === 'two-sided' ? o.alpha / 2 : o.alpha), df);
    const dec = decision(c, o.alt);
    const half = se * tCrit(1 - o.alpha / 2, df);
    return {
      kind: 'ttest', test: o.equalVar ? '两样本 t 检验(合并方差)' : '两样本 t 检验(Welch)',
      statName: 't', stat: t, df, p, alt: o.alt, alpha: o.alpha, crit: c, lines: dec.lines, regions: dec.regions,
      diff, ciLow: diff - half, ciHigh: diff + half, se,
      groups: [
        { name: '样本 A', mean: m1, sd: Math.sqrt(v1), se: Math.sqrt(v1 / n1), n: n1, df: n1 - 1 },
        { name: '样本 B', mean: m2, sd: Math.sqrt(v2), se: Math.sqrt(v2 / n2), n: n2, df: n2 - 1 }
      ],
      // 原假设下的统计量分布曲线
      curves: [{ label: `t 分布 (df=${df.toFixed(2)})`, pdf: x => tPdf(x, df), sf: x => tSf(x, df) },
        { label: '标准正态(参考)', pdf: normPdf, sf: normSf, reference: true }]
    };
  }
  function ttest(a, b, o) {
    const A = describe(a), B = describe(b);
    return ttestFromStats(A.mean, A.var, A.n, B.mean, B.var, B.n, o);
  }

  // ---------- 2. 两比例 z 检验 ----------
  function proportionTest(x1, n1, x2, n2, o) {
    o = Object.assign({ alt: 'two-sided', alpha: 0.05 }, o || {});
    const p1 = x1 / n1, p2 = x2 / n2, pp = (x1 + x2) / (n1 + n2);
    const se = Math.sqrt(pp * (1 - pp) * (1 / n1 + 1 / n2));
    const z = se > 0 ? (p1 - p2) / se : 0;
    const p = pvalue(z, normSf, o.alt);
    const c = normCrit(1 - (o.alt === 'two-sided' ? o.alpha / 2 : o.alpha));
    const dec = decision(c, o.alt);
    const half = normCrit(1 - o.alpha / 2) * Math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2);
    const mk = (name, x, n, ph) => {
      const sd = Math.sqrt(ph * (1 - ph) / n);
      return { name, mean: ph, sd, se: sd, n, count: x, pdf: v => normPdf((v - ph) / sd) / sd };
    };
    return {
      kind: 'prop', test: '两比例 z 检验', statName: 'z', stat: z, p, alt: o.alt, alpha: o.alpha,
      crit: c, lines: dec.lines, regions: dec.regions,
      diff: p1 - p2, ciLow: p1 - p2 - half, ciHigh: p1 - p2 + half, se,
      groups: [mk('样本 A', x1, n1, p1), mk('样本 B', x2, n2, p2)],
      curves: [{ label: '标准正态 N(0,1)', pdf: normPdf, sf: normSf }]
    };
  }

  // ---------- 3. Mann-Whitney U ----------
  function mannwhitneyu(a, b, o) {
    o = Object.assign({ alt: 'two-sided', alpha: 0.05 }, o || {});
    const arr = a.map(v => ({ v, g: 0 })).concat(b.map(v => ({ v, g: 1 }))).sort((x, y) => x.v - y.v);
    const ranks = new Array(arr.length);
    let tie = 0, i = 0;
    while (i < arr.length) {
      let j = i;
      while (j < arr.length && arr[j].v === arr[i].v) j++;
      const r = (i + 1 + j) / 2;
      for (let k = i; k < j; k++) ranks[k] = r;
      tie += Math.pow(j - i, 3) - (j - i);
      i = j;
    }
    const n1 = a.length, n2 = b.length, N = n1 + n2;
    const r1 = ranks.reduce((s, r, k) => s + (arr[k].g === 0 ? r : 0), 0);
    const u1 = r1 - n1 * (n1 + 1) / 2;
    const mu = n1 * n2 / 2;
    const sigma = Math.sqrt(n1 * n2 / 12 * ((N + 1) - tie / (N * (N - 1))));
    const cc = 0.5; // 连续性校正
    const z = o.alt === 'two-sided' ? (Math.abs(u1 - mu) - cc) / sigma
      : o.alt === 'greater' ? (u1 - mu - cc) / sigma : (u1 - mu + cc) / sigma;
    const p = Math.min(1, pvalue(z, normSf, o.alt));
    const c = normCrit(1 - (o.alt === 'two-sided' ? o.alpha / 2 : o.alpha));
    const dec = decision(c, o.alt);
    const med = xs => { const s = [...xs].sort((x, y) => x - y), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };
    const DA = describe(a), DB = describe(b);
    return {
      kind: 'mwu', test: 'Mann-Whitney U 检验(正态近似)', statName: 'z', stat: z, p, alt: o.alt, alpha: o.alpha,
      crit: c, lines: dec.lines, regions: dec.regions, u1, u2: n1 * n2 - u1, mu, sigma,
      groups: [
        { name: '样本 A', values: a, median: med(a), mean: DA.mean, sd: DA.sd, n: n1 },
        { name: '样本 B', values: b, median: med(b), mean: DB.mean, sd: DB.sd, n: n2 }
      ],
      curves: [{ label: '标准正态 N(0,1)', pdf: normPdf, sf: normSf }]
    };
  }

  /** 解析文本为数值数组(支持逗号/空格/换行/分号分隔) */
  function parseNumbers(text) {
    const out = String(text).split(/[\s,;，；]+/).filter(Boolean).map(Number);
    if (!out.length || out.some(v => !Number.isFinite(v))) throw new Error('样本数据含非数字或为空');
    return out;
  }

  // ---------- 统计功效与 MDE ----------
  /** 由目标函数反解 x 使 f(x)=target (f 单调递增) */
  function solveIncreasing(f, target, lo, hi) {
    if (f(lo) >= target) return lo;
    if (f(hi) < target) return Infinity;
    for (let i = 0; i < 80; i++) { const m = (lo + hi) / 2; if (f(m) < target) lo = m; else hi = m; }
    return (lo + hi) / 2;
  }
  const critFor = (alt, alpha) => alt === 'two-sided' ? normCrit(1 - alpha / 2) : normCrit(1 - alpha);

  /** t 检验功效: d 为带符号的标准化效应量 (Cohen's d), 等方差假设; df 缺省为 n1+n2-2 */
  function ttestPower(d, n1, n2, alt, alpha, df) {
    if (d === 0) return alpha;
    df = df || n1 + n2 - 2;
    const c = alt === 'two-sided' ? tCrit(1 - alpha / 2, df) : tCrit(1 - alpha, df);
    const ncp = d * Math.sqrt(n1 * n2 / (n1 + n2));
    const upper = 1 - nctCdf(c, df, ncp), lower = 1 - nctCdf(c, df, -ncp);
    return alt === 'greater' ? upper : alt === 'less' ? lower : Math.min(1, upper + lower);
  }
  /** 两比例 z 检验功效 (正态近似), p1≠p2 */
  function propPower(p1, n1, p2, n2, alt, alpha) {
    const se1 = Math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2);
    const pp = (n1 * p1 + n2 * p2) / (n1 + n2), se0 = Math.sqrt(pp * (1 - pp) * (1 / n1 + 1 / n2));
    const d = p1 - p2, c = critFor(alt, alpha) * se0;
    const upper = normSf((c - d) / se1), lower = normCdf((-c - d) / se1);
    return alt === 'greater' ? upper : alt === 'less' ? lower : upper + lower;
  }
  /** Mann-Whitney 功效 (Noether 公式), p = P(A>B) + ½P(A=B) */
  function mwuPower(p, n1, n2, alt, alpha) {
    const c = critFor(alt, alpha), z = Math.sqrt(12 * n1 * n2 / (n1 + n2)) * (p - 0.5);
    const upper = normSf(c - z), lower = normSf(c + z);
    return alt === 'greater' ? upper : alt === 'less' ? lower : upper + lower;
  }

  /**
   * 功效分析: 以观测到的效应量计算功效, 并求目标功效下的 MDE 与所需样本量
   * 返回 { value, target, effect, effectLabel, mde, mdeText, nRequired, curve:{points, xLabel, observed} }
   */
  function powerAnalysis(res, target) {
    target = target || 0.8;
    const [A, B] = res.groups, alt = res.alt, alpha = res.alpha;
    let value, effect, effectLabel, mde, mdeText, nRequired, points = [], xLabel, xMax;
    if (res.kind === 'ttest') {
      const sp = Math.sqrt(((A.n - 1) * A.sd * A.sd + (B.n - 1) * B.sd * B.sd) / (A.n + B.n - 2));
      const dObs = sp > 0 ? Math.abs(res.diff) / sp : (res.diff === 0 ? 0 : Infinity);
      effect = dObs; effectLabel = "标准化效应量 d = |均值差| / 合并标准差";
      value = Number.isFinite(dObs) ? ttestPower(Math.sign(res.diff) * dObs, A.n, B.n, alt, alpha, res.df) : 1;
      mde = solveIncreasing(d => ttestPower(d, A.n, B.n, alt, alpha, res.df), target, 0, 5);
      mdeText = `d = ${mde.toFixed(3)}（均值差 ≥ ${mde === Infinity ? '∞' : (mde * sp).toFixed(4)}）`;
      nRequired = dObs === 0 ? Infinity : Number.isFinite(dObs) ? Math.ceil(solveIncreasing(n => ttestPower(dObs, n, n, alt, alpha), target, 2, 1e6)) : 2;
      xLabel = '标准化效应量 d';
      xMax = Math.max(mde === Infinity ? 0 : mde * 1.6, Number.isFinite(dObs) ? dObs * 1.3 : 0, 0.1);
      for (let i = 0; i <= 120; i++) { const d = xMax * i / 120; points.push([d, ttestPower(d, A.n, B.n, alt, alpha)]); }
    } else if (res.kind === 'prop') {
      const pbar = (A.count + B.count) / (A.n + B.n), dir = pbar <= 0.5 ? 1 : -1; // 取有空间的方向
      const dObs = Math.abs(res.diff);
      const pw = d => { const p1 = pbar + dir * d / 2, p2 = pbar - dir * d / 2; return propPower(p1, A.n, p2, B.n, alt, alpha); };
      effect = dObs; effectLabel = '比例差 |p_A − p_B|';
      value = propPower(A.mean, A.n, B.mean, B.n, alt, alpha); // 观测功效用实际两组比例
      const dmax = 2 * Math.min(pbar, 1 - pbar);
      mde = solveIncreasing(pw, target, 0, dmax);
      mdeText = Number.isFinite(mde) ? `比例差 ≥ ${(mde * 100).toFixed(2)} 个百分点（${pbar.toFixed(3)} → ${(pbar + dir * mde).toFixed(3)}）` : '当前样本量下无法达到';
      nRequired = dObs > 0 ? Math.ceil(solveIncreasing(n => pw2(pbar, dObs, n, alt, alpha), target, 2, 1e6)) : Infinity;
      xLabel = '比例差 |p_A − p_B|';
      xMax = Number.isFinite(mde) ? Math.min(dmax, Math.max(mde * 1.6, dObs * 1.3)) : dmax;
      for (let i = 0; i <= 120; i++) { const d = xMax * i / 120; points.push([d, pw(d)]); }
    } else {
      const p = res.u1 / (A.n * B.n), dObs = Math.abs(p - 0.5), sign = p >= 0.5 ? 1 : -1;
      const pw = d => mwuPower(0.5 + sign * d, A.n, B.n, alt, alpha);
      effect = dObs; effectLabel = '相对效应 |P(A>B) − 0.5|';
      value = pw(dObs);
      const c = critFor(alt, alpha) + normCrit(target);
      mde = c / Math.sqrt(12 * A.n * B.n / (A.n + B.n));
      mdeText = mde > 0.5 ? '当前样本量下无法达到目标功效' : `P(A>B) ${sign > 0 ? '≥' : '≤'} ${(0.5 + sign * mde).toFixed(3)}（当前 ${(p).toFixed(3)}）`;
      if (mde > 0.5) mde = Infinity;
      nRequired = dObs > 0 ? Math.ceil(Math.pow(c / (dObs * Math.sqrt(6)), 2)) : Infinity;
      xLabel = '相对效应 |P(A>B) − 0.5|';
      xMax = Math.min(0.5, Math.max(mde * 1.6, dObs * 1.3, 0.05));
      for (let i = 0; i <= 120; i++) { const d = xMax * i / 120; points.push([d, pw(d)]); }
    }
    return { value, target, effect, effectLabel, mde, mdeText, nRequired, curve: { points, xLabel, observed: effect, xMax } };
  }
  function pw2(pbar, d, n, alt, alpha) { return propPower(pbar + d / 2, n, pbar - d / 2, n, alt, alpha); }

  const api = { lnGamma, betainc, tPdf, tSf, nctCdf, nctPdf, normSf, normCdf, normPdf, tCrit, normCrit, describe,
    ttest, ttestFromStats, proportionTest, mannwhitneyu, parseNumbers, ttestPower, propPower, mwuPower, powerAnalysis };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else global.TwoSample = api;
})(typeof window !== 'undefined' ? window : globalThis);
