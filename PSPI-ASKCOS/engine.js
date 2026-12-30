// 예측 엔진: 구조 유사도 기반 가우시안 과정(GP)을 브라우저에서 학습·예측하고 후보를 순위로 뽑는다
const PROPS = Object.keys(M.props), nA = M.DA.length, nD = M.DI.length;
function symmetric(tri, n) { const K = new Float64Array(n * n); let q = 0; for (let i = 0; i < n; i++) { K[i * n + i] = 1; for (let j = 0; j < i; j++) K[i * n + j] = K[j * n + i] = tri[q++] / 1000; } return K; }
const KA = symmetric(M.KA, nA), KD = symmetric(M.KD, nD);
const normCdf = z => { const t = 1 / (1 + 0.2316419 * Math.abs(z)), d = 0.3989422804 * Math.exp(-z * z / 2); const p = d * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429)))); return z > 0 ? 1 - p : p; };

// 반복단위 기술자 (Python model.desc 와 같은 식)
function desc(i, j) {
  const a = M.DA[i].f, b = M.DI[j].f, s = a.map((v, k) => v + b[k]), [h, F, rot, L, lin, ester, ether, amide, oh, polar, arom, sp3, bend, side] = s;
  return [F / h * 5, 4 / h * 15 - 1.5, rot / L * 5, lin / L * 2, ester / h * 15, ether / h * 15, amide / h * 15, oh / h * 15, polar / h * 15, arom / h * 2, sp3 / h * 5, bend / L * 8, side / h * 3];
}
const NX = 13;
function mixDesc(a, d) { const x = new Float64Array(NX); for (const [i, wa] of a) for (const [j, wd] of d) desc(i, j).forEach((v, k) => { x[k] += wa * wd * v; }); return x; }
const compKey = (a, d) => JSON.stringify([[...a].sort((p, q) => p[0] - q[0]), [...d].sort((p, q) => p[0] - q[0])]);
const fwd = (p, v) => M.props[p].log ? Math.log(v) : v, inv = (p, v) => M.props[p].log ? Math.exp(v) : v;

// 학습 행 만들기: 내장 데이터 + 사용자가 입력한 값
function trainRows(p, user) {
  const out = [];
  M.R.forEach((r, i) => { for (const k in r.p) if (k.split("@")[0] === p) out.push({ a: r.a, d: r.d, y: fwd(p, r.p[k]), low: k.includes("@") && +k.split("@")[1] < 1 ? 1 : 0, nz: 1, src: i }); });
  user.forEach((u, i) => { if (u.prop === p) out.push({ a: [[u.a, 1]], d: [[u.d, 1]], y: fwd(p, u.value), low: u.low ? 1 : 0, nz: u.kind === "실측" ? 0.25 : u.kind === "문헌" ? 1 : 3, user: i }); });
  return out;
}

class GP {
  constructor(p, user) {
    const P = M.props[p]; this.p = p; this.P = P; const th = P.th.map(Math.exp); this.th = th;
    const rs = this.rows = trainRows(p, user), n = this.n = rs.length;
    // 표준화 기준은 내장 데이터로 고정해, 입력값을 더해도 다른 예측이 흔들리지 않게 한다
    const base = rs.filter(r => r.user === undefined); this.mu = base.reduce((s, r) => s + r.y, 0) / base.length;
    this.sd = Math.sqrt(base.reduce((s, r) => s + (r.y - this.mu) ** 2, 0) / base.length);
    const X = rs.map(r => mixDesc(r.a, r.d)); this.mx = new Float64Array(NX); base.forEach((r, i) => { for (let k = 0; k < NX; k++) this.mx[k] += X[i][k] / base.length; });
    this.X = X.map(x => x.map((v, k) => v - this.mx[k]));
    // 학습 행별 단량체 유사도 (공중합은 조성 가중 평균)
    this.UA = new Float64Array(nA * n); this.UD = new Float64Array(nD * n);
    for (let i = 0; i < nA; i++) for (let r = 0; r < n; r++) { let s = 0; for (const [q, w] of rs[r].a) s += w * KA[i * nA + q]; this.UA[i * n + r] = s; }
    for (let i = 0; i < nD; i++) for (let r = 0; r < n; r++) { let s = 0; for (const [q, w] of rs[r].d) s += w * KD[i * nD + q]; this.UD[i * n + r] = s; }
    const L = this.L = new Float64Array(n * n);
    for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
      let ka = 0, kd = 0; for (const [q, w] of rs[i].a) ka += w * this.UA[q * n + j]; for (const [q, w] of rs[i].d) kd += w * this.UD[q * n + j];
      let x = 0; for (let k = 0; k < NX; k++) x += this.X[i][k] * this.X[j][k];
      let v = th[0] * ka + th[1] * kd + th[2] * ka * kd + th[3] * x / NX + th[6] * rs[i].low * rs[j].low; if (i === j) v += th[4] * rs[i].nz + th[5] * rs[i].low + 1e-8;
      for (let k = 0; k < j; k++) v -= L[i * n + k] * L[j * n + k];
      L[i * n + j] = i === j ? Math.sqrt(Math.max(v, 1e-9)) : v / L[j * n + j];
    }
    const z = rs.map(r => (r.y - this.mu) / this.sd), y = new Float64Array(n), al = this.al = new Float64Array(n);
    for (let i = 0; i < n; i++) { let s = z[i]; for (let k = 0; k < i; k++) s -= L[i * n + k] * y[k]; y[i] = s / L[i * n + i]; }
    for (let i = n - 1; i >= 0; i--) { let s = y[i]; for (let k = i + 1; k < n; k++) s -= L[k * n + i] * al[k]; al[i] = s / L[i * n + i]; }
    this.meas = new Set(rs.filter(r => r.user !== undefined && r.nz < 1 && !r.low).map(r => compKey(r.a, r.d)));
    this.buf = new Float64Array(n);
  }
  predict(i, j) {                       // 반환: 변환 공간의 평균, 표준편차
    const n = this.n, th = this.th, L = this.L, v = this.buf, x = desc(i, j); let m = 0, xx = 0; for (let k = 0; k < NX; k++) { x[k] -= this.mx[k]; xx += x[k] * x[k]; }
    let red = 0;
    for (let r = 0; r < n; r++) {
      const ka = this.UA[i * n + r], kd = this.UD[j * n + r], X = this.X[r]; let d = 0; for (let k = 0; k < NX; k++) d += x[k] * X[k];
      const kk = th[0] * ka + th[1] * kd + th[2] * ka * kd + th[3] * d / NX; m += kk * this.al[r];
      let s = kk; const o = r * n; for (let k = 0; k < r; k++) s -= L[o + k] * v[k]; v[r] = s / L[o + r]; red += v[r] * v[r];
    }
    const nz = this.meas.size && this.meas.has(compKey([[i, 1]], [[j, 1]])) ? 0.25 : 1;
    return [this.mu + this.sd * m, this.sd * Math.sqrt(Math.max(th[0] + th[1] + th[2] + th[3] * xx / NX - red + th[4] * nz, 1e-9)) * this.P.lam];
  }
  similar(i, j, top) {                  // 이 조합과 가장 닮은 학습 데이터 (이무수물·디아민 유사도의 평균)
    return this.rows.map((r, q) => ({ r, s: (this.UA[i * this.n + q] + this.UD[j * this.n + q]) / 2 })).filter(o => o.s > 0.45).sort((a, b) => b.s - a.s).slice(0, top);
  }
}
// 신뢰도: 실제 값이 예측 ± 허용오차 안에 들 확률
function confidence(p, sd) { const P = M.props[p], t = P.fac ? Math.log(P.tol) : P.tol; return 2 * normCdf(t / sd) - 1; }
// 목표를 만족할 확률
function hitProb(p, m, sd, tg) {
  const c = v => normCdf((v - m) / sd);
  if (tg.op === "le") return c(fwd(p, tg.v)); if (tg.op === "ge") return 1 - c(fwd(p, tg.v));
  const P = M.props[p]; return P.fac ? c(Math.log(tg.v * P.tol)) - c(Math.log(tg.v / P.tol)) : c(tg.v + P.tol) - c(tg.v - P.tol);
}

// 직접 학습한 모델: 후보별 예측표(변환 공간의 평균·표준편차)를 사전값으로 쓰고, 입력값이 들어오면 비슷한 구조까지 함께 고친다
let OWN = null;                          // { name, sig, props: { Dk: { mean: [], std: [], val: {} } } }
const OFFS = (() => { const o = []; let k = 0; for (let i = 0; i < nA; i++) { o.push(k); k += i < M.la ? nD : M.ld; } return o; })();   // 예측표에서의 위치
class Own {
  constructor(p, user) {
    this.p = p; this.P = M.props[p]; this.g = new GP(p, user); this.t = OWN.props[p]; const g = this.g, nv0 = this.nv0 = g.th[4] * g.sd * g.sd;
    const off = g.th[6] * g.sd * g.rows.reduce((s, r, k) => s + r.low * g.al[k], 0);      // 1 MHz 이하 측정값의 주파수 보정은 내장 모델 값을 쓴다
    this.u = user.filter(u => u.prop === p && this.t.mean[OFFS[u.a] + u.d] != null).map(u => { const [m, s, nv] = this.prior(u.a, u.d); return { ...u, s, r: fwd(p, u.value) - (u.low ? off : 0) - m, nz: nv * (u.kind === "실측" ? 0.25 : u.kind === "문헌" ? 1 : 3) + (u.low ? g.th[5] * g.sd * g.sd : 0) }; });
    const n = this.u.length, L = this.L = new Float64Array(n * n), y = new Float64Array(n), al = this.al = new Float64Array(n);
    for (let i = 0; i < n; i++) { for (let j = 0; j <= i; j++) { let v = this.cov(this.u[i].a, this.u[i].d, this.u[i].s, this.u[j]) + (i === j ? this.u[i].nz + 1e-12 : 0); for (let k = 0; k < j; k++) v -= L[i * n + k] * L[j * n + k]; L[i * n + j] = i === j ? Math.sqrt(Math.max(v, 1e-14)) : v / L[j * n + j]; } let s = this.u[i].r; for (let k = 0; k < i; k++) s -= L[i * n + k] * y[k]; y[i] = s / L[i * n + i]; }
    for (let i = n - 1; i >= 0; i--) { let s = y[i]; for (let k = i + 1; k < n; k++) s -= L[k * n + i] * al[k]; al[i] = s / L[i * n + i]; }
    this.meas = new Set(this.u.filter(u => u.kind === "실측" && !u.low).map(u => u.a + "," + u.d));
  }
  prior(i, j) { const q = OFFS[i] + j, m = this.t.mean[q], s = this.t.std[q], nv = Math.min(this.nv0, 0.75 * s * s); return [m, Math.sqrt(s * s - nv), nv]; }   // 평균, 모델 오차, 측정 재현 오차
  cov(i, j, s, u) { return s * u.s * KA[i * nA + u.a] * KD[j * nD + u.d]; }
  predict(i, j) {
    if (this.t.mean[OFFS[i] + j] == null) return this.g.predict(i, j);                     // 내 모델이 값을 주지 않은 후보는 내장 모델로
    const [m0, s, nv] = this.prior(i, j), n = this.u.length, v = []; let m = m0, red = 0;
    for (let r = 0; r < n; r++) { const k = this.cov(i, j, s, this.u[r]); m += k * this.al[r]; let q = k; for (let c = 0; c < r; c++) q -= this.L[r * n + c] * v[c]; v[r] = q / this.L[r * n + r]; red += v[r] * v[r]; }
    return [m, Math.sqrt(Math.max(s * s - red, 0) + nv * (this.meas.has(i + "," + j) ? 0.25 : 1) + 1e-12)];
  }
  similar(i, j, top) { return this.g.similar(i, j, top); }
}
function checkOwn(o) {                   // 파일 형식 검사: 문제가 있으면 이유를 돌려준다
  if (!o || o.type !== "pspi-designer-model" || !o.props || typeof o.props !== "object") return "내 모델 파일(my_model.json) 형식이 아닙니다.";
  if (o.sig !== M.sig) return "후보 목록이 이 프로그램과 다릅니다. 이 버전의 model.json으로 예측을 다시 만들어 주세요.";
  const n = OFFS[nA - 1] + M.ld, ps = Object.keys(o.props); if (!ps.length) return "들어 있는 물성이 없습니다.";
  for (const p of ps) { const t = o.props[p]; if (!PROPS.includes(p)) return `모르는 물성입니다(${p}).`; if (!t || !Array.isArray(t.mean) || !Array.isArray(t.std) || t.mean.length !== n || t.std.length !== n) return `${p}의 후보 수가 ${n}개가 아닙니다.`;
    for (let k = 0; k < n; k++) if (t.mean[k] != null && !(Number.isFinite(t.mean[k]) && Number.isFinite(t.std[k]) && t.std[k] > 0)) return `${p}의 ${k + 1}번째 값이 올바르지 않습니다(표준편차는 0보다 커야 합니다).`; }
  return "";
}

let MODELS = {}, PRED = {};
function refit(user, only) { (only || PROPS).forEach(p => { MODELS[p] = OWN && OWN.props[p] ? new Own(p, user) : new GP(p, user); PRED[p] = null; }); }
function predAll(p) {                   // 모든 후보 조합의 예측을 한 번만 계산해 저장
  if (PRED[p]) return PRED[p]; const g = MODELS[p], mu = new Float64Array(nA * nD), sd = new Float64Array(nA * nD);
  for (let i = 0; i < nA; i++) for (let j = 0; j < (i < M.la ? nD : M.ld); j++) { const r = g.predict(i, j); mu[i * nD + j] = r[0]; sd[i * nD + j] = r[1]; }
  return PRED[p] = { mu, sd };
}
const EXCL = new Set(["OFB", "TFPDA", "TAPB"]);      // 반응성이 매우 낮거나 3관능이라 단독 후보에서 제외
const FAMILY = { MTAHQ: "TAHQ", MeOTAHQ: "TAHQ", TATMHQ: "TAHQ", TAHQHNA: "NAHNA", TA26NAHNA: "NAHNA", TA26NAHB: "NPDA", TATFBP: "TATFMB", "3FPPMDA": "PPMDA", "6FPPMDA": "PPMDA", DMCBDA: "CBDA", RDA: "HQDEA", BDSDA: "HQDEA",
  TpBP: "TPA", TmBP: "TPA", ATAB: "APAB", MAPAB: "APAB", ABHQ: "APAB", FPDA: "PDA", DAT: "PDA", TFMPDA: "PDA", "2DAT": "PDA", "2TFMPDA": "PDA", "33TFMB": "TFMB", mTB: "TFMB", mDA3FPPO: "mDAPPO", mDA6FPPO: "mDAPPO", "336F": "446F", "3BDAF": "HFBAPP", BAPP: "HFBAPP", PTMDA: "TMMDA", PABA: "DBA", BAPO: "TPEQ" };
const KNOWN = new Set(M.R.map(r => compKey(r.a, r.d)));
const isVar = (i, j) => i >= M.la || j >= M.ld;
function rank(targets, opt) {           // targets: {물성: {op, v}}
  const ps = Object.keys(targets), P = ps.map(predAll), out = [];
  for (let i = 0; i < nA; i++) for (let j = 0; j < (i < M.la ? nD : M.ld); j++) {
    if (EXCL.has(M.DI[j].id)) continue; if (!opt.variants && isVar(i, j)) continue; if (opt.only && !isVar(i, j)) continue; if (opt.noF && (M.DA[i].f[1] || M.DI[j].f[1])) continue;
    const q = i * nD + j; let lp = 0, cf = 0, each = {};
    ps.forEach((p, k) => { const h = hitProb(p, P[k].mu[q], P[k].sd[q], targets[p]), c = confidence(p, P[k].sd[q]); each[p] = { m: P[k].mu[q], sd: P[k].sd[q], hit: h, conf: c }; lp += Math.log(Math.max(h, 1e-6)); cf += c; });
    out.push({ i, j, score: Math.exp(lp / ps.length), conf: cf / ps.length, each });
  }
  out.sort((a, b) => b.score - a.score);
  const pick = [], ca = {}, cd = {}, cp = {};    // 같은 골격만 나오지 않게 계열 쌍은 1개, 한쪽 계열은 2개까지
  const fam = m => { const k = m.p || m.id; return FAMILY[k] || k; };
  for (const o of out) { const fa = fam(M.DA[o.i]), fd = fam(M.DI[o.j]); if ((ca[fa] || 0) >= 2 || (cd[fd] || 0) >= 2 || cp[fa + fd]) continue; cp[fa + fd] = 1; ca[fa] = (ca[fa] || 0) + 1; cd[fd] = (cd[fd] || 0) + 1; pick.push(o); if (pick.length >= opt.n) break; }
  return { pick, total: out.length };
}
