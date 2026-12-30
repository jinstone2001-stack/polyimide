// 엔진 검증: Python 기준값과 일치, 업데이트 동작, 순위 결과 확인
const fs = require("fs"); global.M = JSON.parse(fs.readFileSync("model.json"));
const src = fs.readFileSync("engine.js", "utf8"); const ref = JSON.parse(fs.readFileSync("ref.json"));
(0, eval)(src.replace(/^const /gm, "var ").replace(/^let /gm, "var ").replace(/^class GP/m, "var GP = class GP"));
let t = Date.now(); refit([]); let worst = 0;
const Q = [[3, 2], [1, 0], [9, 1], [5, 40], [40, 0], [3, 100], [0, 300]];
for (const p of PROPS) Q.forEach(([i, j], k) => { const [m, s] = MODELS[p].predict(i, j); worst = Math.max(worst, Math.abs(m - ref[p][0][k]) / Math.abs(ref[p][0][k]), Math.abs(s - ref[p][1][k]) / ref[p][1][k]); });
console.log("Python 대비 최대 상대오차", worst.toExponential(2)); if (worst > 1e-4) process.exit(1);
t = Date.now(); PROPS.forEach(predAll); console.log("전체 예측 ms", Date.now() - t, "조합", 12738);
const show = (T, o) => { const r = rank(T, o); r.pick.forEach((c, n) => console.log(n + 1, (M.DA[c.i].n || M.DA[c.i].p + "[" + M.DA[c.i].how + "]") + " + " + (M.DI[c.j].n || M.DI[c.j].p + "[" + M.DI[c.j].how + "]"), "충족", c.score.toFixed(2), "신뢰", c.conf.toFixed(2), Object.entries(c.each).map(([p, e]) => p + "=" + inv(p, e.m).toPrecision(3) + "(" + e.hit.toFixed(2) + "/" + e.conf.toFixed(2) + ")").join(" "))); };
const T1 = { Dk: { op: "le", v: 2.8 }, Df: { op: "le", v: .004 }, CTE: { op: "le", v: 40 }, E: { op: "ge", v: 3 } };
for (const [nm, T, o] of [["기본", T1, { variants: true, n: 5 }], ["문헌 단량체만", T1, { variants: false, n: 5 }], ["불소 제외", T1, { variants: true, noF: true, n: 5 }], ["저Dk만", { Dk: { op: "le", v: 2.5 } }, { variants: false, n: 5 }], ["저CTE 고모듈러스", { CTE: { op: "le", v: 10 }, E: { op: "ge", v: 7 } }, { variants: false, n: 5 }]]) { console.log("==", nm); show(T, o); }
const i = 3, j = M.DI.findIndex(d => d.id === "HFBAPP"), b = MODELS.CTE.predict(i, j); refit([{ a: i, d: j, prop: "CTE", value: 55, kind: "실측" }], ["CTE"]); const c = MODELS.CTE.predict(i, j);
console.log("업데이트 6FDA+HFBAPP CTE 55 입력: 예측", b[0].toFixed(1), "→", c[0].toFixed(1), "신뢰도", confidence("CTE", b[1]).toFixed(2), "→", confidence("CTE", c[1]).toFixed(2));
