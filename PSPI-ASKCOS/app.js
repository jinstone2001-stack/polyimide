// 화면: 목표 물성 입력, 순위 후보 표시, 값 입력 업데이트, 조합 보기, 학습 데이터·신뢰도 설명
const META = {
  Dk: { n: "유전상수 Dk", u: "10 GHz", min: 2.0, max: 3.6, st: 0.05, d: 1, op: "le", v: 2.8, on: 1, f: 2 },
  Df: { n: "유전손실 Df", u: "10 GHz", min: 0.001, max: 0.02, st: 0.0005, op: "le", v: 0.004, on: 1, f: 4 },
  CTE: { n: "열팽창계수 CTE", u: "ppm/K", min: -5, max: 80, st: 1, op: "le", v: 40, on: 1, f: 0 },
  E: { n: "모듈러스", u: "GPa", min: 1, max: 12, st: 0.5, op: "ge", v: 3, on: 1, f: 1 },
  Tg: { n: "유리전이온도 Tg", u: "°C", min: 180, max: 420, st: 5, op: "ge", v: 300, on: 0, f: 0 },
  EB: { n: "신율", u: "%", min: 2, max: 60, st: 1, op: "ge", v: 10, on: 0, f: 0 } };
const OPN = { le: "이하", ge: "이상", eq: "근처" };
const $ = (s, r = document) => r.querySelector(s), $$ = (s, r = document) => [...r.querySelectorAll(s)];
const esc = s => String(s ?? "").replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const store = { get(k, d) { try { return JSON.parse(localStorage.getItem("pspi-designer-" + k)) ?? d; } catch { return d; } }, set(k, v) { try { localStorage.setItem("pspi-designer-" + k, JSON.stringify(v)); return true; } catch { return false; } } };
const defT = () => Object.fromEntries(PROPS.map(p => [p, { on: !!META[p].on, op: META[p].op, v: META[p].v }]));
const ST = Object.assign({ T: defT(), n: 5, mode: "all", noF: false, th: 50 }, store.get("state", {}));
const LIM = { Dk: [1, 10], Df: [1e-5, .5], CTE: [-30, 300], E: [.05, 30], Tg: [0, 600], EB: [.1, 400] };
function measurement(u) {
  if (!u || !PROPS.includes(u.prop) || !Number.isFinite(u.value) ||
      (u.low !== undefined && typeof u.low !== "boolean")) return null;
  const [lo, hi] = LIM[u.prop];
  const a = M.DA.findIndex(m => m.s === u.aid), d = M.DI.findIndex(m => m.s === u.did);
  if (a < 0 || d < 0 || (a >= M.la && d >= M.ld) || u.value < lo || u.value > hi) return null;
  return {a, d, aid:u.aid, did:u.did, prop:u.prop, value:u.value,
    low:["Dk","Df"].includes(u.prop) && !!u.low,
    kind:["실측","계산","문헌"].includes(u.kind) ? u.kind : "문헌",
    note:String(u.note || ""), t:String(u.t || "").slice(0, 10)};
}
const storedUpdates = store.get("updates", []);
let USER = Array.isArray(storedUpdates) ? storedUpdates.map(measurement).filter(Boolean) : [];
const fmt = (p, v) => (+v).toFixed(META[p].f).replace(/^-(0(\.0+)?)$/, "$1"), pct = c => Math.round(Math.min(c, .95) * 100);
const mname = m => m.n || `${(m.p in PN ? PN[m.p] : m.p)} 변형 (${m.id})`;
const PN = Object.fromEntries([...M.DA, ...M.DI].filter(m => m.n).map(m => [m.id, m.n]));
const svg = m => `<svg viewBox="0 0 300 150" role="img" aria-label="${esc(mname(m))} 구조"><path d="${m.g[0]}" fill="none" stroke="#16243a" stroke-width="1.4" stroke-linecap="round"/><path d="${m.g[1]}" fill="#16243a"/></svg>`;
const srcLink = s => { const x = M.SRC[s]; return !x.link ? esc(x.n) : `<a href="${esc(x.link)}" target="_blank" rel="noopener" title="공개 자료 원문">${esc(x.n)}</a>`; };
const mixName = (r, L) => r.map(([i, w]) => mname(L[i]) + (r.length > 1 ? ` ${Math.round(w * 100)}` : "")).join(" / ");
const freq = k => { if (!k.includes("@")) return ""; const f = +k.split("@")[1]; return f >= 1 ? ` (${f} GHz)` : f >= 1e-3 ? " (1 MHz)" : f >= 1e-5 ? " (10 kHz)" : " (1 kHz)"; };

// ---------- 후보 성격과 주의 ----------
function status(i, j) { return isVar(i, j) ? ["미지 구조", "s-unk", "문헌 단량체를 변형한, 데이터에 없는 단량체가 들어 있습니다"] : KNOWN.has(compKey([[i, 1]], [[j, 1]])) ? ["문헌 조합", "s-lit", "실측값이 있는 조합입니다"] : ["새 조합", "s-new", "단량체는 모두 문헌에 있지만 이 조합의 실측값은 없습니다"]; }
function notes(i, j) {
  const a = M.DA[i], d = M.DI[j], fd = (m, ids) => ids.includes(m.id) || ids.includes(m.p), out = [];
  if (fd(a, ["BTDA"]) && fd(d, ["TMMDA", "PTMDA", "MABTFMB", "TSN", "DAM"])) out.push(["감광화", "벤조페논과 오쏘 메틸의 광가교로 감광제 없이도 negative 패턴이 가능한 조합입니다."]);
  else if (d.f[8] || fd(d, ["DABA"])) out.push(["감광화", "OH·COOH 자리에 메타크릴레이트를 붙이거나 DNQ와 섞을 수 있습니다. 남은 OH는 흡습과 Df를 키웁니다."]);
  else out.push(["감광화", "HEMA 에스터 전구체(PAE)로 만들어 광가교하는 방식이 기본입니다."]);
  if (a.f[1] || d.f[1]) out.push(["PFAS", "불소가 들어 있어 규제 대상 여부를 확인해야 합니다."]);
  if (/N\(c.*\)c/.test(d.s) && fd(d, ["TPA", "TpBP", "TmBP"])) out.push(["i-line", "트리아릴아민은 365 nm 부근을 흡수하므로 투과율을 먼저 확인해야 합니다."]);
  else if (a.f[10] && d.f[10] && !d.f[1] && !a.f[1]) out.push(["i-line", "방향족끼리의 전하이동 흡수로 365 nm 투과율이 낮아질 수 있습니다."]);
  if (fd(d, ["TpBP", "TmBP", "TPA"])) out.push(["근거", "이 디아민의 유전 데이터는 한 연구실이 10 kHz에서 잰 값뿐입니다. 10 GHz 값을 먼저 확인하는 것이 좋습니다."]);
  if (!M.DA[i].n || !M.DI[j].n) { const m = !a.n ? a : d; out.push(["합성", `${PN[m.p]}에서 ${m.how}${m.how.includes("→") ? "로 바꾼" : "한"} 단량체입니다. 합성 난이도 점수는 ${m.sa}(1 쉬움 ~ 10 어려움)이고, 시판 여부는 확인하지 않았습니다.`]); }
  return out;
}
function exact(i, j) { const k = compKey([[i, 1]], [[j, 1]]), o = {}; M.R.forEach(r => { if (compKey(r.a, r.d) === k) for (const q in r.p) (o[q.split("@")[0]] ||= []).push(`${r.p[q]}${freq(q)} · ${srcLink(r.s)}`); }); USER.forEach(u => { if (u.a === i && u.d === j) (o[u.prop] ||= []).push(`${esc(u.value)}${["Dk","Df"].includes(u.prop) ? (u.low ? " (1 MHz 이하)" : " (GHz)") : ""} · 입력값(${esc(u.kind)})`); }); return o; }

// ---------- 후보 카드 ----------
function propTable(i, j, tg) {
  const ex = exact(i, j);
  return `<table class="pt"><thead><tr><th>물성</th><th>예측 (80% 범위)</th><th>목표</th><th>신뢰도</th><th>이 조합의 실측값</th></tr></thead><tbody>${PROPS.map(p => {
    const [m, s] = MODELS[p].predict(i, j), lo = inv(p, m - 1.2816 * s), hi = inv(p, m + 1.2816 * s), c = confidence(p, s), t = tg[p], h = t ? hitProb(p, m, s, t) : null;
    return `<tr class="${t ? "" : "off"}"><td>${META[p].n}<small>${META[p].u}</small></td><td><b>${fmt(p, inv(p, m))}</b> <small>${fmt(p, lo)} ~ ${fmt(p, hi)}</small></td><td>${t ? `<span class="${h >= .5 ? "ok" : "ng"}">${fmt(p, t.v)} ${OPN[t.op]}</span><small>충족 확률 ${Math.round(h * 100)}%</small>` : "–"}</td><td>${pct(c)}%</td><td class="ex">${(ex[p] || ["–"]).join("<br>")}</td></tr>`; }).join("")}</tbody></table>`;
}
function smilesRow(l, s) { return `<div class="sm"><span>${l}</span><code>${esc(s)}</code><button data-copy="${esc(s)}">복사</button></div>`; }
function evidence(i, j, ps) {
  const seen = new Map(); ps.forEach(p => MODELS[p].similar(i, j, 4).forEach(({ r, s }) => { if (r.src === undefined) return; if (!seen.has(r.src)) seen.set(r.src, s); }));
  const L = [...seen].sort((a, b) => b[1] - a[1]).slice(0, 5);
  return L.length ? `<ul class="ev">${L.map(([q, s]) => { const r = M.R[q]; return `<li><b>${esc(mixName(r.a, M.DA))} + ${esc(mixName(r.d, M.DI))}</b> <small>유사도 ${Math.round(s * 100)}%</small><br>${Object.entries(r.p).filter(([k]) => ps.includes(k.split("@")[0])).map(([k, v]) => `${k.split("@")[0] === "E" ? "모듈러스" : k.split("@")[0] === "EB" ? "신율" : k.split("@")[0]} ${v}${freq(k)}`).join(" · ") || "해당 물성 값 없음"} <span class="src">${srcLink(r.s)} ${esc(r.l)}</span></li>`; }).join("")}</ul>` : `<p class="mut">유사도 45%가 넘는 데이터가 없습니다. 예측은 전체 경향에만 기댄 값입니다.</p>`;
}
function detail(i, j, tg) {
  const ps = Object.keys(tg).length ? Object.keys(tg) : PROPS;
  return `<div class="mols"><figure>${svg(M.DA[i])}<figcaption><b>${esc(mname(M.DA[i]))}</b>${esc(M.DA[i].full || M.DA[i].how)}</figcaption></figure><figure>${svg(M.DI[j])}<figcaption><b>${esc(mname(M.DI[j]))}</b>${esc(M.DI[j].full || M.DI[j].how)}</figcaption></figure></div>
  <div class="connect-pair"><button class="btn accent" data-pair="${i},${j}">합성 검토 <span aria-hidden="true">→</span></button><span data-assessed="${i},${j}">두 단량체의 조달 가능성 · 역합성 · 이미드 결합</span></div>
  ${propTable(i, j, tg)}
  <div class="smw">${smilesRow("이무수물", M.DA[i].s)}${smilesRow("디아민", M.DI[j].s)}${smilesRow("PI 반복단위", M.poly[i][j])}</div>
  <dl class="nt">${notes(i, j).map(([a, b]) => `<dt>${a}</dt><dd>${esc(b)}</dd>`).join("")}</dl>
  <details class="evd"><summary>예측 근거 (가장 비슷한 실측 데이터)</summary>${evidence(i, j, ps)}</details>
  <button class="btn up" data-up="${i},${j}">값 입력해 업데이트</button>`;
}
const targets = () => Object.fromEntries(PROPS.filter(p => ST.T[p].on).map(p => [p, { op: ST.T[p].op, v: ST.T[p].v }]));
function run() {
  store.set("state", ST); const tg = targets(), box = $("#res");
  if (!Object.keys(tg).length) { box.innerHTML = `<p class="empty">왼쪽에서 목표 물성을 하나 이상 켜 주세요.</p>`; return; }
  let { pick, total } = rank(tg, { variants: ST.mode !== "lit", only: ST.mode === "var", noF: ST.noF, n: ST.n });
  if (!pick.length) { box.innerHTML = `<p class="empty">조건에 맞는 조합이 없습니다.</p>`; return; }
  const b = pick[0], worst = Object.entries(b.each).sort((x, y) => x[1].hit - y[1].hit)[0];
  const msg = b.score < .5 ? `<div class="warn"><b>모든 목표를 함께 만족할 가능성이 낮습니다.</b> 1순위도 물성별 충족 확률의 평균이 ${Math.round(b.score * 100)}%입니다. 가장 걸리는 목표는 <b>${META[worst[0]].n} ${fmt(worst[0], tg[worst[0]].v)} ${OPN[tg[worst[0]].op]}</b>이니, 이 목표를 완화하면 후보가 나아집니다.</div>` : "";
  box.innerHTML = `<div class="rh"><h2>추천 후보 ${pick.length}개</h2><span>${total.toLocaleString()}개 조합 · 물성 점수는 충족 확률의 기하평균</span><button class="btn" id="screen">후보별 조달 비교</button></div>${msg}` + pick.map((c, n) => {
    const [s, k, tip] = status(c.i, c.j), low = c.conf * 100 < ST.th;
    return `<article class="card" data-card="${c.i},${c.j}"><header><span class="rk">${n + 1}</span><div class="ti"><h3>${esc(mname(M.DA[c.i]))} + ${esc(mname(M.DI[c.j]))}</h3><p><span class="tag ${k}" title="${tip}">${s}</span>${low ? `<span class="tag s-low">신뢰도 ${ST.th}% 미만 · 값 입력 필요</span>` : ""}</p></div>
    <div class="nums"><div><b>${pct(c.conf)}<i>%</i></b><span>평균 신뢰도</span></div><div class="sub"><b>${Math.round(c.score * 100)}<i>%</i></b><span>물성 점수</span></div></div></header>${detail(c.i, c.j, tg)}</article>`; }).join("");
}

// ---------- 입력 패널 ----------
function panel() {
  $("#tg").innerHTML = PROPS.map(p => { const m = META[p], t = ST.T[p]; return `<div class="tp ${t.on ? "" : "off"}" data-p="${p}"><label class="tn"><input type="checkbox" data-k="on" ${t.on ? "checked" : ""}><b>${m.n}</b><small>${m.u}</small></label>
    <div class="tv"><input type="number" data-k="v" aria-label="${m.n} 목표값" step="any" value="${t.v}"><select data-k="op" aria-label="${m.n} 조건">${Object.entries(OPN).map(([k, v]) => `<option value="${k}" ${t.op === k ? "selected" : ""}>${v}</option>`).join("")}</select></div>
    <input type="range" data-k="r" aria-label="${m.n} 슬라이더" min="${m.min}" max="${m.max}" step="${m.st}" value="${t.v}"><div class="rg"><span>${m.min}</span><span>${m.max}</span></div></div>`; }).join("");
  $("#n").value = ST.n; $("#mode").value = ST.mode; $("#noF").checked = ST.noF; $("#th").value = ST.th; $("#thv").textContent = ST.th + "%";
}
let tm; const later = () => { clearTimeout(tm); tm = setTimeout(run, 120); };
$("#tg").addEventListener("input", e => {
  const b = e.target.closest(".tp"), k = e.target.dataset.k; if (!b || !k) return; const t = ST.T[b.dataset.p], num = $("[data-k=v]", b), rg = $("[data-k=r]", b);
  if (k === "on") { t.on = e.target.checked; b.classList.toggle("off", !t.on); }
  if (k === "op") t.op = e.target.value;
  if (k === "r") { t.v = +e.target.value; num.value = t.v; if (!t.on) { t.on = true; $("[data-k=on]", b).checked = true; b.classList.remove("off"); } }
  if (k === "v") { const v = parseFloat(e.target.value); const bad = !isFinite(v) || (M.props[b.dataset.p].log && v <= 0); num.classList.toggle("bad", bad); if (bad) return; t.v = v; rg.value = v; }
  later();
});
$("#n").onchange = e => { ST.n = +e.target.value; run(); }; $("#mode").onchange = e => { ST.mode = e.target.value; run(); }; $("#noF").onchange = e => { ST.noF = e.target.checked; run(); };
$("#th").oninput = e => { ST.th = +e.target.value; $("#thv").textContent = ST.th + "%"; later(); };
$("#reset").onclick = () => { Object.assign(ST, { T: defT(), n: 5, mode: "all", noF: false, th: 50 }); panel(); run(); };

// ---------- 조합 직접 보기 ----------
const optList = L => `<optgroup label="문헌·공개 자료">${L.map((m, i) => m.n ? `<option value="${i}">${esc(m.n)}</option>` : "").join("")}</optgroup><optgroup label="변형 구조">${L.map((m, i) => m.n ? "" : `<option value="${i}">${esc(PN[m.p])} · ${esc(m.how)} (${m.id.slice(1)})</option>`).join("")}</optgroup>`;
$("#ca").innerHTML = optList(M.DA); $("#cd").innerHTML = optList(M.DI);
function combo() { const i = +$("#ca").value, j = +$("#cd").value, both = i >= M.la && j >= M.ld; $("#cres").innerHTML = both ? `<p class="empty">변형 구조는 한쪽만 고를 수 있습니다. 양쪽 모두 데이터에 없으면 예측할 근거가 없습니다.</p>` : `<article class="card" data-card="${i},${j}"><header><div class="ti"><h3>${esc(mname(M.DA[i]))} + ${esc(mname(M.DI[j]))}</h3><p><span class="tag ${status(i, j)[1]}">${status(i, j)[0]}</span></p></div></header>${detail(i, j, targets())}</article>`; }
$("#ca").onchange = $("#cd").onchange = combo;

// ---------- 값 입력 업데이트 ----------
const dlg = $("#dlg"); let cur = null;
function openUp(i, j) {
  cur = [i, j]; $("#dt").textContent = `${mname(M.DA[i])} + ${mname(M.DI[j])}`; $("#up").value = Object.keys(targets())[0] || "Dk"; $("#uv").value = ""; $("#un").value = ""; $("#ue").textContent = ""; unit(); dlg.showModal(); $("#uv").focus(); }
const unit = () => { const p = $("#up").value; $("#uu").textContent = p === "Dk" || p === "Df" ? "" : META[p].u; $("#uf").parentElement.hidden = !(p === "Dk" || p === "Df"); };
$("#up").innerHTML = PROPS.map(p => `<option value="${p}">${META[p].n}</option>`).join(""); $("#up").onchange = unit;
$("#uform").onsubmit = e => {
  e.preventDefault(); const p = $("#up").value, v = parseFloat($("#uv").value), [lo, hi] = LIM[p];
  if (!isFinite(v) || v < lo || v > hi) { $("#ue").textContent = `${META[p].n} 값은 ${lo} ~ ${hi} 범위에서 입력해 주세요.`; return; }
  const [i, j] = cur, b = MODELS[p].predict(i, j);
  USER.push({ a: i, d: j, aid: M.DA[i].s, did: M.DI[j].s, prop: p, value: v, low: (p === "Dk" || p === "Df") && $("#uf").value === "low", kind: $("#uk").value, note: $("#un").value.trim(), t: new Date().toISOString().slice(0, 10) });
  const saved = store.set("updates", USER); refit(USER, [p]); const c = MODELS[p].predict(i, j); dlg.close(); refresh();
  toast(`${META[p].n} 예측 ${fmt(p, inv(p, b[0]))} → ${fmt(p, inv(p, c[0]))}, 신뢰도 ${pct(confidence(p, b[1]))}% → ${pct(confidence(p, c[1]))}%${saved ? "" : " (이 브라우저에는 저장되지 않으니 파일로 내보내 주세요)"}`);
};
$("#ucancel").onclick = () => dlg.close();
function log() {
  $("#ucount").textContent = USER.length || "";
  $("#ulog").innerHTML = USER.length ? `<table class="dt"><thead><tr><th>날짜</th><th>조합</th><th>물성</th><th>값</th><th>종류</th><th>비고</th><th></th></tr></thead><tbody>${USER.map((u, k) => `<tr><td>${esc(u.t)}</td><td>${esc(mname(M.DA[u.a]))} + ${esc(mname(M.DI[u.d]))}</td><td>${META[u.prop].n}</td><td>${esc(u.value)}${u.low ? " (1 MHz 이하)" : ""}</td><td>${esc(u.kind)}</td><td>${esc(u.note)}</td><td><button class="btn" data-del="${k}">삭제</button></td></tr>`).join("")}</tbody></table>` : `<p class="empty">아직 입력한 값이 없습니다. 후보 카드의 '값 입력해 업데이트'나 '조합 직접 보기'에서 입력할 수 있습니다.</p>`;
}
$("#exp").onclick = () => { const a = document.createElement("a"); a.href = URL.createObjectURL(new Blob([JSON.stringify({ type: "pspi-designer-updates", updates: USER }, null, 1)], { type: "application/json" })); a.download = `PSPI_구조설계_업데이트_${new Date().toISOString().slice(0, 10)}.json`; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 2000); };
$("#imp").onchange = async e => {
  const f = e.target.files[0]; e.target.value = ""; if (!f) return;
  try {
    const o = JSON.parse(await f.text()); if (o.type !== "pspi-designer-updates" || !Array.isArray(o.updates)) throw 0; let add = 0, skip = 0;
    const combined = USER.slice();
    o.updates.forEach(row => {
      const u = measurement(row);
      if (!u || combined.some(x => Object.keys(u).every(key => x[key] === u[key]))) { skip++; return; }
      combined.push(u); add++;
    });
    if (!store.set("updates", combined)) { toast("저장 공간이 부족합니다. 기록을 가져오지 않았습니다."); return; }
    USER = combined; refit(USER); refresh(); toast(`${add}건을 불러왔습니다${skip ? `. ${skip}건은 중복이거나 맞지 않아 건너뛰었습니다` : ""}`);
  } catch { toast("이 프로그램에서 내보낸 파일이 아닙니다"); }
};
function refresh() { run(); log(); if ($("#t-combo").classList.contains("on")) combo(); }
let tt; function toast(s) { const t = $("#toast"); t.textContent = s; t.classList.add("on"); clearTimeout(tt); tt = setTimeout(() => t.classList.remove("on"), 6000); }

// ---------- 공통 클릭 ----------
document.addEventListener("click", async e => {
  const c = e.target.closest("[data-copy]"), u = e.target.closest("[data-up]"), d = e.target.closest("[data-del]"), t = e.target.closest("[data-tab]");
  if (c) { try { await navigator.clipboard.writeText(c.dataset.copy); } catch { const x = document.createElement("textarea"); x.value = c.dataset.copy; document.body.append(x); x.select(); document.execCommand("copy"); x.remove(); } c.textContent = "복사됨"; setTimeout(() => c.textContent = "복사", 1200); }
  if (u) openUp(...u.dataset.up.split(",").map(Number));
  if (d) {
    const index = Number(d.dataset.del), next = USER.filter((_, i) => i !== index);
    if (!store.set("updates", next)) return toast("변경을 저장할 수 없어 기록을 유지했습니다.");
    const {prop} = USER[index]; USER = next; refit(USER, [prop]); refresh();
  }
  if (t) { $$("[data-tab]").forEach(b => { b.classList.toggle("on", b === t); b.setAttribute("aria-selected", b === t); }); $$(".tab").forEach(s => s.classList.toggle("on", s.id === "t-" + t.dataset.tab)); if (t.dataset.tab === "combo") combo(); }
});

// ---------- 신뢰도 설명 ----------
(function () {
  const V = M.val, r = V.res, cnt = {}; M.R.forEach(x => { for (const k in x.p) { const p = k.split("@")[0]; cnt[p] = (cnt[p] || 0) + 1; } });
  $("#vt").innerHTML = `<table class="dt"><thead><tr><th>물성</th><th>학습 값</th><th>허용오차</th><th>평균 오차<br><small>단량체는 아는 새 조합</small></th><th>평균 오차<br><small>처음 보는 단량체</small></th><th>실제 적중률<br><small>새 조합 / 새 단량체</small></th></tr></thead><tbody>${PROPS.map(p => { const a = r[p + "|조합 제외"], b = r[p + "|단량체 제외"], P = M.props[p], g = v => p === "Df" ? v.toFixed(4) : p === "Dk" ? v.toFixed(2) : v.toFixed(p === "E" ? 1 : 0); return `<tr><td>${META[p].n} <small>${META[p].u}</small></td><td>${cnt[p]}</td><td>${P.fac ? `${P.tol}배 이내` : `± ${P.tol}`}</td><td>${g(a.mae)} <small>(중앙값 ${g(a.med)})</small></td><td>${g(b.mae)} <small>(중앙값 ${g(b.med)})</small></td><td>${Math.round(a.hit * 100)}% / ${Math.round(b.hit * 100)}%</td></tr>`; }).join("")}</tbody></table>`;
  $("#cal").innerHTML = `<table class="dt"><thead><tr><th>프로그램이 말한 신뢰도</th><th>실제로 맞은 비율</th><th>검증 건수</th></tr></thead><tbody>${V.cal.map(c => `<tr><td>${Math.round(c[0] * 100)} ~ ${Math.round(c[1] * 100)}% <small>(평균 ${Math.round(c[3] * 100)}%)</small></td><td><b>${Math.round(c[4] * 100)}%</b></td><td>${c[2]}</td></tr>`).join("")}</tbody></table>`;
  $("#data").innerHTML = `<table class="dt"><thead><tr><th>이무수물</th><th>디아민</th>${PROPS.map(p => `<th>${p === "E" ? "모듈러스" : p === "EB" ? "신율" : p}</th>`).join("")}<th>출처</th><th>비고</th></tr></thead><tbody>${M.R.map(x => `<tr><td>${esc(mixName(x.a, M.DA))}</td><td>${esc(mixName(x.d, M.DI))}</td>${PROPS.map(p => `<td>${Object.entries(x.p).filter(([k]) => k.split("@")[0] === p).map(([k, v]) => v + `<small>${freq(k)}</small>`).join("<br>") || "–"}</td>`).join("")}<td>${srcLink(x.s)}<br><small>${esc(x.l)}</small></td><td><small>${esc(x.n)}</small></td></tr>`).join("")}</tbody></table>`;
  const w = M.R.filter(x => M.SRC[x.s].wiki); const nv = L => L.reduce((s, x) => s + Object.keys(x.p).length, 0);
  $("#dsum").textContent = `조성 ${new Set(M.R.map(x => compKey(x.a, x.d))).size}종, 물성값 ${nv(M.R)}개입니다. 이 중 ${nv(w)}개는 위키 문헌에서, ${nv(M.R) - nv(w)}개는 공개 자료에서 옮겼습니다.`;
})();
// ---------- 내 모델 ----------
function ownView() {
  const on = OWN ? Object.keys(OWN.props) : []; $("#ob").textContent = on.length ? "사용 중" : "";
  $("#olist").innerHTML = `<table class="dt"><thead><tr><th>물성</th><th>지금 쓰는 모델</th><th>평균 오차 <small>처음 보는 단량체</small></th><th>실제 적중률 <small>처음 보는 단량체</small></th></tr></thead><tbody>${PROPS.map(p => { const b = M.val.res[p + "|단량체 제외"], t = on.includes(p) ? OWN.props[p].val || {} : null, g = v => v == null ? "–" : (+v).toFixed(p === "Df" ? 4 : p === "Dk" ? 2 : p === "E" ? 1 : 0); return `<tr><td>${META[p].n}</td><td>${t ? `<b>${esc(OWN.name || "내 모델")}</b>` : "내장 모델"}</td><td>${t ? `${g(t.mae)} <small>(내장 ${g(b.mae)})</small>` : g(b.mae)}</td><td>${t ? (t.hit == null ? "–" : Math.round(t.hit * 100) + "%") : Math.round(b.hit * 100) + "%"}</td></tr>`; }).join("")}</tbody></table>`;
}
function useOwn(o, keep) { OWN = o; const ok = keep ? store.set("own", o) : true; refit(USER); refresh(); ownView(); return ok; }
$("#oimp").onchange = async e => {
  const f = e.target.files[0]; e.target.value = ""; if (!f) return; let o; try { o = JSON.parse(await f.text()); } catch { o = null; }
  const er = checkOwn(o); if (er) { $("#omsg").textContent = er; return; }
  const ok = useOwn(o, true); $("#omsg").textContent = `${o.name || "내 모델"}을 적용했습니다(${Object.keys(o.props).map(p => META[p].n).join(", ")}).${ok ? "" : " 용량이 커서 브라우저에 저장하지 못했으니, 다음에 열 때 다시 불러와 주세요."}`; };
$("#odel").onclick = () => { useOwn(null, true); $("#omsg").textContent = "모든 물성을 내장 모델로 되돌렸습니다."; };
{ let o = store.get("own", undefined); if (o === undefined) o = EMBED; if (o && !checkOwn(o)) OWN = o; }
refit(USER); panel(); run(); log(); ownView();
