"use strict";
(() => {
const el = id => document.getElementById(id);
const text = id => el(id).value.trim(), num = id => el(id).valueAsNumber, yes = id => el(id).checked;
const lines = id => text(id).split(/\r?\n/).map(s=>s.trim()).filter(Boolean);
const show = (id, visible) => el(id).hidden = !visible;
const fmtN = x => x == null || x === "" ? "—" : typeof x === "number" ? Number(x.toPrecision(5)).toLocaleString("en-US",{maximumSignificantDigits:5}) : esc(x);
const code = s => `<code>${esc(s)}</code>`;
const button = (key,value,label,style="") => `<button type="button" class="btn ${style}" data-${key}="${esc(value)}">${esc(label)}</button>`;
const saved = (name,body,type="application/json") => {
  const url = URL.createObjectURL(new Blob([body], {type}));
  const a = document.createElement("a"); a.href = url; a.download = name; a.click();
  setTimeout(()=>URL.revokeObjectURL(url),5000);
};
const detailData = (data,label="응답 상세") => `<details class="raw"><summary>${label}</summary><pre>${esc(JSON.stringify(data,null,2))}</pre></details>`;
const chip = (s,cl="")=>`<span class="pill ${cl}">${esc(s)}</span>`;
const names = {
 buyables:"구매 목록", history:"반응 이력", scscore:"합성 복잡도 · SCScore", complexity:"분자 복잡도 지표",
 site_selectivity:"반응 위치 선택성", qm:"QM 기술자", descriptors:"원자 기술자", value:"Retro* 가치 추정",
 fastsolv:"용해도 · FastSolv", solubility:"용해도 · SolProp", fusion:"용해도 · Fusion Cycle",
 feasibility:"반응 개연성 · Fast Filter", conditions:"반응 조건 추천", forward:"정반응 생성물 예측", atom_map:"원자 매핑",
 classification:"반응 분류", selectivity:"생성물 선택성", impurity:"불순물 예측", analogs:"유사체 수",
 expand:"한 단계 역합성", retro:"단일 모델 역합성", tree:"다단계 경로 · MCTS", tree_star:"다단계 경로 · Retro*",
 rank_paths:"경로 평가", pmi:"공정 질량 강도 · PMI", ocsr:"구조 이미지 판독", canonicalize:"표준 SMILES"
};
const retroModels = {
 template_relevance:["reaxys","pistachio","pistachio_ringbreaker","bkms_metabolic","reaxys_biocatalysis"],
 retrosim:["USPTO_FULL","bkms"], exact_match:["USPTO_FULL","bkms"], template_enumeration:["USPTO_50k","retrobiocat"],
 graph2smiles:["pistachio_23Q3","USPTO_FULL"],augmented_transformer:["pistachio_23Q3","USPTO_FULL"]
};
const fwd = {wldn5:["pistachio","uspto_500k"], graph2smiles:["pistachio_23Q3","USPTO_STEREO"], augmented_transformer:["pistachio_23Q3","USPTO_STEREO"]};
const choices = {forward:fwd,impurity:fwd,conditions:{quarc:[],FP:[],GRAPH:[]},atom_map:{indigo:[],rxnmapper:[],wln:[]},selectivity:{gnn:[],qm_gnn:[],qm_gnn_no_reagent:[]}};
const modelLabel = {template_relevance:"Template Relevance",retrosim:"RetroSim",exact_match:"Exact Match",template_enumeration:"Template Enumeration",graph2smiles:"Graph2SMILES",augmented_transformer:"Augmented Transformer",wldn5:"WLDN5",quarc:"QUARC",indigo:"Indigo",rxnmapper:"RXNMapper",wln:"WLN"};
const list = (id,keys) => {
  const sel = el(id), current = sel.value;
  sel.replaceChildren(...keys.map(k=>new Option(names[k] || modelLabel[k] || k,k)));
  if(keys.includes(current)) sel.value=current;
};
list("retro-backend",Object.keys(retroModels));
list("reaction-tool",["feasibility","conditions","forward","atom_map","classification","selectivity","impurity","analogs"]);
list("mol-tool",["buyables","history","scscore","complexity","site_selectivity","qm","descriptors","value","fastsolv","solubility","fusion"]);
const treeType = a => ["tree","tree_star"].includes(a);
function toggleFields(group, visible) {
  document.querySelectorAll(`[data-${group}]`).forEach(l => {
    l.hidden=!visible; l.querySelectorAll("input,select,textarea").forEach(e=>e.disabled=!visible);
  });
}
function retroFields(){
  const action=text("search-type");
  list("retro-model",retroModels[text("retro-backend")]);
  toggleFields("tree",treeType(action)); toggleFields("expand",action!=="retro");
  show("sim-label",text("retro-backend")==="retrosim"); el("sim").disabled=el("sim-label").hidden;
  el("filter-min").disabled=!yes("filter")||action==="retro";
}
function reactionFields(){
  const action=text("reaction-tool"), backends=choices[action]||{};
  list("rx-back",Object.keys(backends)); list("rx-model",backends[text("rx-back")]||[]);
  show("rx-back-l",!!el("rx-back").length); show("rx-model-l",!!el("rx-model").length);
  show("rx-k-label",["classification","forward","conditions"].includes(action));
  el("products").required=!["impurity","forward"].includes(action);
  el("rx-hint").textContent=({feasibility:"두 구조의 반응 개연성을 평가합니다. 용매·시약을 사용하지 않으며 수율을 예측하지 않습니다.",
    forward:"예측에는 반응물·시약·용매를 사용합니다. 목표 생성물은 결과 일치 여부를 확인할 때만 씁니다.",
    conditions:"시약은 선택적으로 지정할 수 있습니다. 추천 조건은 실험 검증이 필요합니다.",
    impurity:"가능한 부산물과 주요 생성물을 계산합니다. 모델에 따라 시간이 걸릴 수 있습니다."})[action]||"선택된 단계의 반응물과 생성물을 확인하세요.";
}
function molFields(){toggleFields("sol",["solubility","fusion","fastsolv"].includes(text("mol-tool")))}
for(const id of ["search-type","retro-backend","filter"])el(id).onchange=retroFields;
el("retro-form").onreset=()=>setTimeout(retroFields);
el("reaction-tool").onchange=el("rx-back").onchange=reactionFields;
el("mol-tool").onchange=molFields;
retroFields();reactionFields();molFields();

let pair=null, page="retro", sourceCard=null, active=0, queueStop=false, displayed=[], service={}, pairSignature="";
const history=[], profiles=new Map(), assessments=new Map(), routes=new Map(), forwardChecks=new Map();
const setTarget = s => {el("target").value=s;el("target-preview").replaceChildren();highlight()};
const validPrice = n => Number.isFinite(n)&&n>0, priceValue = n => validPrice(n)?fmtN(n):"가격 미확인";
const targetLabel = s => (pair?.mols.find(m=>m.s===s)?.id || (pair?.model===s?"1:1 결합체":s));
const pairSource = s => pair && s && (pair.model===s||pair.mols.some(m=>m.s===s))?pair.ids:"단독 분석";
const timestamp = () => new Date().toISOString();
function image(s, mapped=false) {
  return `<img loading="lazy" class="chem-img" alt="${esc(s)}" src="/api/draw?s=${encodeURIComponent(s)}${mapped?"&amp;map=1":""}">`;
}
document.addEventListener("error",e=>{if(e.target.matches?.(".chem-img"))e.target.hidden=true},true);
function moleculeCard(s,price){
 return `<div class="molecule">${image(s)}${code(s)}<div class="tools">${button("focusmol",s,"역합성") }${button("lookup",s,"구매 조회")}${button("copy",s,"복사")}${price!==undefined?chip(validPrice(price)?"$"+fmtN(price)+"/g":"가격 미확인"):""}</div></div>`;
}
async function api(action,payload={}){
 const r=await fetch("/api/run",{method:"POST",headers:{"Content-Type":"application/json","X-PSPI":"1"},body:JSON.stringify({action,payload})});
 const obj=await r.json(); if(!r.ok||obj.error)throw Error(obj.error||"요청 실패");
 return obj;
}
async function status(){
 try{
   const res=await fetch("/api/status");
   service=await res.json();
   if(!res.ok)throw Error("서비스 상태를 확인하지 못했습니다.");
 }catch(e){service={online:false,message:"Python 서버에 연결할 수 없습니다. 시작 프로그램을 다시 실행하세요."}}
 const ready=Object.values(service.modules||{}).filter(Boolean).length;
 el("connect").classList.toggle("online",!!service.online);
 el("connect").textContent=service.online?`09.askcos 연결됨 · ${ready}개 준비`:"09.askcos 연결 확인";
 el("connection-status").textContent=service.message+(service.manage?` 가용 메모리 ${(service.available_mb/1024).toFixed(1)} GB. 필요한 모델만 실행합니다.`:" 자동 시작을 지원하지 않는 환경입니다.");
 el("services").innerHTML=Object.entries(service.modules||{}).map(([k,r])=>`<div>${esc(k)} ${chip(r?"준비":"중지 / 대기",r?"positive":"")}</div>`).join("");
 el("boot").disabled=!service.manage;el("cool").disabled=!service.started?.length||!!active;
 show("service-note",!service.online);
 el("service-note").textContent=service.online?"":"09.askcos에 연결되지 않았습니다. 상단에서 연결 상태를 확인하세요. 구조와 물성은 계속 볼 수 있습니다.";
 if(active)el("busy-detail").textContent=service.busy||"로컬 모델 응답 대기 중";
}
el("connect").onclick=()=>{el("connection").showModal();status()};
el("close-connect").onclick=()=>el("connection").close();
el("probe").onclick=status;
for(const [id,action] of [["boot","connect"],["cool","release"]])el(id).onclick=async()=>{
 el(id).disabled=true;el("connection-status").textContent="처리 중…";
 try{await api(action);await status()}catch(e){el("connection-status").textContent=e.message;el(id).disabled=false}
};
status();
function view(mode){
 page=mode;
 document.querySelectorAll("[data-view]").forEach(b=>b.setAttribute("aria-pressed",String(b.dataset.view===page)));
 show("lab-input",mode!=="records");show("molecule-input",mode==="retro"||mode==="molecule");
 show("retro-form",mode==="retro");show("mol-form",mode==="molecule");show("reaction-form",mode==="reaction");
 if(mode==="records")renderRecords();else{displayed=[];el("results").replaceChildren()}
}
function highlight(){
 document.querySelectorAll("[data-target]").forEach(b=>b.classList.toggle("selected",b.dataset.target===text("target")));
}
el("target").oninput=()=>{highlight();el("target-preview").replaceChildren()};
function loadRx(left,right,agents="",solvent=""){
 el("reactants").value=left;el("products").value=right;el("reagents").value=agents;el("solvent").value=solvent;
}
function imide(){if(pair)loadRx(pair.mols.map(x=>x.s).join("."),pair.model)}
function openPair(i,j,origin=null){
 const mols=[M.DA[i],M.DI[j]];
 if(!mols[0]||!mols[1]||!CHEM.models[i]?.[j])return;
 pair={i,j,mols,ids:mols.map(m=>m.id).join(" + "),model:CHEM.models[i][j]};
 sourceCard=origin||sourceCard;
 el("pair-title").textContent=mols.map(mname).join(" + ");
 el("choices").innerHTML=mols.map((m,k)=>button("target",m.s,(k?"디아민 · ":"이무수물 · ")+m.id)).join("")+button("target",pair.model,"1:1 결합체");
 setTarget(mols[0].s);imide();view("retro");renderPair();
}
function activate(){
 document.querySelector('[data-tab="synth"]').click();
 window.scrollTo({top:0,behavior:"instant"});
}
el("back-design").onclick=()=>{
 const back=sourceCard?.closest("#t-combo")?"combo":"find";
 document.querySelector(`[data-tab="${back}"]`).click();
 if(back==="find"&&pair)document.querySelector(`#res [data-card="${pair.i},${pair.j}"]`)?.scrollIntoView({block:"start"});
};
function priceLabel(rec){
 if(!rec)return "미조회";
 if(rec.error)return "조회 오류";
 if(!rec.data.length)return "DB 미등재";
 const prices=rec.data.map(x=>x.ppg).filter(validPrice);
 return prices.length?`$${fmtN(Math.min(...prices))}/g부터`:`목록 ${rec.data.length}건 · 가격 미확인`;
}
function routeLabel(rec){
 if(!rec)return "미탐색";
 if(rec.error)return "탐색 오류";
 const ps=rec.data.paths;
 if(!ps.length)return "한도 내 경로 없음";
 const done=ps.filter(p=>p.leaves.length&&p.leaves.every(l=>l.terminal===true));
 return done.length?`종단 도달 ${done.length}개`:`종단 미확인 ${ps.length}개`;
}
function forwardSummary(r){
 if(!r)return "조합을 평가하면 WLDN5가 두 단량체에서 예측한 생성물과 목표 구조를 비교합니다.";
 if(r.error)return "정반응 비교 실패 · "+esc(r.error);
 const match=r.data.find(x=>x.target_match);
 const label=match?"목표 결합체와 일치하는 후보는 "+fmtN(match.rank)+"위입니다.":
   r.data.length?"상위 "+r.data.length+"건에서 일치를 확인하지 못했습니다.":"예측 후보가 없습니다.";
 return "WLDN5 · 시약 없이 두 단량체만 입력했을 때 "+label+" "+button("record",r.id,"정반응 결과");
}
function renderPair(){
 if(!pair)return;
 const {i,j,mols,ids,model}=pair;
 const a=assessments.get(ids);
 const profile=(m,n)=>{
   const info=CHEM.monomers[m.id], p=profiles.get(m.s)||{}, h=p.history?.data, route=routes.get(m.s);
   return `<article class="side-mol"><div class="spread"><span class="eyebrow">${n?"디아민":"이무수물"}　/　${esc(m.id)}</span>${chip(m.p?"변형":"기본 단량체")}</div>
   <h3>${esc(mname(m))}</h3>${svg(m)}<div class="formula">${info.formula}　·　${info.mw} g/mol</div>
   <dl><dt>구매 목록</dt><dd>${esc(priceLabel(p.buyables))}</dd><dt>사용 이력 (반응물 / 생성물)</dt><dd>${h?fmtN(h.as_reactant)+" / "+fmtN(h.as_product):p.history?.error?"오류":"미조회"}</dd>
   <dt>SA / SCScore</dt><dd>${info.sa} / ${p.scscore?.error?"오류":fmtN(p.scscore?.data?.score)}</dd><dt>역합성</dt><dd>${esc(routeLabel(route))}</dd></dl>
   <div class="tools">${button("focusmol",m.s,"경로 탐색")}${button("lookup",m.s,"구매 상세")}${route?button("record",route.id,"경로 보기"):""}</div>
   <details><summary>구조와 출처</summary><small>${esc(m.full||m.p+" · "+m.how)}</small>${code(m.s)}${button("copy",m.s,"SMILES 복사")}</details></article>`;
 };
 el("pair-summary").innerHTML=`<div class="spread"><span class="hint">구매 DB 가격은 참고용입니다. SA(1~10)와 SCScore(1~5)는 높을수록 구조가 복잡합니다.</span>
 <button class="btn accent" id="assess">${a?"조합 다시 평가":"두 단량체와 결합 평가"}</button></div>
 <div class="molecule-pair">${mols.map(profile).join("")}</div>
 <article class="bond"><div class="spread"><h3>1:1 이미드 결합 모델</h3>${chip(a?.error?"평가 오류":a?`Fast Filter　${fmtN(a.data.score)}`:"평가 전",a&&!a.error?"positive":"")}</div>
 <p>이무수물과 디아민 사이에 이미드 고리 하나를 만들고 반대쪽에 각각 무수물과 아민을 남긴 구조입니다. 물을 제외한 주생성물로 평가합니다. 점수는 실험 수율이나 고분자 전체의 중합 성공률을 뜻하지 않습니다.</p>
 <p class="forward-summary">${forwardSummary(forwardChecks.get(ids))}</p>
 <div class="tools">${button("modelrx",1,"결합 반응 검증")}${button("focusmol",model,"결합체 역합성")}${button("treepair",1,"두 단량체 다단계 탐색")}</div>
 <details><summary>결합체와 PI 반복단위 비교</summary>${image(model)}${smilesRow("1:1 결합체",model)}${smilesRow("PI 반복단위",M.poly[i][j])}
 <p>연결점(*)이 있는 반복단위는 ASKCOS에 전송하지 않습니다. RDKit ${CHEM.rdkit}에서 결합을 역으로 끊어 두 원료가 복원됨을 확인했습니다. 비대칭 단량체의 경우 한 가지 연결 방향만 나타냅니다.</p></details>
 <details><summary>이 조합의 물성 예측</summary>${propTable(i,j,targets())}</details></article>`;
 updateBadges();
}
function updateBadges(){
 document.querySelectorAll("[data-assessed]").forEach(node=>{
   const [i,j]=node.dataset.assessed.split(","),m=[M.DA[i],M.DI[j]];
   const a=assessments.get(m.map(x=>x.id).join(" + "));
   if(m.some(x=>profiles.has(x.s)))node.textContent=m.map(x=>x.id+" · "+priceLabel(profiles.get(x.s)?.buyables)).join("　/　")+(a&&!a.error?"　/　결합 점수 "+fmtN(a.data.score):"");
 });
}

const table = (heads,rows)=>`<div class="scroll"><table class="dt"><thead><tr>${heads.map(k=>`<th>${k}</th>`).join("")}</tr></thead><tbody>${rows.map(row=>`<tr>${row.map(x=>`<td>${x}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`;
const metrics = data => table(["항목","결과"],Object.entries(data).filter(([,v])=>v!==null).map(([k,v])=>[esc(k),Array.isArray(v)?v.map(fmtN).join(" · "):typeof v==="object"?detailData(v):fmtN(v)]));
const warning = s => `<p class="notice">${esc(s)}</p>`;
function mapWarning(reaction){
 if(!reaction)return "";
 const parts=reaction.split(">");
 const atoms=s=>[...s.matchAll(/\[\d*([A-Za-z][a-z]?)[^\]]*?:(\d+)\]/g)].map(m=>[m[2],m[1].toUpperCase()]);
 const left=atoms(parts[0]), right=atoms(parts[2]||""), dict=new Map(left);
 if(!right.length||dict.size!==left.length||new Map(right).size!==right.length||right.some(([i,s])=>dict.get(i)!==s))
   return warning("원자 매핑 번호가 누락·중복되었거나 같은 번호의 원소가 다릅니다. 이 대응을 사용하기 전에 반응 검증에서 다른 매핑 모델로 확인하세요.");
 return "";
}
function step(row, index, prices={}){
 const {reactants:left,products:right}=row;
 const atoms = s=>new Set((s.match(/Br|Cl|[A-Z]|[cnospb]/g)||[]).map(s=>s.length===1?s.toUpperCase():s));
 const present=atoms(left), missing=[...atoms(right)].filter(a=>!present.has(a)&&a!=="H");
 const chips=[row.plausibility==null?"":chip("Fast Filter "+fmtN(row.plausibility),"positive"),
   row.score==null?"":chip("모델 "+fmtN(row.score)),row.scscore==null?"":chip("SCScore "+fmtN(row.scscore)),
   row.cluster_id==null?"":chip("군집 "+row.cluster_id)];
 return `<div class="step"><div class="spread"><b>${row.rank?"후보 "+fmtN(row.rank):"반응 "+(index+1)+" · 깊이 "+fmtN(row.depth)}</b><div class="tools">${chips.join("")}</div></div>
 ${missing.length?warning("반응물에서 확인되지 않는 생성물 원소 · "+missing.join(", ")+"　누락된 시약과 원자 수지를 확인하세요."):""}
 <div class="flow"><div>${left.split(".").map(s=>moleculeCard(s,row.prices?.[s]?.ppg??prices[s])).join("")}</div><b aria-label="생성 방향">→</b>${moleculeCard(right)}</div>
 <div class="tools">${button("rxn",left+">>"+right,"이 반응 검증","accent")}${button("copy",row.reaction,"반응식 복사")}</div>
 ${mapWarning(row.mapped_smiles)}${row.mapped_smiles?`<details><summary>반응 위치와 원자 매핑</summary>${image(row.mapped_smiles,true)}${code(row.mapped_smiles)}</details>`:""}
 ${row.rank?detailData(row,"템플릿과 단계 정보"):""}</div>`;
}
function pathView(p){
 const prices=Object.fromEntries(p.leaves.map(l=>[l.smiles,l.price]));
 return `<div class="tools">${chip("깊이 "+p.depth)}${chip("출발물질 "+p.leaves.length)}${validPrice(p.precursor_cost)&&p.leaves.every(l=>validPrice(l.price))?chip("원료 단가 합 "+fmtN(p.precursor_cost)+" $/g"):""}${p.depth<=1?chip("점수 평가 대상 외"):p.score!=null?chip("점수 "+fmtN(p.score)):""}${p.depth>1&&p.cluster_id!=null?chip("군집 "+p.cluster_id):""}</div>
 ${p.leaves.every(l=>l.terminal===true)?"":warning("일부 말단 물질의 탐색 종료 조건을 확인할 수 없습니다.")}
 ${p.steps.map((r,i)=>step(r,i,prices)).join("")||"<p>추가 반응 단계가 없습니다.</p>"}
 <details><summary>경로 말단 물질</summary>${table(["SMILES","단가 ($/g)","종료 조건"],p.leaves.map(l=>[code(l.smiles),priceValue(l.price),l.terminal?"충족":"미확인"]))}</details>`;
}
function treeView(r){
 const {paths,stats}=r.data;
 return `<div class="spread"><b>${esc(routeLabel(r))}</b><span>${fmtN(stats.total_chemicals)}개 물질 · ${fmtN(stats.total_reactions)}개 반응 탐색</span></div>
 ${paths.length?`<p class="hint">표적에서 출발물질 쪽으로 표시합니다. 종료 조건은 구매·보유 설정에 따라 달라집니다. 제안된 경로는 시약이나 반응 계수가 빠질 수 있습니다.</p>
 <div class="tools"><select aria-label="경로 선택" data-path="${r.id}">${paths.map((p,i)=>`<option value="${i}">경로 ${i+1}　·　${p.steps.length}개 반응　·　깊이 ${fmtN(p.depth)}</option>`).join("")}</select>
 ${paths.some(p=>p.depth>1)?button("rank",r.id,"다단계 경로 점수"):chip("점수는 깊이 2부터 지원")}${button("pmi",r.id,"PMI 추정")}</div><div id="route-${r.id}">${pathView(paths[0])}</div>`:warning("탐색 시간과 제외 목록, 구매 조건을 조정해 보세요. 경로가 없다는 결과만으로 합성 가능성을 배제할 수 없습니다.")}
 ${detailData(stats,"경로 탐색 통계")}`;
}
function agents(row){
 return (row.agents||[]).filter(a=>a.role!=="REACTANT").map(a=>a.smi_or_name||a).filter(a=>typeof a==="string").join(".");
}
function resultBody(r){
 const {action:a,data:d,payload:q}=r;
 if(r.error)return warning(r.error);
 if(treeType(a))return treeView(r);
 if(Array.isArray(d)&&!d.length)return warning(a==="buyables"?"이 구조가 구매 DB에 없습니다. 실제 판매 가능 여부는 별도 확인이 필요합니다.":"해당 입력과 설정으로 반환된 후보가 없습니다.");
 switch(a){
 case "retro":case "expand":return d.map((row,i)=>{const ref=a==="retro"&&r.raw.result[0]?.[i];return step(row,i)+(ref?.reaction_id?detailData(ref.reaction_data||ref,"반응 선례 · "+esc(ref.reaction_id)):"")}).join("");
 case "buyables":return table(["구조","출처","단가 ($/g)","납기"],d.map(x=>[code(x.smiles),esc(x.source),priceValue(x.ppg),fmtN(x.lead_time)]));
 case "history":return metrics({"반응물로 기록된 건수":d.as_reactant,"생성물로 기록된 건수":d.as_product});
 case "conditions":return table(["순위","조건 물질","온도 (모델 원값)","점수","정반응 검증"],d.map((x,i)=>[fmtN(x.rank),code(agents(x))+detailData(x,"당량과 조건"),fmtN(x.temperature),fmtN(x.score),button("condition",r.id+","+i,"시약 적용")]));
 case "feasibility":return `<strong class="big-number">${fmtN(d.score)}</strong>　Fast Filter<p class="hint">입력한 반응물에서 이 생성물이 형성되는 반응의 개연성입니다. 수율·전환율의 예측값으로 사용할 수 없습니다.</p>${image(q.reactants+">>"+q.products)}`;
 case "forward":case "selectivity":return (a==="forward"&&q.products?`<p>${d.some(x=>x.target_match)?"목표 생성물과 일치하는 구조가 있습니다.":"상위 예측에서 목표와의 일치가 확인되지 않았습니다."}</p>`:"")+table(["순위","예측 구조","모델 확률","점수","다음 단계"],d.map(x=>[fmtN(x.rank),image(x.outcome||x.smiles)+code(x.outcome||x.smiles)+(x.target_match?chip("목표 일치","positive"):""),fmtN(x.prob),fmtN(x.score),button("focusmol",x.outcome||x.smiles,"역합성")]));
 case "atom_map":return mapWarning(d.mapped_smiles)+image(d.mapped_smiles,true)+code(d.mapped_smiles)+button("copy",d.mapped_smiles,"매핑 복사");
 case "classification":return table(["분류 번호","반응명","상위 분류","모델 신뢰도"],d.map(x=>[esc(x.reaction_num),esc(x.reaction_name),esc(x.reaction_classname),fmtN(x.prediction_certainty)]));
 case "impurity":return `<h4>주생성물 예측</h4>${table(["생성물","점수"],d.predict_normal.map(x=>[code(x.outcome),fmtN(x.score)]))}<h4>불순물 포함 후보</h4>${table(["순번","생성물","분자량","근거"],d.predict_expand.map(x=>[fmtN(x.no),code(x.prd_smiles),fmtN(x.prd_mw),detailData(x,"반응 정보")]))}`;
 case "site_selectivity":return image(q.smiles)+table(["반응 유형","최고 점수 위치 (0부터)","원자별 점수"],d.map(x=>[esc(x.task),x.atom_scores.indexOf(Math.max(...x.atom_scores)),x.atom_scores.map(fmtN).join(" · ")]));
 case "rank_paths":case "pmi":return `<p>경로 탐색 기록 #${r.parent} 기준</p>`+table(["경로",a==="pmi"?"추정 PMI":"모델 점수","군집"],(d.pmis||d.scores).map((v,i)=>[i+1,a==="rank_paths"&&v===-1&&r.depths?.[i]<=1?"평가 대상 외":fmtN(v),d.clusters?.[i]===-1?"—":fmtN(d.clusters?.[i])]));
 case "ocsr":case "canonicalize":return image(d.smiles)+code(d.smiles)+button("target",d.smiles,"표적으로 사용")+button("copy",d.smiles,"복사")+(a==="ocsr"?warning("인식 결과를 원본 그림과 대조한 뒤 사용하세요."):"");
 default:return metrics(d);
 }
}


function render(r){
 const opt=r.payload.options||{}, head=`<div class="spread"><h3>#${r.id}　${esc(names[r.action])}</h3>${button("export",r.id,"JSON 저장")}</div>
 <p class="hint">${esc([r.source,opt.backend,opt.model_name,r.time.slice(0,19).replace("T"," ")+" UTC"].filter(Boolean).join(" · "))}</p>
 ${code(r.subject)}`;
 let body;
 try{body=resultBody(r)}catch(e){body=warning("표준 형식으로 표시하지 못했습니다. 결과 파일을 확인하세요.");console.error(e)}
 return `<article class="report" data-result="${r.action}">${head}${body}${detailData(r.payload,"요청 설정")}</article>`;
}
const byId = id=>history.find(r=>r.id===Number(id));
function renderRecords(){
 const rows=history.slice().reverse().map(r=>[button("record",r.id,"#"+r.id+" "+names[r.action]),esc(r.source)+code(r.subject),r.error?warning(r.error):chip("완료","positive"),esc(new Date(r.time).toLocaleTimeString()),button("export",r.id,"저장")]);
 el("results").innerHTML=`<article class="report"><h3>검토 기록</h3><p>현재 탭에서 최근 60건을 보관합니다. 새로고침 전에 필요한 결과를 내보내세요. 원본 이미지 파일은 저장하지 않습니다.</p>${rows.length?table(["항목","대상","상태","시각","JSON"],rows):"아직 분석 기록이 없습니다."}</article>`;
}
function remember(r){
 history.push(r);
 if(history.length>60){
   const old=history.shift();
   for(const map of [assessments,forwardChecks,routes])for(const [k,v] of map)if(v===old)map.delete(k);
   if(profiles.get(old.payload.smiles)?.[old.action]===old)delete profiles.get(old.payload.smiles)[old.action];
 }
 el("count").textContent=history.length;
 if(["history","buyables","scscore"].includes(r.action)){
   const s=r.payload.smiles;
   if(!profiles.has(s))profiles.set(s,{});
   profiles.get(s)[r.action]=r;
 }
 if(treeType(r.action))routes.set(r.payload.smiles,r);
 if(r.imide)assessments.set(r.source,r);
 if(r.baseline)forwardChecks.set(r.source,r);
}
function scrollDesk(){document.querySelector(".desk").scrollIntoView({block:"start"})}
function scrollResults(){el("in-progress").hidden?el("results").scrollIntoView():el("in-progress").scrollIntoView()}
let sequence=0, comparisons=[];
function compare(){
 show("comparison",!!comparisons.length);
 el("comparison").innerHTML=comparisons.length?`<h3>추천 후보 조달 비교</h3>${table(["물성 순위","이무수물","디아민","검토"],comparisons.map(([i,j],k)=>[k+1,...[M.DA[i],M.DI[j]].map(m=>esc(m.id)+" · "+esc(priceLabel(profiles.get(m.s)?.buyables))),button("compare",i+","+j,"선택")]))}<p class="hint">조달 결과는 물성 순위에 영향을 주지 않습니다. 구매 DB에 등재된 가격은 실시간 견적과 다를 수 있습니다.</p>`:"";
}
async function batch(tasks,scroll=true){
 if(active)return toast("진행 중인 분석을 마친 뒤 실행하세요.");
 if(!tasks.length)return;
 const origin=pair, from=page, group=[];
 displayed=group;queueStop=false;active=1;
 el("results").replaceChildren();
 const panel=el("in-progress");
 panel.innerHTML=`<div class="spread"><div><b id="busy"></b><div id="busy-detail"></div></div>${tasks.length>1?button("stop",1,"이후 작업 중단"):""}</div>`;
 show("in-progress",true);
 if(scroll)scrollResults();
 const timer=setInterval(status,3200);
 try{
   for(const [i,task] of tasks.entries()){
     if(queueStop)break;
     const {action,payload,imide,parent}=task;
     const subject=payload.smiles||payload.reactions?.[0]||(payload.reactants?payload.reactants+">"+(payload.reagents||"")+">"+(payload.products||""):parent?"경로 #"+parent+" · "+task.parentTarget:"구조 이미지");
     el("busy").textContent=`${i+1}/${tasks.length}　${names[action]} · ${targetLabel(subject).slice(0,65)}`;
     const r={id:++sequence,time:timestamp(),source:task.source||"단독 분석",baseline:task.baseline,action,subject,imide,parent,parentTarget:task.parentTarget,depths:task.depths,
        payload:payload.image?{image:"원본 제외"}:payload.uds?{...payload,uds:undefined}:payload};
     try{Object.assign(r,await api(action,payload))}
     catch(e){r.error=e.message}
     remember(r);group.push(r);
     if(origin===pair){renderPair();compare()}
     if(page==="records")renderRecords();
     else if(displayed===group&&page===from)el("results").insertAdjacentHTML("beforeend",render(r));
   }
 }finally{
   clearInterval(timer);active=0;show("in-progress",false);status();
   const errors=group.filter(r=>r.error).length;
   toast(`${group.length}건 처리${errors?" · 오류 "+errors+"건":""}${queueStop?" · 대기 작업 중단":""}`);
 }
}
function assess(){
 if(!pair)return;
 const tasks=pair.mols.flatMap(m=>["buyables","history","scscore"].map(action=>({action,payload:{smiles:m.s},source:pair.ids})));
 tasks.push({action:"feasibility",source:pair.ids,imide:true,payload:{reactants:pair.mols.map(m=>m.s).join("."),products:pair.model}});
 tasks.push({action:"forward",source:pair.ids,baseline:true,payload:{reactants:pair.mols.map(m=>m.s).join("."),products:pair.model,options:{backend:"wldn5",model_name:"pistachio",top_k:10}}});
 batch(tasks,false);
}
function search(both){
 if(!el("retro-form").reportValidity())return;
 const action=text("search-type");
 const options={backend:text("retro-backend"),model_name:text("retro-model"),max_num_templates:num("templates"),max_cum_prob:num("cum"),top_k:num("top-k")};
 if(options.backend==="retrosim")options.threshold=num("sim");
 if(action!=="retro")Object.assign(options,{
   use_fast_filter:yes("filter"),filter_threshold:yes("filter")?num("filter-min"):0,retro_rerank_backend:text("ordering"),
   cluster_precursors:!!text("group"),cluster_method:text("group")||"hdbscan",return_reacting_atoms:yes("map-sites"),
   extract_template:yes("extract-tpl"),banned_chemicals:lines("ban-mols"),banned_reactions:lines("ban-rxns")});
 if(treeType(action)){
   Object.assign(options,{expansion_time:num("seconds"),max_depth:num("depth"),max_paths:num("paths"),max_branching:num("branch"),return_first:yes("first-only"),score_trees:yes("score-paths"),cluster_trees:yes("cluster-paths"),sorting_metric:text("sort"),custom_buyables:lines("owned")});
   if(text("max-ppg"))options.max_ppg=num("max-ppg");
 }
 if(!both&&!text("target"))return toast("표적 구조를 선택하세요.");
 if(both&&!pair)return toast("먼저 조합을 선택하세요.");
 batch((both?pair.mols.map(m=>m.s):[text("target")]).map(smiles=>({action,payload:{smiles,options},source:pairSource(smiles)})));
}
function verifyReaction(all){
 const selected=text("reaction-tool");
 if(!el("reaction-form").reportValidity())return;
 const reactants=text("reactants"),products=text("products"),reagents=text("reagents"),solvent=text("solvent");
 if(all&&!products)return toast("목표 생성물을 입력하세요.");
 const actions=all?["feasibility","conditions","forward"]:[selected];
 batch(actions.map(action=>{
   const options={};
   if(action===selected&&text("rx-back"))options.backend=text("rx-back");
   if(action===selected&&text("rx-model"))options.model_name=text("rx-model");
   if(["forward","conditions","classification"].includes(action))options.top_k=num("rx-k");
   const payload=action==="analogs"?{reactions:[reactants+">>"+products]}:
      {reactants,products,reagents:action==="feasibility"?"":reagents,solvent:["forward","impurity"].includes(action)?solvent:"",options};
   return {action,payload,source:pairSource(products),imide:action==="feasibility"&&pair?.model===products&&reactants===pair.mols.map(m=>m.s).join(".")};
 }));
}
function analysePaths(id,action){
 const uds=byId(id)?.raw?.result?.uds;
 if(!uds)return toast("경로 기록을 다시 불러오세요.");
 const {pathways}=uds,uuid2smiles={},node_dict=Object.create(null);
 const ids=new Set(["00000000-0000-0000-0000-000000000000"]);
 for(const path of pathways)for(const edge of path){ids.add(edge.source);ids.add(edge.target)}
 for(const uid of ids){
   const s=uds.uuid2smiles[uid];uuid2smiles[uid]=s;
   if(s)node_dict[s]=uds.node_dict[s];
 }
 if(page==="records")view("retro");
 batch([{action,parent:id,source:byId(id).source,parentTarget:byId(id).subject,depths:byId(id).data.paths.map(p=>p.depth),payload:{uds:{pathways,uuid2smiles,node_dict}}}]);
}
el("retro-form").onsubmit=e=>{e.preventDefault();search(false)};
el("both").onclick=()=>search(true);
el("mol-form").onsubmit=e=>{
 e.preventDefault();
 const action=text("mol-tool"),payload={smiles:text("target")};
 if(!payload.smiles)return toast("표적 구조를 선택하세요.");
 if(!el("temp").disabled)Object.assign(payload,{solvent:text("sol"),temperature:num("temp")});
 batch([{action,payload,source:pairSource(payload.smiles)}]);
};
el("reaction-form").onsubmit=e=>{e.preventDefault();verifyReaction(false)};
el("validate-set").onclick=()=>verifyReaction(true);
el("canon").onclick=()=>batch([{action:"canonicalize",payload:{smiles:text("target")}}]);
el("mol-image").onchange=e=>{
 const file=e.target.files[0];e.target.value="";
 if(!file)return;
 if(!["image/png","image/jpeg"].includes(file.type)||file.size>5*1024*1024)return toast("5 MB 이하 PNG 또는 JPEG 파일을 선택하세요.");
 const reader=new FileReader();
 reader.onload=()=>batch([{action:"ocsr",payload:{image:reader.result.split(",")[1]}}]);
 reader.onerror=()=>toast("이미지를 열지 못했습니다.");
 reader.readAsDataURL(file);
};
el("imide").onclick=imide;
function split(s){
 const bits=s.trim().split(">");
 if(bits.length!==3||!bits[0]||!bits[2])return toast("반응물>>생성물 형식으로 입력하세요.");
 view("reaction");loadRx(bits[0],bits[2],bits[1]);scrollDesk();
}
el("split-rxn").onclick=()=>{const s=prompt("반응물>>생성물 또는 반응물>시약>생성물");if(s)split(s)};
el("save-results").onclick=()=>saved("pspi-askcos.json",JSON.stringify({time:timestamp(),pair:pair&&{ids:pair.ids,monomers:pair.mols.map(m=>m.s),model:pair.model,repeat:M.poly[pair.i][pair.j]},targets:targets(),records:history}));


document.addEventListener("change",e=>{
 const id=e.target.dataset.path;
 if(id)el("route-"+id).innerHTML=pathView(byId(id).data.paths[e.target.value]);
});
const picks=()=>[...document.querySelectorAll("#res [data-card]")].map(c=>c.dataset.card.split(",").map(Number));
document.addEventListener("click",e=>{
 const b=e.target.closest("button");
 if(!b)return;
 const d=b.dataset;
 if(d.tab==="synth"){if(!pair)openPair(...(picks()[0]||[9,49]));else renderPair();if(comparisons.length&&pairSignature!==JSON.stringify(picks())){comparisons=[];compare()}}
 if(d.tab==="find")updateBadges();
 if(d.stop){queueStop=true;b.disabled=true;b.textContent="현재 분석 후 중단";return}
 if(d.view){view(d.view);return}
 if(d.export){saved("askcos-"+d.export+".json",JSON.stringify(byId(d.export)));return}
 if(d.record){
   const r=byId(d.record);if(!r)return toast("기록 보관 한도를 넘었습니다.");
   displayed=[r];el("results").innerHTML=render(r);scrollResults();return;
 }
 if(d.target||d.focusmol){
   if(d.focusmol||page==="records")view("retro");
   setTarget(d.target||d.focusmol);scrollDesk();return;
 }
 if(d.modelrx){view("reaction");imide();scrollDesk();return}
 if(d.rxn){split(d.rxn);return}
 if(d.condition){
   const [id,i]=d.condition.split(","), r=byId(id);
   view("reaction");loadRx(r.payload.reactants,r.payload.products,agents(r.data[i]));
   el("reaction-tool").value="forward";reactionFields();scrollDesk();return;
 }
 if(!d.pair&&!d.compare&&!d.lookup&&!d.treepair&&!d.rank&&!d.pmi&&!["assess","screen"].includes(b.id))return;
 if(active)return toast("진행 중인 분석이 완료된 뒤 실행하세요.");
 if(d.pair||d.compare){
   if(d.pair){comparisons=[];compare()}
   const [i,j]=(d.pair||d.compare).split(",").map(Number);
   openPair(i,j,d.pair?b:null);activate();assess();
 }else if(b.id==="assess")assess();
 else if(b.id==="screen"){
   comparisons=picks();pairSignature=JSON.stringify(comparisons);
   openPair(...comparisons[0],b);activate();compare();
   const unique=new Set(comparisons.flatMap(([i,j])=>[M.DA[i].s,M.DI[j].s]));
   batch([...unique].map(smiles=>({action:"buyables",source:"후보 조달 비교",payload:{smiles}})),false);
 }else if(d.lookup){
   view("molecule");setTarget(d.lookup);el("mol-tool").value="buyables";molFields();
   batch([{action:"buyables",source:pairSource(d.lookup),payload:{smiles:d.lookup}}]);
 }else if(d.treepair){
   view("retro");el("search-type").value="tree";retroFields();search(true);
 }else if(d.rank||d.pmi)analysePaths(d.rank||d.pmi,d.rank?"rank_paths":"pmi");
});
})();

