/* Real browser test. Run with Playwright and Edge while the local server is running. */
const path = require("node:path");
const fs = require("node:fs");
const assert = require("node:assert/strict");
const {chromium} = require(require.resolve("playwright",{paths:[process.cwd(),path.resolve(process.execPath,"../../node_modules")]}));
const base = "http://127.0.0.1:"+(Number(process.argv[2])||8765);
const results=path.join(__dirname,"_live");
fs.mkdirSync(results,{recursive:true});

(async()=>{
 const browser=await chromium.launch({channel:"msedge",headless:true});
 const p=await browser.newPage({viewport:{width:1440,height:960},locale:"ko-KR"});
 const errors=[];
 const visited=new Set();
 const l=sel=>p.locator(sel).first(), click=sel=>l(sel).click({timeout:7500});
 const wait=async (sel,n=1)=>{
   await p.waitForFunction(([sel,n])=>document.querySelector("#in-progress").hidden&&document.querySelectorAll(sel).length===n,[sel,n],{timeout:160000});
   const failures=await p.locator("#results .notice").allTextContents();
   for(const line of failures)assert.doesNotMatch(line,/오류|실패|표준 형식|확인하세요\. 모델|찾을 수 없는|메모리|연결할 수 없/);
 };
 const snap=name=>p.screenshot({path:path.join(results,name+".png")});
 const fit=async()=>assert.ok(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+2),"Horizontal overflow");
 p.on("pageerror",e=>{errors.push(e.message);console.error("page",e.message)});
 p.on("console",m=>{if(m.type()==="error"&&!m.text().includes("status of"))errors.push(m.text().slice(0,250))});
 p.on("response",r=>{if(r.status()>=400&&r.url().includes("/api/run"))console.log("HTTP",r.status())});
 p.on("response",r=>{
   if(r.url()===base+"/api/run"&&r.ok()) visited.add(r.request().postDataJSON().action);
 });
 const all=process.argv.includes("--all");
 async function toolsTest(){
   const aspirin="CC(=O)Oc1ccccc1C(=O)O", amine="CN(C)CCOC(c1ccccc1)c1ccccc1";
   const run=async(form,action)=>{
     console.log("UI",action);
     await click("#"+form+"-form [type=submit]");await wait("[data-result="+action+"]");
   };
   await click("[data-view=reaction]");
   const standard=["CC(=O)OC(C)=O.O=C(O)c1ccccc1O",aspirin];
   for(const action of ["conditions","forward","atom_map","classification","analogs","selectivity","impurity"]){
     const [left,right]=action==="selectivity"?
        ["CC(COc1n[nH]cc1)C.CC(C)(OC(c1c(Cl)nc(Cl)cc1)=O)C","CC(OC(c1ccc(n2ccc(OCC(C)C)n2)nc1Cl)=O)(C)C"]:
        action==="impurity"?["Oc1ccc(Br)cc1.Sc1cccc(Br)c1",""]:standard;
     await p.fill("#reactants",left);await p.fill("#products",right);await p.fill("#reagents","");
     await p.selectOption("#reaction-tool",action);
     await run("reaction",action);
     if(action==="conditions"){
        await click("[data-condition]");assert.equal(await p.inputValue("#reaction-tool"),"forward");
        assert.ok(await p.inputValue("#reagents"));
     }
     if(action==="forward")assert.match(await l(".report").innerText(),/목표 일치/);
   }
   await click("[data-view=molecule]");
   for(const action of ["complexity","site_selectivity","descriptors","qm","value","fastsolv","solubility","fusion"]){
     await p.selectOption("#mol-tool",action);
     const sol=["fastsolv","solubility","fusion"].includes(action);
     await p.fill("#target",sol?"C(CCC(=O)O)CC(=O)O":action==="value"?amine:action==="descriptors"?"CCO":"Cc1ccccc1");
     if(sol) await p.fill("#sol","CC(=O)O");
     await run("mol",action);
   }
   await click("[data-view=retro]");
   await p.fill("#target",amine);await p.selectOption("#search-type","tree_star");await run("retro","tree_star");
   await p.fill("#target",aspirin);await p.selectOption("#search-type","retro");await run("retro","retro");
   const png=await p.request.get(base+"/api/draw?s="+encodeURIComponent(aspirin));
   await p.setInputFiles("#mol-image",{name:"structure.png",mimeType:"image/png",buffer:await png.body()});
   await wait("[data-result=ocsr]");assert.ok((await l(".report").innerText()).includes(aspirin));
   console.log("All browser tools",visited.size,[...visited].join(" "));
   assert.equal(visited.size,27); // 26 ASKCOS actions plus RDKit canonicalization
 }
 try{
   await p.goto(base,{waitUntil:"networkidle"});
   await fit();await snap("designer");
   assert.equal(await p.locator("[data-card]").count(),5);
   assert.equal(await l("[data-pair]").getAttribute("data-pair"),"9,49");
   if(process.argv.includes("--storage")){
     const item=await p.evaluate(()=>({aid:M.DA[0].s,did:M.DI[0].s,prop:"CTE",value:13,kind:"실측",t:"2026-01-01"}));
     const key="pspi-designer-updates";
     for(const value of [{},[null,{...item,value:null},item]]){
        await p.evaluate(([k,x])=>localStorage.setItem(k,JSON.stringify(x)),[key,value]);
        await p.reload();await click("[data-tab=log]");
        assert.equal(await p.locator("#ulog tbody tr").count(),Array.isArray(value)?1:0);
     }
     const updates=[item,{...item,t:"2026-01-02"},{...item,value:null},{...item,value:""},{...item,low:"false"}];
     await p.setInputFiles("#imp",{name:"measurements.json",mimeType:"application/json",
       buffer:Buffer.from(JSON.stringify({type:"pspi-designer-updates",updates}))});
     await p.waitForFunction(()=>document.querySelectorAll("#ulog tbody tr").length===2,null,{timeout:5000});
     await p.reload();await click("[data-tab=log]");await click("[data-del]");
     assert.equal(await p.locator("#ulog tbody tr").count(),1);
     await p.evaluate(()=>{Storage.prototype.setItem=()=>{throw Error("quota")}});
     await click("[data-del]");assert.equal(await p.locator("#ulog tbody tr").count(),1);
     assert.match(await l("#toast").innerText(),/기록을 유지/);
     assert.deepEqual(errors,[]);console.log("Malformed storage, import, delete, failed write OK");return;
   }
   await click("#connect");await p.waitForSelector("#services .pill",{timeout:10000});assert.match(await l("#connection-status").innerText(),/연결했습니다/);await click("#close-connect");
   await click("[data-pair]");await wait(".report",8);
   assert.match(await l("#pair-title").innerText(),/TAHQ.*TmBP/);
   assert.match(await l(".bond").innerText(),/0\.98/);
   assert.match(await l(".forward-summary").innerText(),/일치하는 후보는 [1-9][0-9]*위/);
   assert.match(await l("#pair-summary").innerText(),/152/);
   await snap("assessment");console.log("Pair and eight real assessments OK");
   await click("#choices button:nth-child(2)");await p.fill("#top-k","3");await p.check("#map-sites",{force:false,timeout:1000}).catch(async()=>{await click("#settings summary");await p.check("#map-sites")});
   await click("#retro-form [type=submit]");await wait(".step",3);
   assert.doesNotMatch(await l("#results").innerText(),/\$0\/g/);
   await l(".step").scrollIntoViewIfNeeded();await p.waitForTimeout(700);await snap("expansion");
   assert.ok(await l(".step img").evaluate(img=>img.naturalWidth>0));
   await click("[data-rxn]");assert.ok((await p.inputValue("#reactants")).length>10);
   await click("#imide");await click("#reaction-form [type=submit]");await wait("[data-result=feasibility]");
   await click("[data-view=retro]");await p.selectOption("#search-type","tree");
   await p.fill("#seconds","5");await p.fill("#paths","3");await p.uncheck("#map-sites");
   await click("#retro-form [type=submit]");await wait("[data-result=tree]");
   assert.ok(await p.locator("[data-path] option").count()>1);
   await p.selectOption("[data-path]","1");
   await l("[data-path]").scrollIntoViewIfNeeded();await snap("path");
   console.log("Expansion to verification, MCTS, alternate path OK");
   if(all||process.argv.includes("--extra")){
     const id=await l("[data-rank]").getAttribute("data-rank");
     await click("[data-rank]");await wait("[data-result=rank_paths]");
     assert.ok(await p.locator(".report tbody tr").count()>=2);
     await click("[data-view=records]");await click('[data-record="'+id+'"]');await click("[data-pmi]");await wait("[data-result=pmi]");
     assert.ok(await p.locator(".report tbody tr").count()>=2);
     console.log("Path scores and PMI via compact UDS OK");
   }
   await click("[data-view=molecule]");await p.fill("#target","CCO");
   await click("#canon");await wait("[data-result=canonicalize]");
   await click("#mol-form [type=submit]");await wait("[data-result=buyables]");
   assert.match(await l(".report").innerText(),/단독 분석/);
   if(all)await toolsTest();
   await p.fill("#target","*CC*");await click("#canon");await wait("[data-result=canonicalize]");
   assert.match(await l(".report").innerText(),/결합점/);
   await click("[data-view=records]");await fit();
   const downloaded=p.waitForEvent("download");await click("#save-results");
   const file=await (await downloaded).path();
   const report=JSON.parse(fs.readFileSync(file,"utf8"));
   assert.ok(report.pair.repeat.includes("*")&&!report.pair.model.includes("*"));
   assert.equal(report.records.filter(r=>r.error).length,1);
   await click("#back-design");await click("#screen");await wait("#comparison tbody tr",5);
   await p.setViewportSize({width:390,height:844});await fit();await snap("mobile");
   await click("[data-tab=find]");await fit();
   await click("[data-tab=combo]");await fit();await click("#cres [data-pair]");await wait(".report",8);
   await click("#back-design");assert.ok(await l("#t-combo").isVisible());
   console.log("Input rejection, export, comparison, mobile and direct pair OK");
   await click("[data-tab=log]");
   const row=await p.evaluate(()=>({aid:M.DA[0].s,did:M.DI[0].s,prop:"CTE",value:13,kind:"실측",t:"2026-01-01"}));
   const updates=[row,row,{...row,t:"2026-01-02"},{...row,value:null},{...row,value:""},{...row,low:"false"}];
   await p.setInputFiles("#imp",{name:"measurements.json",mimeType:"application/json",
      buffer:Buffer.from(JSON.stringify({type:"pspi-designer-updates",updates}))});
   await p.waitForFunction(()=>document.querySelectorAll("#ulog tbody tr").length===2,null,{timeout:6000});
   console.log("Validated import, dates and duplicates OK");
   assert.deepEqual(errors,[]);
 }catch(e){
    console.error(e,errors,(await l("body").innerText()).slice(-550));await snap("ui-failure");process.exitCode=1;
 }finally{
   if(all||process.argv.includes("--extra")){
     const stopped=await p.request.post(base+"/api/run",{data:{action:"release"},headers:{"X-PSPI":"1"},timeout:180000});
     assert.ok(stopped.ok());
   }
   await browser.close();
 }
})().catch(e=>{console.error(e);process.exitCode=1});
