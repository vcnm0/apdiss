"use strict";
/* ===================== ДАННЫЕ МОДЕЛЕЙ (из исследования) ===================== */
const DATA = window.KRS_DATA;
const VERSION = "1.0";

/* Описание показателей: ключ в DATA, подпись, единицы, допустимый физиологический диапазон */
const VARS = {
  "Ved ОСА справа": {id:"ved", label:"Ved ОСА справа", full:"Конечная диастолическая скорость кровотока в правой общей сонной артерии", unit:"см/с", hard:[1,80], method:"Дуплексное сканирование сонных артерий", step:0.1, dec:1},
  "ТКИМ слева": {id:"tkim", orScale:0.1, label:"ТКИМ слева", full:"Толщина комплекса интима–медиа левой общей сонной артерии", unit:"мм", hard:[0.1,2.0], method:"Ультразвуковое исследование сонных артерий", step:0.01, dec:2},
  "САД ср. сут": {id:"sad", label:"САД среднесуточное", full:"Среднесуточное систолическое артериальное давление", unit:"мм рт. ст.", hard:[50,230], method:"СМАД", step:1, dec:0},
  "ХМ-ЭКГ ЧСС день": {id:"hr", label:"ЧСС днём (ХМ-ЭКГ)", full:"Средняя частота сердечных сокращений в дневные часы", unit:"уд/мин", hard:[30,230], method:"Холтеровское мониторирование ЭКГ", step:1, dec:0},
  "КФК": {id:"ck", label:"КФК", full:"Креатинфосфокиназа сыворотки крови", unit:"Ед/л", hard:[5,5000], method:"Биохимический анализ крови", step:1, dec:1},
  "СКФ": {id:"gfr", label:"СКФ", full:"Скорость клубочковой фильтрации", unit:"мл/мин/1,73 м²", hard:[5,300], method:"Расчётная, по методике, принятой в исследовании", step:1, dec:1}
};
const MODELS = {
  A:{name:"А", title:"Модель А (полная)", cut:0.70, low:0.30},
  B:{name:"Б", title:"Модель Б (упрощённая)", cut:0.53, low:0.30}
};
const S2 = { /* единицы и подписи биомаркеров этапа 2 */
  "Альдостерон":{u:"пг/мл"}, "Ангиотензин II":{u:"пг/мл"}, "АПФ":{u:"Ед/л"}, "sFlt-1":{u:"пг/мл"}, "CAVI слева":{u:""},
  "ДАД ср. сут":{u:"мм рт. ст.", l:"ДАД среднесуточное"}, "VEGF-A сыв.":{u:"пг/мл", l:"VEGF-A в сыворотке"}, "Ренин":{u:"пг/мл"}, "VEGF-A моча":{u:"пг/мл", l:"VEGF-A в моче"}
};

/* ===================== СОСТОЯНИЕ ===================== */
const state = { model:"A", values:{}, prev:50, s2:{} };
let journal = [];
const LS_J = "krs_calc_journal_v1", LS_T = "krs_calc_theme";

/* ===================== УТИЛИТЫ ===================== */
const $ = s => document.querySelector(s);
const $$ = s => Array.from(document.querySelectorAll(s));
const el = (tag, attrs={}, html="") => { const e=document.createElement(tag); for (const k in attrs) e.setAttribute(k, attrs[k]); if (html) e.innerHTML=html; return e; };
const fmt = (x, d=1) => (x==null||isNaN(x)) ? "—" : Number(x).toFixed(d).replace(".", ",");
const pct = (x, d=0) => fmt(x*100, d) + "%";
const parseNum = s => { if (s==null) return NaN; s=String(s).trim().replace(",", ".").replace(/\s/g,""); return s==="" ? NaN : Number(s); };
const logistic = z => 1/(1+Math.exp(-z));
const logit = p => Math.log(p/(1-p));
const esc = s => String(s).replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;","\"":"&quot;","'":"&#39;"}[c]));
function pfmt(p){ if (p<0.001) return "< 0,001"; return fmt(p,3); }

/* ===================== ЯДРО РАСЧЁТА ===================== */
/* Линейный предиктор z = b0 + Σ bi·xi, его стандартная ошибка по ковариационной матрице,
   вероятность P = 1/(1+e^(−z)); поправка на распространённость — сдвиг свободного члена. */
function compute(modelKey, values, prevPct){
  const M = DATA[modelKey], b = M.b, vars = M.vars;
  const x = [1];
  for (const v of vars){ const val = values[v]; if (!(isFinite(val))) return null; x.push(val); }
  let z = 0; for (let i=0;i<b.length;i++) z += b[i]*x[i];
  let varz = 0; for (let i=0;i<x.length;i++) for (let j=0;j<x.length;j++) varz += x[i]*M.cov[i][j]*x[j];
  const se = Math.sqrt(Math.max(varz,0));
  const shift = logit(prevPct/100) - logit(DATA.n.krs/(DATA.n.krs+DATA.n.hf));
  const zA = z + shift;
  const contrib = vars.map((v,i)=>({v, value:x[i+1], mean:M.means[i], c:b[i+1]*(x[i+1]-M.means[i])}));
  let zMean = b[0]; vars.forEach((v,i)=> zMean += b[i+1]*M.means[i]);
  return { z, se, zA, p:logistic(zA), lo:logistic(zA-1.96*se), hi:logistic(zA+1.96*se), pRaw:logistic(z), contrib, zMean:zMean+shift, x };
}
function zoneOf(modelKey, p){
  const m = MODELS[modelKey];
  if (p >= m.cut) return "high";
  if (p >= m.low) return "mid";
  return "low";
}
const ZONES = {
  low:{name:"Низкая вероятность", cls:"z-low", color:"var(--good)", icon:'<svg width="18" height="18" viewBox="0 0 24 24" fill="none" stroke="#0aac23" stroke-width="2.4" stroke-linecap="round"><circle cx="12" cy="12" r="10"/><path d="M7.5 12.5l3 3 6-6"/></svg>'},
  mid:{name:"Промежуточная вероятность", cls:"z-mid", color:"var(--warn)", icon:'<svg width="18" height="18" viewBox="0 0 24 24" fill="none" stroke="#c98a00" stroke-width="2.4" stroke-linecap="round"><path d="M12 3l10 18H2z"/><path d="M12 10v5M12 18h0"/></svg>'},
  high:{name:"Высокая вероятность", cls:"z-high", color:"var(--crit)", icon:'<svg width="18" height="18" viewBox="0 0 24 24" fill="none" stroke="#dc3c3d" stroke-width="2.4" stroke-linecap="round"><circle cx="12" cy="12" r="10"/><path d="M12 7v6M12 16.5h0"/></svg>'}
};
/* Характеристики модели при пороге: по таблице порогов из исследования */
function opChars(modelKey, t){
  if (Math.abs(t - MODELS[modelKey].cut) < 1e-9) return DATA[modelKey].youden;
  const tbl = DATA[modelKey].thr; let best = tbl[0];
  for (const r of tbl) if (Math.abs(r.t - t) < Math.abs(best.t - t)) best = r;
  return best;
}

/* ===================== ВВОД ===================== */
function buildInputs(){
  const box = $("#inputs"); box.innerHTML = "";
  for (const v of DATA[state.model].vars){
    const d = VARS[v], g0 = DATA.dist[v]["0"], g1 = DATA.dist[v]["1"];
    const lo = Math.min(g0.min,g1.min), hi = Math.max(g0.max,g1.max);
    const lab = el("label",{class:"f"});
    lab.innerHTML = `<span class="l">${esc(d.label)}<i>${esc(d.method)}</i></span>
      <div class="inp"><input id="in-${d.id}" data-var="${esc(v)}" inputmode="decimal" autocomplete="off" placeholder="${fmt(lo,d.dec)} – ${fmt(hi,d.dec)}"><span class="u">${esc(d.unit)}</span></div>
      <div class="hint" id="h-${d.id}">В исследовании: ${fmt(lo,d.dec)}–${fmt(hi,d.dec)} ${esc(d.unit)}; медиана КРС ${fmt(g1.med,d.dec)}, без КРС ${fmt(g0.med,d.dec)}</div>`;
    box.appendChild(lab);
    const inp = lab.querySelector("input");
    if (isFinite(state.values[v])) inp.value = fmt(state.values[v], d.dec).replace(/,0+$/,"").replace(/(,\d*?)0+$/,"$1");
    inp.addEventListener("input", () => { state.values[v] = parseNum(inp.value); validate(v); recalc(); });
    validate(v);
  }
  $("#modelNote").textContent = `AUC ${fmt(DATA[state.model].auc,3)}`;
}
function validate(v){
  const d = VARS[v], h = $("#h-"+d.id); if (!h) return true;
  const val = state.values[v], g0 = DATA.dist[v]["0"], g1 = DATA.dist[v]["1"];
  const lo = Math.min(g0.min,g1.min), hi = Math.max(g0.max,g1.max);
  h.className = "hint";
  const base = `В исследовании: ${fmt(lo,d.dec)}–${fmt(hi,d.dec)} ${d.unit}; медиана КРС ${fmt(g1.med,d.dec)}, без КРС ${fmt(g0.med,d.dec)}`;
  if (!isFinite(val)) { h.textContent = base; return false; }
  if (val < d.hard[0] || val > d.hard[1]) { h.className="hint e"; h.textContent = `Недопустимое значение (ожидается ${fmt(d.hard[0],d.dec)}–${fmt(d.hard[1],d.dec)} ${d.unit}). Проверьте единицы измерения.`; return false; }
  if (val < lo || val > hi) { h.className="hint w"; h.textContent = `⚠ Вне диапазона исследования (${fmt(lo,d.dec)}–${fmt(hi,d.dec)}): точность оценки не установлена.`; return true; }
  h.textContent = base; return true;
}
function validValues(){
  const out = {}; let ok = true; const warn = [];
  for (const v of DATA[state.model].vars){
    const d = VARS[v], val = state.values[v];
    if (!isFinite(val) || val < d.hard[0] || val > d.hard[1]) { ok=false; continue; }
    const g0=DATA.dist[v]["0"], g1=DATA.dist[v]["1"];
    if (val < Math.min(g0.min,g1.min) || val > Math.max(g0.max,g1.max)) warn.push(d.label);
    out[v] = val;
  }
  return ok ? {values:out, warn} : null;
}

/* ===================== РЕЗУЛЬТАТ ===================== */
let last = null;
function recalc(){
  const vv = validValues();
  const age = parseNum($("#age").value);
  $("#ageHint").textContent = (isFinite(age) && (age < DATA.n.age_min || age > DATA.n.age_max)) ? `⚠ Модель разработана для детей ${DATA.n.age_min}–${DATA.n.age_max} лет.` : "";
  $("#ageHint").className = "hint w";
  if (!vv){ $("#resEmpty").style.display=""; $("#resBody").style.display="none"; $("#charts").style.display="none"; last=null; return; }
  const r = compute(state.model, vv.values, state.prev);
  last = {model:state.model, values:vv.values, r, warn:vv.warn};
  renderResult(last);
}
function renderResult(L){
  const {model, r, warn} = L, M = DATA[model], m = MODELS[model];
  const zone = zoneOf(model, r.p), Z = ZONES[zone];
  $("#resEmpty").style.display="none"; $("#resBody").style.display=""; $("#charts").style.display="";
  $("#rModel").textContent = m.name;
  $("#rP").innerHTML = fmt(r.p*100, r.p<0.1||r.p>0.9 ? 1 : 0) + "<small>%</small>";
  $("#rCI").textContent = `95% ДИ ${pct(r.lo)} – ${pct(r.hi)}` + (state.prev!==50 ? ` · с поправкой на частоту КРС ${state.prev}% (без поправки ${pct(r.pRaw)})` : "");
  $("#rZone").innerHTML = `<span class="zone ${Z.cls}">${Z.icon}${Z.name}</span>`;
  $("#gauge").innerHTML = gaugeSVG(model, r.p);
  const oc = opChars(model, m.cut);
  $("#rKpis").innerHTML = [
    [fmt(r.z,2), "Линейный предиктор z"],
    [fmt(Math.exp(r.zA),2), "Шанс КРС (P / (1 − P))"],
    [pct(m.cut), "Порог высокой вероятности"],
    [`${pct(oc.se)} / ${pct(oc.sp)}`, "Se / Sp модели при пороге"]
  ].map(([v,k])=>`<div class="kpi"><div class="v num">${v}</div><div class="k">${k}</div></div>`).join("");
  $("#rInterp").innerHTML = interpretation(L, zone);
  drawContrib(L); drawDist(L); drawBoxes(L); drawWhatIf(L); drawSteps(L);
}
function interpretation(L, zone){
  const {model, r, warn} = L, m = MODELS[model], oc = opChars(model, m.cut), ol = opChars(model, m.low);
  const sorted = [...r.contrib].sort((a,b)=>Math.abs(b.c)-Math.abs(a.c));
  const up = sorted.filter(c=>c.c>0.05), down = sorted.filter(c=>c.c<-0.05);
  const name = c => VARS[c.v].label;
  const describe = c => {
    const d=VARS[c.v], g1=DATA.dist[c.v]["1"], g0=DATA.dist[c.v]["0"];
    const near = Math.abs(c.value-g1.med) < Math.abs(c.value-g0.med) ? "ближе к медиане группы КРС" : "ближе к медиане группы без КРС";
    return `${d.label} ${fmt(c.value,d.dec)} ${d.unit} (${near})`;
  };
  let h = "";
  const pTxt = pct(r.p);
  if (zone==="high") h += `<div class="callout crit"><b>Заключение.</b> Вероятность КРС II типа ${pTxt} — выше порога ${pct(m.cut)}. При этом пороге модель ${m.name} в исследовании давала специфичность ${pct(oc.sp)} и ПЦПР ${pct(oc.ppv)}${oc.sp>=0.9 ? ": положительный результат с высокой надёжностью указывает на КРС." : ". Результат упрощённой модели требует подтверждения на этапе 2."}</div>`;
  else if (zone==="mid") h += `<div class="callout warn"><b>Заключение.</b> Вероятность КРС II типа ${pTxt} — промежуточная зона (${pct(m.low)}–${pct(m.cut)}). Исключить КРС нельзя; решение об углублённом обследовании принимается с учётом клиники и динамики.</div>`;
  else h += `<div class="callout good"><b>Заключение.</b> Вероятность КРС II типа ${pTxt} — ниже ${pct(m.low)}. При этом пороге модель в исследовании давала чувствительность ${pct(ol.se)} и ПЦОР ${pct(ol.npv)}: КРС маловероятен.</div>`;
  h += `<div class="grid g2" style="gap:14px;margin-top:6px"><div><h4>Анализ показателей</h4><ul class="clean small">`;
  if (up.length) h += `<li>Повышают вероятность: ${up.map(describe).join("; ")}.</li>`;
  if (down.length) h += `<li>Снижают вероятность: ${down.map(describe).join("; ")}.</li>`;
  if (sorted.length) h += `<li>Наибольший вклад: <b>${name(sorted[0])}</b> (${sorted[0].c>0?"+":"−"}${fmt(Math.abs(sorted[0].c),2)} к логарифму шанса).</li>`;
  h += `<li>Для «среднего» пациента исследования вероятность составила бы ${pct(logistic(r.zMean))}.</li>`;
  if (warn.length) h += `<li class="hint w" style="font-size:13px">⚠ Вне диапазона исследования: ${warn.join(", ")}. Оценка менее надёжна.</li>`;
  if (model==="B") h += `<li>Использована упрощённая модель Б (AUC ${fmt(DATA.B.auc,3)}). При появлении данных УЗДС ОСА и СМАД рекомендуется пересчитать по модели А.</li>`;
  h += `</ul></div><div><h4>Рекомендуемая тактика</h4><ul class="clean small">`;
  if (zone==="high") h += `<li>Этап 2: ренин, альдостерон, ангиотензин II, АПФ, sFlt-1, VEGF-A в сыворотке и моче.</li><li>Оценка артериальной жёсткости (CAVI), СМАД при отсутствии.</li><li>Консультация нефролога; контроль СКФ, альбуминурии.</li><li>Учесть при выборе нефропротективной терапии ХСН.</li>`;
  else if (zone==="mid") h += `<li>Рассмотреть этап 2 (в первую очередь sFlt-1, ренин, альдостерон).</li><li>При недоступности — повторный расчёт через 3–6 месяцев.</li><li>Контроль СКФ и АД (СМАД).</li>`;
  else h += `<li>Плановое диспансерное наблюдение по ХСН.</li><li>Повторная оценка при ухудшении ФК ХСН, появлении АГ или снижении СКФ.</li>`;
  h += `</ul></div></div>`;
  return h;
}

/* ===================== ГРАФИКИ (SVG) ===================== */
const NS = "http://www.w3.org/2000/svg";
function svg(w,h,inner){ return `<svg class="chart" viewBox="0 0 ${w} ${h}" width="100%" role="img">${inner}</svg>`; }
function lin(d0,d1,r0,r1){ return v => r0 + (v-d0)/(d1-d0)*(r1-r0); }
function ticks(a,b,n=5){
  const span=b-a, step0=span/n, mag=Math.pow(10,Math.floor(Math.log10(step0))), err=step0/mag;
  const step = mag*(err>=7.5?10:err>=3.5?5:err>=1.5?2:1);
  const out=[]; for (let v=Math.ceil(a/step)*step; v<=b+1e-9; v+=step) out.push(+v.toFixed(10)); return out;
}
function tipAttrs(html){ return `data-tip="${esc(html)}"`; }

function gaugeSVG(model, p){
  const m = MODELS[model], W=520, H=54, x=lin(0,1,8,W-8);
  let s = "";
  s += `<rect x="${x(0)}" y="14" width="${x(m.low)-x(0)-1}" height="12" rx="4" fill="var(--good)" opacity=".85"/>`;
  s += `<rect x="${x(m.low)+1}" y="14" width="${x(m.cut)-x(m.low)-2}" height="12" fill="var(--warn)" opacity=".85"/>`;
  s += `<rect x="${x(m.cut)+1}" y="14" width="${x(1)-x(m.cut)-1}" height="12" rx="4" fill="var(--crit)" opacity=".85"/>`;
  for (const t of [0,m.low,m.cut,1]) s += `<text x="${x(t)}" y="44" text-anchor="${t===0?'start':t===1?'end':'middle'}">${pct(t)}</text>`;
  s += `<path d="M${x(p)-7},4 L${x(p)+7},4 L${x(p)},14 Z" fill="var(--text)"/><rect x="${x(p)-1.5}" y="12" width="3" height="16" fill="var(--text)" rx="1"/>`;
  return svg(W,H,s);
}

function drawContrib(L){
  const c = L.r.contrib, W=400, rowH=34, H=30+c.length*rowH+20, mx = Math.max(1, ...c.map(d=>Math.abs(d.c)))*1.15;
  const x = lin(-mx,mx,150,W-46);
  let s = `<line class="gl" x1="${x(0)}" x2="${x(0)}" y1="16" y2="${H-22}" stroke-dasharray="0"/>`;
  for (const t of ticks(-mx,mx,6)) s += `<line class="gl" x1="${x(t)}" x2="${x(t)}" y1="16" y2="${H-22}"/><text x="${x(t)}" y="${H-6}" text-anchor="middle">${fmt(t,1)}</text>`;
  s += `<line class="ax" x1="${x(0)}" x2="${x(0)}" y1="14" y2="${H-22}"/>`;
  c.forEach((d,i)=>{
    const y = 22+i*rowH, v=VARS[d.v], w=Math.abs(x(d.c)-x(0));
    const col = d.c>=0 ? "var(--div-pos)" : "var(--div-neg)";
    const x0 = d.c>=0 ? x(0) : x(d.c);
    const tip = `<b>${esc(v.label)}</b><br>Пациент: ${fmt(d.value,v.dec)} ${v.unit}<br>Среднее в исследовании: ${fmt(d.mean,v.dec)}<br>Вклад: ${d.c>=0?"+":"−"}${fmt(Math.abs(d.c),2)} (ОШ ×${fmt(Math.exp(d.c),2)})`;
    s += `<text x="142" y="${y+16}" text-anchor="end" style="fill:var(--text);font-size:12px">${esc(v.label)}</text>`;
    s += `<rect x="${x0}" y="${y+4}" width="${Math.max(w,1.5)}" height="18" rx="4" fill="${col}"/>`;
    s += `<text x="${d.c>=0? x(d.c)+6 : x(d.c)-6}" y="${y+17}" text-anchor="${d.c>=0?'start':'end'}" style="fill:var(--text);font-size:11.5px">${d.c>=0?"+":"−"}${fmt(Math.abs(d.c),2)}</text>`;
    s += `<rect x="0" y="${y}" width="${W}" height="${rowH}" fill="transparent" ${tipAttrs(tip)}/>`;
  });
  s += `<text x="${x(-mx)+2}" y="10" style="font-size:10.5px">← снижает</text><text x="${x(mx)}" y="10" text-anchor="end" style="font-size:10.5px">повышает →</text>`;
  $("#chContrib").innerHTML = svg(W,H,s);
}

function drawDist(L){
  const M = DATA[L.model], h0 = M.hist["0"], h1 = M.hist["1"], W=400, H=240, pl=40, pr=12, pt=12, pb=36;
  const mx = Math.max(...h0, ...h1), x = lin(0,1,pl,W-pr), y = lin(0,mx*1.1,H-pb,pt);
  const bw = (x(0.1)-x(0))/2 - 2;
  let s = "";
  for (const t of ticks(0,mx*1.1,4)) s += `<line class="gl" x1="${pl}" x2="${W-pr}" y1="${y(t)}" y2="${y(t)}"/><text x="${pl-6}" y="${y(t)+4}" text-anchor="end">${t}</text>`;
  const m = MODELS[L.model];
  s += `<rect x="${x(m.cut)}" y="${pt}" width="${x(1)-x(m.cut)}" height="${H-pb-pt}" fill="var(--crit)" opacity=".06"/>`;
  for (let i=0;i<10;i++){
    const xa = x(i/10)+1;
    const t0 = `${pct(i/10)}–${pct((i+1)/10)}<br><span style="color:var(--s-hf)">■</span> без КРС: ${h0[i]} детей<br><span style="color:var(--s-krs)">■</span> КРС: ${h1[i]} детей`;
    if (h0[i]) s += `<rect x="${xa}" y="${y(h0[i])}" width="${bw}" height="${y(0)-y(h0[i])}" rx="3" fill="var(--s-hf)"/>`;
    if (h1[i]) s += `<rect x="${xa+bw+2}" y="${y(h1[i])}" width="${bw}" height="${y(0)-y(h1[i])}" rx="3" fill="var(--s-krs)"/>`;
    s += `<rect x="${x(i/10)}" y="${pt}" width="${x(0.1)-x(0)}" height="${H-pb-pt}" fill="transparent" ${tipAttrs(t0)}/>`;
  }
  s += `<line class="ax" x1="${pl}" x2="${W-pr}" y1="${y(0)}" y2="${y(0)}"/>`;
  for (let t=0;t<=1.001;t+=0.2) s += `<text x="${x(t)}" y="${H-pb+16}" text-anchor="middle">${pct(t)}</text>`;
  s += `<text x="${(pl+W-pr)/2}" y="${H-4}" text-anchor="middle">Вероятность КРС по модели ${MODELS[L.model].name} (без поправки)</text>`;
  const px = x(L.r.pRaw);
  s += `<line x1="${px}" x2="${px}" y1="${pt}" y2="${H-pb}" stroke="var(--text)" stroke-width="2" stroke-dasharray="4 3"/>`;
  s += `<text x="${px+(px>W-110?-6:6)}" y="${pt+12}" text-anchor="${px>W-110?'end':'start'}" style="fill:var(--text);font-weight:600">пациент ${pct(L.r.pRaw)}</text>`;
  $("#nAll").textContent = M.n;
  $("#chDist").innerHTML = svg(W,H,s);
}

function boxSVG(v, val, title, unitNote){
  const d = VARS[v] || {dec:2, unit:unitNote||""}, g0 = DATA.dist[v]["0"], g1 = DATA.dist[v]["1"];
  const lo0 = Math.min(g0.min,g1.min, isFinite(val)?val:Infinity), hi0 = Math.max(g0.max,g1.max, isFinite(val)?val:-Infinity), pad=(hi0-lo0)*0.08;
  const W=300, H=128, x = lin(lo0-pad,hi0+pad,14,W-14);
  let s = `<text class="ttl" x="14" y="14">${esc(title)}</text><text x="${W-14}" y="14" text-anchor="end">p ${DATA.dist[v].p<0.001?"":"= "}${pfmt(DATA.dist[v].p)}</text>`;
  const row = (g,y,col,name) => {
    const tip = `<b>${name}</b> (n = ${g.n})<br>Медиана ${fmt(g.med,d.dec)} [${fmt(g.q1,d.dec)}; ${fmt(g.q3,d.dec)}]<br>Мин–макс ${fmt(g.min,d.dec)}–${fmt(g.max,d.dec)}<br>M ± SD ${fmt(g.mean,d.dec)} ± ${fmt(g.sd,d.dec)}`;
    return `<line x1="${x(g.min)}" x2="${x(g.max)}" y1="${y}" y2="${y}" stroke="${col}" stroke-width="1.5"/>
      <line x1="${x(g.min)}" x2="${x(g.min)}" y1="${y-5}" y2="${y+5}" stroke="${col}" stroke-width="1.5"/><line x1="${x(g.max)}" x2="${x(g.max)}" y1="${y-5}" y2="${y+5}" stroke="${col}" stroke-width="1.5"/>
      <rect x="${x(g.q1)}" y="${y-10}" width="${Math.max(x(g.q3)-x(g.q1),2)}" height="20" rx="4" fill="${col}" opacity=".85"/>
      <line x1="${x(g.med)}" x2="${x(g.med)}" y1="${y-10}" y2="${y+10}" stroke="var(--surface)" stroke-width="2.5"/>
      <rect x="0" y="${y-14}" width="${W}" height="28" fill="transparent" ${tipAttrs(tip)}/>`;
  };
  s += row(g0, 40, "var(--s-hf)", "ХСН без КРС") + row(g1, 74, "var(--s-krs)", "КРС II типа");
  for (const t of ticks(lo0-pad,hi0+pad,5)) s += `<text x="${x(t)}" y="${H-8}" text-anchor="middle">${fmt(t, Math.max(0, -Math.floor(Math.log10(Math.abs(ticks(lo0-pad,hi0+pad,5)[1]-ticks(lo0-pad,hi0+pad,5)[0])+1e-12))))}</text>`;
  s += `<line class="ax" x1="14" x2="${W-14}" y1="${H-24}" y2="${H-24}"/>`;
  if (isFinite(val)){
    const px = x(val);
    s += `<line x1="${px}" x2="${px}" y1="24" y2="${H-24}" stroke="var(--text)" stroke-width="1" stroke-dasharray="3 3"/>`;
    s += `<path d="M${px},${H-34} l7,7 l-7,7 l-7,-7z" fill="var(--text)" stroke="var(--surface)" stroke-width="2"/>`;
  }
  return svg(W,H,s);
}
function drawBoxes(L){
  $("#chBoxes").innerHTML = DATA[L.model].vars.map(v => `<div>${boxSVG(v, L.values[v], VARS[v].label+", "+VARS[v].unit)}</div>`).join("");
}

function drawWhatIf(L){
  const M = DATA[L.model], m = MODELS[L.model];
  const out = [];
  M.vars.forEach((v,i)=>{
    const d=VARS[v], g0=DATA.dist[v]["0"], g1=DATA.dist[v]["1"];
    let a=Math.min(g0.min,g1.min), b=Math.max(g0.max,g1.max); const cur=L.values[v];
    a=Math.min(a,cur); b=Math.max(b,cur); const pad=(b-a)*0.05; a-=pad; b+=pad;
    const W=300,H=170,pl=36,pr=10,pt=22,pb=28, x=lin(a,b,pl,W-pr), y=lin(0,1,H-pb,pt);
    let s = `<text class="ttl" x="${pl}" y="13">${esc(d.label)}, ${esc(d.unit)}</text>`;
    s += `<rect x="${pl}" y="${y(1)}" width="${W-pr-pl}" height="${y(m.cut)-y(1)}" fill="var(--crit)" opacity=".08"/>`;
    s += `<rect x="${pl}" y="${y(m.cut)}" width="${W-pr-pl}" height="${y(m.low)-y(m.cut)}" fill="var(--warn)" opacity=".10"/>`;
    s += `<rect x="${pl}" y="${y(m.low)}" width="${W-pr-pl}" height="${y(0)-y(m.low)}" fill="var(--good)" opacity=".07"/>`;
    for (const t of [0,0.5,1]) s += `<text x="${pl-5}" y="${y(t)+4}" text-anchor="end">${pct(t)}</text>`;
    const pts=[]; const N=60;
    for (let k=0;k<=N;k++){ const xv=a+(b-a)*k/N; const vals={...L.values,[v]:xv}; const r=compute(L.model, vals, state.prev); pts.push([x(xv),y(r.p),xv,r.p]); }
    s += `<path d="${pts.map((p,k)=>(k?"L":"M")+p[0].toFixed(1)+","+p[1].toFixed(1)).join("")}" fill="none" stroke="var(--accent)" stroke-width="2"/>`;
    const tk = ticks(a,b,4); const dd = tk.length>1 ? Math.max(0,-Math.floor(Math.log10(tk[1]-tk[0]+1e-12))) : 0;
    for (const t of tk) s += `<text x="${x(t)}" y="${H-10}" text-anchor="middle">${fmt(t,dd)}</text>`;
    s += `<line class="ax" x1="${pl}" x2="${W-pr}" y1="${y(0)}" y2="${y(0)}"/>`;
    s += `<circle cx="${x(cur)}" cy="${y(L.r.p)}" r="5" fill="var(--text)" stroke="var(--surface)" stroke-width="2"/>`;
    // hover hit areas
    const step=(W-pr-pl)/N;
    pts.forEach(p=>{ s += `<rect x="${p[0]-step/2}" y="${pt}" width="${step}" height="${H-pb-pt}" fill="transparent" ${tipAttrs(`${esc(d.label)}: ${fmt(p[2],d.dec)} ${d.unit}<br>Вероятность КРС: <b>${pct(p[3])}</b>`)}/>`; });
    // threshold crossing
    let cross=null; for (let k=1;k<pts.length;k++){ if ((pts[k-1][3]-m.cut)*(pts[k][3]-m.cut)<=0){ cross=pts[k][2]; break; } }
    out.push(`<div>${svg(W,H,s)}<div class="tiny muted">${cross!=null ? `Порог высокой вероятности (${pct(m.cut)}) достигается при ≈ ${fmt(cross,d.dec)} ${d.unit}.` : `В диапазоне исследования порог ${pct(m.cut)} ${L.r.p>=m.cut?"превышен при любом значении":"не достигается"}.`}</div></div>`);
  });
  $("#chWhatIf").innerHTML = out.join("");
}

function drawSteps(L){
  const M = DATA[L.model], b = M.b; let rows = `<tr><td>Свободный член</td><td class="r num">—</td><td class="r num">${fmt(b[0],4)}</td><td class="r num">${fmt(b[0],4)}</td></tr>`;
  M.vars.forEach((v,i)=>{ const d=VARS[v]; rows += `<tr><td>${esc(d.label)}, ${d.unit}</td><td class="r num">${fmt(L.values[v],d.dec)}</td><td class="r num">${fmt(b[i+1],4)}</td><td class="r num">${fmt(b[i+1]*L.values[v],4)}</td></tr>`; });
  rows += `<tr><td><b>z (сумма)</b></td><td></td><td></td><td class="r num"><b>${fmt(L.r.z,4)}</b></td></tr>`;
  let extra = "";
  if (state.prev!==50) extra = `<p class="small">Поправка на частоту КРС ${state.prev}%: z′ = z + ln(${state.prev}/${100-state.prev}) − ln(1) = ${fmt(L.r.zA,4)}.</p>`;
  $("#steps").innerHTML = `<table class="t"><thead><tr><th>Показатель</th><th class="r">Значение x</th><th class="r">Коэффициент b</th><th class="r">b·x</th></tr></thead><tbody>${rows}</tbody></table>${extra}
    <p class="small" style="margin-top:8px">P = 1 / (1 + e<sup>−z${state.prev!==50?"′":""}</sup>) = 1 / (1 + e<sup>${fmt(-L.r.zA,3)}</sup>) = <b>${fmt(L.r.p,4)}</b> (${pct(L.r.p,1)}). Стандартная ошибка z = ${fmt(L.r.se,3)}; 95% ДИ вероятности ${pct(L.r.lo,1)} – ${pct(L.r.hi,1)}.</p>`;
}

/* ---- графики вкладки «Модель» ---- */
function axesSVG(W,H,pl,pr,pt,pb,xl,yl){
  const x=lin(0,1,pl,W-pr), y=lin(0,1,H-pb,pt); let s="";
  for (let t=0;t<=1.001;t+=0.2){ s+=`<line class="gl" x1="${x(t)}" x2="${x(t)}" y1="${pt}" y2="${H-pb}"/><line class="gl" x1="${pl}" x2="${W-pr}" y1="${y(t)}" y2="${y(t)}"/><text x="${x(t)}" y="${H-pb+14}" text-anchor="middle">${fmt(t,1)}</text><text x="${pl-5}" y="${y(t)+4}" text-anchor="end">${fmt(t,1)}</text>`; }
  s+=`<text x="${(pl+W-pr)/2}" y="${H-3}" text-anchor="middle">${xl}</text><text transform="translate(11 ${(pt+H-pb)/2}) rotate(-90)" text-anchor="middle">${yl}</text>`;
  return {x,y,s};
}
function drawModelCharts(){
  const W=320,H=290;
  // ROC
  let A = axesSVG(W,H,40,10,10,36,"1 − специфичность","Чувствительность");
  let s = A.s + `<line x1="${A.x(0)}" y1="${A.y(0)}" x2="${A.x(1)}" y2="${A.y(1)}" stroke="var(--axis)" stroke-dasharray="4 4"/>`;
  [["A","var(--s-hf)"],["B","var(--s-krs)"]].forEach(([k,c])=>{
    const r = DATA[k].roc; s += `<path d="${r.map((p,i)=>(i?"L":"M")+A.x(p[0]).toFixed(1)+","+A.y(p[1]).toFixed(1)).join("")}" fill="none" stroke="${c}" stroke-width="2"/>`;
    const yd = DATA[k].youden; s += `<circle cx="${A.x(1-yd.sp)}" cy="${A.y(yd.se)}" r="5" fill="${c}" stroke="var(--surface)" stroke-width="2" ${tipAttrs(`Модель ${MODELS[k].name}, порог ${fmt(yd.t,2)}<br>Se ${pct(yd.se,1)}, Sp ${pct(yd.sp,1)}`)}/>`;
    s += `<text x="${A.x(0.55)}" y="${A.y(k==="A"?0.22:0.12)}" style="fill:var(--text)">${k==="A"?"А":"Б"}: AUC ${fmt(DATA[k].auc,3)}</text>`;
  });
  $("#chRoc").innerHTML = svg(W,H,s);
  // Calibration
  A = axesSVG(W,H,40,10,10,36,"Предсказанная вероятность","Наблюдаемая частота");
  s = A.s + `<line x1="${A.x(0)}" y1="${A.y(0)}" x2="${A.x(1)}" y2="${A.y(1)}" stroke="var(--axis)" stroke-dasharray="4 4"/>`;
  [["A","var(--s-hf)"],["B","var(--s-krs)"]].forEach(([k,c])=>{
    const r = DATA[k].cal; s += `<path d="${r.map((p,i)=>(i?"L":"M")+A.x(p[0]).toFixed(1)+","+A.y(p[1]).toFixed(1)).join("")}" fill="none" stroke="${c}" stroke-width="2"/>`;
    r.forEach(p=> s += `<circle cx="${A.x(p[0])}" cy="${A.y(p[1])}" r="5" fill="${c}" stroke="var(--surface)" stroke-width="2" ${tipAttrs(`Модель ${MODELS[k].name}, квинтиль (n = ${p[2]})<br>Предсказано ${pct(p[0])}, наблюдалось ${pct(p[1])}`)}/>`);
  });
  $("#chCal").innerHTML = svg(W,H,s);
  // DCA
  const nbMax = 0.55, W2=W; const pl=40,pr=10,pt=10,pb=36;
  const x=lin(0,0.8,pl,W2-pr), y=lin(-0.1,nbMax,H-pb,pt);
  s="";
  for (const t of [0,0.2,0.4,0.6,0.8]) s+=`<line class="gl" x1="${x(t)}" x2="${x(t)}" y1="${pt}" y2="${H-pb}"/><text x="${x(t)}" y="${H-pb+14}" text-anchor="middle">${fmt(t,1)}</text>`;
  for (const t of [-0.1,0,0.1,0.2,0.3,0.4,0.5]) s+=`<line class="gl" x1="${pl}" x2="${W2-pr}" y1="${y(t)}" y2="${y(t)}"/><text x="${pl-5}" y="${y(t)+4}" text-anchor="end">${fmt(t,1)}</text>`;
  s+=`<line class="ax" x1="${pl}" x2="${W2-pr}" y1="${y(0)}" y2="${y(0)}"/>`;
  const all = DATA.A.dca.map(r=>[r[0],Math.max(r[2],-0.1)]);
  s+=`<path d="${all.map((p,i)=>(i?"L":"M")+x(p[0]).toFixed(1)+","+y(p[1]).toFixed(1)).join("")}" fill="none" stroke="var(--text-3)" stroke-width="1.5"/>`;
  [["A","var(--s-hf)"],["B","var(--s-krs)"]].forEach(([k,c])=>{
    const r=DATA[k].dca; s+=`<path d="${r.map((p,i)=>(i?"L":"M")+x(p[0]).toFixed(1)+","+y(Math.max(p[1],-0.1)).toFixed(1)).join("")}" fill="none" stroke="${c}" stroke-width="2"/>`;
  });
  DATA.A.dca.forEach((r,i)=>{ const rb=DATA.B.dca[i]; s+=`<rect x="${x(r[0])-6}" y="${pt}" width="12" height="${H-pb-pt}" fill="transparent" ${tipAttrs(`Порог ${fmt(r[0],2)}<br>Чистая польза: А ${fmt(r[1],3)}, Б ${fmt(rb[1],3)}, всех ${fmt(r[2],3)}`)}/>`; });
  s+=`<text x="${(pl+W2-pr)/2}" y="${H-3}" text-anchor="middle">Пороговая вероятность</text><text transform="translate(11 ${(pt+H-pb)/2}) rotate(-90)" text-anchor="middle">Чистая польза</text>`;
  $("#chDca").innerHTML = svg(W2,H,s);
}
function eqText(k){
  const M=DATA[k]; let s = `z = ${fmt(M.b[0],3)}`;
  M.vars.forEach((v,i)=>{ const b=M.b[i+1]; s += ` ${b<0?"−":"+"} ${fmt(Math.abs(b),4)} × ${VARS[v].label}`; });
  return s;
}
function coefTable(k){
  const M=DATA[k];
  let r = M.vars.map((v,i)=>{ const b=M.b[i+1], se=M.se[i+1], k=VARS[v].orScale||1, u=k===1?"":` (ОШ на ${fmt(k,1)} ${VARS[v].unit})`;
    return `<tr><td>${esc(VARS[v].label)}, ${VARS[v].unit}<span class="tiny muted">${u}</span></td><td class="r num">${fmt(b,4)}</td><td class="r num">${fmt(Math.exp(b*k),3)}</td><td class="r num">${fmt(Math.exp((b-1.96*se)*k),3)}–${fmt(Math.exp((b+1.96*se)*k),3)}</td><td class="r num">${pfmt(M.pl[i])}</td></tr>`; }).join("");
  return `<table class="t"><thead><tr><th>Показатель</th><th class="r">b</th><th class="r">ОШ</th><th class="r">95% ДИ</th><th class="r">p</th></tr></thead><tbody>${r}</tbody></table>`;
}
function renderModelTab(){
  $("#mN").textContent = `${DATA.n.krs} с КРС II типа и ${DATA.n.hf} без КРС, возраст ${DATA.n.age_min}–${DATA.n.age_max} лет`;
  $("#eqA").textContent = eqText("A"); $("#eqB").textContent = eqText("B");
  $("#coefA").innerHTML = coefTable("A"); $("#coefB").innerHTML = coefTable("B");
  const row = (n,f) => `<tr><td>${n}</td><td class="r num">${f("A")}</td><td class="r num">${f("B")}</td></tr>`;
  const Y = k => DATA[k].youden;
  $("#perfTable").innerHTML = `<table class="t"><thead><tr><th>Характеристика</th><th class="r">Модель А</th><th class="r">Модель Б</th></tr></thead><tbody>
    ${row("Число предикторов", k=>DATA[k].vars.length)}
    ${row("AUC (95% ДИ по ДеЛонгу)", k=>`${fmt(DATA[k].auc,3)} (${fmt(DATA[k].lo,3)}–${fmt(DATA[k].hi,3)})`)}
    ${row("AUC с поправкой на оптимизм (бутстрэп)", k=>fmt(DATA[k].auc_corr,3))}
    ${row("Наклон калибровки", k=>fmt(DATA[k].slope,2))}
    ${row("Тест Хосмера–Лемешова, p", k=>fmt(DATA[k].hlp,3))}
    ${row("Оценка Брайера", k=>fmt(DATA[k].brier,3))}
    ${row("Порог (индекс Юдена)", k=>fmt(Y(k).t,2))}
    ${row("Чувствительность / специфичность", k=>`${pct(Y(k).se,1)} / ${pct(Y(k).sp,1)}`)}
    ${row("ПЦПР / ПЦОР", k=>`${pct(Y(k).ppv,1)} / ${pct(Y(k).npv,1)}`)}
    </tbody></table><p class="tiny muted">Сравнение AUC моделей А и Б (ДеЛонг): разность ${fmt(DATA.cmp[0],3)}, p = ${fmt(DATA.cmp[1],3)}.</p>`;
  $$(".nAll2").forEach(e=>e.textContent=DATA.A.n);
  drawModelCharts(); renderThr("A");
}
function renderThr(k){
  const rows = DATA[k].thr.map(r=>`<tr><td class="num">${pct(r.t)}</td><td class="r num">${pct(r.se,1)}</td><td class="r num">${pct(r.sp,1)}</td><td class="r num">${r.ppv==null?"—":pct(r.ppv,1)}</td><td class="r num">${r.npv==null?"—":pct(r.npv,1)}</td></tr>`).join("");
  $("#thrTable").innerHTML = `<table class="t"><thead><tr><th>Порог P</th><th class="r">Se</th><th class="r">Sp</th><th class="r">ПЦПР</th><th class="r">ПЦОР</th></tr></thead><tbody>${rows}</tbody></table><p class="tiny muted">ПЦПР и ПЦОР рассчитаны при частоте КРС 50% (как в исследовании).</p>`;
}

/* ===================== ЭТАП 2 ===================== */
function buildS2(){
  const box=$("#s2inputs"); box.innerHTML="";
  DATA.stage2.forEach((m,i)=>{
    const meta=S2[m.x]||{u:""}, name=meta.l||m.x;
    const lab=el("label",{class:"f"});
    lab.innerHTML=`<span class="l">${esc(name)}<i>порог ${m.dir>0?"≥":"≤"} ${fmt(m.cut,m.cut<10?2:0)} ${esc(meta.u)}</i></span><div class="inp"><input data-i="${i}" inputmode="decimal" autocomplete="off"><span class="u">${esc(meta.u||"—")}</span></div>`;
    box.appendChild(lab);
    const inp=lab.querySelector("input");
    inp.addEventListener("input",()=>{ state.s2[m.x]=parseNum(inp.value); renderS2(); });
  });
  const rows = DATA.stage2.map(m=>{ const meta=S2[m.x]||{u:""}; return `<tr><td>${esc(meta.l||m.x)}</td><td class="r num">${m.dir>0?"≥":"≤"} ${fmt(m.cut,m.cut<10?2:0)}</td><td class="r num">${fmt(m.auc,3)}</td><td class="r num">${pct(m.se,1)}</td><td class="r num">${pct(m.sp,1)}</td><td class="r num">${pct(m.ppv,1)}</td><td class="r num">${pct(m.npv,1)}</td></tr>`; }).join("");
  $("#s2table").innerHTML = `<table class="t"><thead><tr><th>Биомаркер</th><th class="r">Порог</th><th class="r">AUC</th><th class="r">Se</th><th class="r">Sp</th><th class="r">ПЦПР</th><th class="r">ПЦОР</th></tr></thead><tbody>${rows}</tbody></table><p class="tiny muted">По данным исследования (n = ${DATA.A.n}, частота КРС 50%). Значения AUC, близкие к 1, получены на малой выборке одного центра и требуют подтверждения.</p>`;
  renderS2();
}
function renderS2(){
  const ent = DATA.stage2.filter(m=>isFinite(state.s2[m.x]));
  if (!ent.length){ $("#s2res").innerHTML=`<div class="empty">Введите хотя бы один биомаркер.</div>`; $("#s2chart").innerHTML=""; return; }
  const pos = ent.filter(m=> m.dir>0 ? state.s2[m.x]>=m.cut : state.s2[m.x]<=m.cut);
  const share = pos.length/ent.length;
  const cls = share>=0.5 ? "crit" : share>0 ? "warn" : "good";
  const txt = share>=0.5 ? "Большинство введённых биомаркеров за порогом — данные этапа 2 подтверждают КРС II типа. Рекомендуется консультация нефролога и коррекция терапии." :
              share>0 ? "Часть биомаркеров за порогом — результаты неоднозначны; оцените в динамике и в контексте этапа 1." :
              "Ни один из введённых биомаркеров не превышает порог — данные этапа 2 не подтверждают КРС.";
  const list = ent.map(m=>{ const meta=S2[m.x]||{u:""}, p = m.dir>0 ? state.s2[m.x]>=m.cut : state.s2[m.x]<=m.cut;
    return `<tr><td>${esc(meta.l||m.x)}</td><td class="r num">${fmt(state.s2[m.x], state.s2[m.x]<10?2:1)} ${esc(meta.u)}</td><td class="r num">${m.dir>0?"≥":"≤"} ${fmt(m.cut,m.cut<10?2:0)}</td><td><span class="badge ${p?"pos":"neg"}">${p?"за порогом — в пользу КРС":"в пределах порога"}</span></td></tr>`; }).join("");
  $("#s2res").innerHTML = `<div class="callout ${cls}"><b>${pos.length} из ${ent.length}</b> биомаркеров за пороговым значением. ${txt}</div><table class="t">${list}</table>`;
  // chart: ratio to cutoff (log scale)
  const W=620, rowH=30, H=30+ent.length*rowH+24, pl=170, pr=20;
  const vals = ent.flatMap(m=>[state.s2[m.x]/m.cut, m.med0/m.cut, m.med1/m.cut]).filter(v=>v>0);
  const lo=Math.min(0.25, ...vals)*0.85, hi=Math.max(4, ...vals)*1.15;
  const x = v => pl + (Math.log(v)-Math.log(lo))/(Math.log(hi)-Math.log(lo))*(W-pl-pr);
  let s="";
  for (const t of [0.25,0.5,1,2,4,8].filter(t=>t>=lo&&t<=hi)) s+=`<line class="gl" x1="${x(t)}" x2="${x(t)}" y1="14" y2="${H-22}"/><text x="${x(t)}" y="${H-6}" text-anchor="middle">${fmt(t,t<1?2:0)}</text>`;
  s+=`<line x1="${x(1)}" x2="${x(1)}" y1="10" y2="${H-22}" stroke="var(--text)" stroke-width="1.5"/><text x="${x(1)}" y="9" text-anchor="middle" style="fill:var(--text)">порог</text>`;
  ent.forEach((m,i)=>{
    const y=26+i*rowH, meta=S2[m.x]||{u:""}, v=state.s2[m.x]/m.cut;
    s+=`<text x="${pl-10}" y="${y+4}" text-anchor="end" style="fill:var(--text);font-size:12px">${esc(meta.l||m.x)}${m.dir<0?" (↓)":""}</text>`;
    s+=`<line class="gl" x1="${pl}" x2="${W-pr}" y1="${y}" y2="${y}"/>`;
    if (m.med0>0) s+=`<circle cx="${x(m.med0/m.cut)}" cy="${y}" r="5" fill="var(--s-hf)"/>`;
    if (m.med1>0) s+=`<circle cx="${x(m.med1/m.cut)}" cy="${y}" r="5" fill="var(--s-krs)"/>`;
    if (v>0) s+=`<path d="M${x(v)},${y-8} l8,8 l-8,8 l-8,-8z" fill="var(--text)" stroke="var(--surface)" stroke-width="2"/>`;
    s+=`<rect x="0" y="${y-rowH/2}" width="${W}" height="${rowH}" fill="transparent" ${tipAttrs(`<b>${esc(meta.l||m.x)}</b><br>Пациент: ${fmt(state.s2[m.x],2)} ${meta.u}<br>Порог: ${m.dir>0?"≥":"≤"} ${fmt(m.cut,2)}<br>Медиана без КРС: ${fmt(m.med0,2)}; КРС: ${fmt(m.med1,2)}`)}/>`;
  });
  s+=`<text x="${(pl+W-pr)/2}" y="${H+8}" text-anchor="middle"></text>`;
  $("#s2chart").innerHTML = svg(W,H+10,s) + `<p class="tiny muted">(↓) — для VEGF-A в моче в пользу КРС говорит значение ниже порога.</p>`;
}

/* ===================== ЖУРНАЛ ===================== */
function loadJournal(){ try { journal = JSON.parse(localStorage.getItem(LS_J)||"[]"); } catch(e){ journal=[]; } }
function saveJournal(){ try { localStorage.setItem(LS_J, JSON.stringify(journal)); } catch(e){} $("#jCount").textContent = journal.length; }
function addToJournal(){
  if (!last){ $("#saveMsg").textContent="Сначала введите все показатели."; return; }
  const rec = { id:Date.now(), date:new Date().toISOString(), pid:$("#pid").value.trim(), age:$("#age").value.trim(), fk:$("#fk").value,
    model:last.model, values:last.values, prev:state.prev, p:last.r.p, zone:zoneOf(last.model,last.r.p),
    s2:Object.fromEntries(Object.entries(state.s2).filter(([k,v])=>isFinite(v))) };
  journal.unshift(rec); saveJournal(); renderJournal();
  $("#saveMsg").textContent = "Сохранено в журнал."; setTimeout(()=>$("#saveMsg").textContent="",2500);
}
function renderJournal(){
  $("#jCount").textContent = journal.length;
  if (!journal.length){ $("#jTable").innerHTML=`<div class="empty">Журнал пуст. Сохраните расчёт кнопкой «В журнал».</div>`; $("#jSummary").innerHTML=`<p class="small muted">Нет данных.</p>`; return; }
  const rows = journal.map(r=>{ const Z=ZONES[r.zone]; const vals = Object.entries(r.values).map(([k,v])=>`${VARS[k]?VARS[k].label:k}: ${fmt(v,VARS[k]?VARS[k].dec:2)}`).join("; ");
    return `<tr><td class="num">${new Date(r.date).toLocaleString("ru-RU")}</td><td>${esc(r.pid||"—")}</td><td class="num">${esc(r.age||"—")}</td><td>${esc(r.fk||"—")}</td><td>${MODELS[r.model].name}</td><td class="r num"><b>${pct(r.p)}</b></td><td><span class="zone ${Z.cls}" style="padding:2px 8px;font-size:12px">${Z.name}</span></td><td class="tiny">${esc(vals)}</td><td><button class="btn ghost small" data-open="${r.id}">Открыть</button><button class="btn ghost small" data-del="${r.id}" aria-label="Удалить">✕</button></td></tr>`; }).join("");
  $("#jTable").innerHTML = `<div style="overflow-x:auto"><table class="t"><thead><tr><th>Дата</th><th>Пациент</th><th>Возраст</th><th>ФК</th><th>Модель</th><th class="r">P</th><th>Зона</th><th>Показатели</th><th></th></tr></thead><tbody>${rows}</tbody></table></div>`;
  const cnt = {low:0,mid:0,high:0}; journal.forEach(r=>cnt[r.zone]++);
  const n=journal.length, W=520, H=60, x=lin(0,n,0,W); let s="", acc=0;
  [["low","var(--good)"],["mid","var(--warn)"],["high","var(--crit)"]].forEach(([k,c])=>{ if(cnt[k]){ s+=`<rect x="${x(acc)+1}" y="4" width="${Math.max(x(cnt[k])-2,2)}" height="22" rx="4" fill="${c}" ${tipAttrs(`${ZONES[k].name}: ${cnt[k]} (${pct(cnt[k]/n)})`)}/>`; acc+=cnt[k]; } });
  $("#jSummary").innerHTML = svg(W,32,s) + `<div class="legend"><span><i style="background:var(--good)"></i>Низкая: ${cnt.low}</span><span><i style="background:var(--warn)"></i>Промежуточная: ${cnt.mid}</span><span><i style="background:var(--crit)"></i>Высокая: ${cnt.high}</span><span>Всего расчётов: ${n}</span></div>`;
}
function download(name, text, type){ const a=document.createElement("a"); a.href=URL.createObjectURL(new Blob([text],{type})); a.download=name; document.body.appendChild(a); a.click(); setTimeout(()=>{URL.revokeObjectURL(a.href); a.remove();},500); }
function exportCSV(){
  const allVars = Object.keys(VARS), s2k = DATA.stage2.map(m=>m.x);
  const head = ["Дата","Пациент","Возраст","ФК ХСН","Модель","Поправка на частоту, %","Вероятность КРС","Зона",...allVars,...s2k];
  const q = v => `"${String(v==null?"":v).replace(/"/g,'""')}"`;
  const lines = [head.map(q).join(";")].concat(journal.map(r=>[new Date(r.date).toLocaleString("ru-RU"),r.pid,r.age,r.fk,MODELS[r.model].name,r.prev,fmt(r.p,4),ZONES[r.zone].name,...allVars.map(k=>r.values[k]!=null?fmt(r.values[k],3):""),...s2k.map(k=>r.s2&&r.s2[k]!=null?fmt(r.s2[k],3):"")].map(q).join(";")));
  download(`krs_journal_${new Date().toISOString().slice(0,10)}.csv`, "\ufeff"+lines.join("\r\n"), "text/csv;charset=utf-8");
}
function openRecord(id){
  const r = journal.find(x=>x.id===id); if (!r) return;
  $("#pid").value=r.pid||""; $("#age").value=r.age||""; $("#fk").value=r.fk||"";
  state.model=r.model; state.values={...r.values}; state.prev=r.prev||50; state.s2={...(r.s2||{})};
  $("#prev").value=state.prev; $("#prevV").textContent=state.prev+"%";
  $$(".seg [data-model]").forEach(b=>b.setAttribute("aria-pressed", b.dataset.model===state.model));
  buildInputs(); recalc();
  $$("#s2inputs input").forEach(inp=>{ const m=DATA.stage2[+inp.dataset.i]; inp.value = isFinite(state.s2[m.x]) ? String(state.s2[m.x]).replace(".",",") : ""; }); renderS2();
  showTab("calc");
}

/* ===================== ПРОЧЕЕ ===================== */
function showTab(t){
  $$("nav.tabs button").forEach(b=>b.setAttribute("aria-selected", b.dataset.tab===t));
  $$("section.tab").forEach(s=>s.classList.toggle("on", s.id==="tab-"+t));
  window.scrollTo({top:0});
}
function fillExample(g){
  /* медианы соответствующей группы исследования */
  const vals = {}; for (const v of Object.keys(VARS)) vals[v] = +DATA.dist[v][g].med.toFixed(VARS[v].dec);
  state.values = vals; $("#pid").value = g==="1" ? "Пример (медианы группы КРС)" : "Пример (медианы группы без КРС)";
  buildInputs(); recalc();
}
function renderAlgo(){
  const A=MODELS.A, B=MODELS.B;
  $("#algoZones").innerHTML = [
    ["low", `P < ${pct(A.low)}`, "Плановое наблюдение по ХСН; повторная оценка при ухудшении"],
    ["mid", `${pct(A.low)} ≤ P < ${pct(A.cut)} (Б: ${pct(B.cut)})`, "Индивидуальное решение; повтор через 3–6 мес. или этап 2"],
    ["high", `P ≥ ${pct(A.cut)} (Б: ≥ ${pct(B.cut)})`, "Этап 2 — углублённое обследование, нефролог"]
  ].map(([z,c,t])=>`<div class="fbox"><span class="zone ${ZONES[z].cls}" style="font-size:13px">${ZONES[z].icon}${ZONES[z].name}</span><p class="small num" style="margin-top:6px"><b>${c}</b></p><p class="small muted">${t}</p></div>`).join("");
  $("#helpVars").innerHTML = `<thead><tr><th>Показатель</th><th>Единицы</th><th>Метод</th></tr></thead><tbody>` + Object.values(VARS).map(d=>`<tr><td><b>${esc(d.label)}</b><br><span class="tiny muted">${esc(d.full)}</span></td><td>${esc(d.unit)}</td><td class="small">${esc(d.method)}</td></tr>`).join("") + `</tbody>`;
}
function applyTheme(t){ document.documentElement.setAttribute("data-theme", t); const b=document.getElementById("themeBtn"); if (b) b.textContent = t==="dark" ? "Светлая тема" : "Тёмная тема"; try{localStorage.setItem(LS_T,t);}catch(e){} }

/* tooltip */
const tip = $("#tip");
document.addEventListener("mousemove", e=>{
  const t = e.target.closest && e.target.closest("[data-tip]");
  if (!t){ tip.style.display="none"; return; }
  tip.innerHTML = t.getAttribute("data-tip"); tip.style.display="block";
  const w = tip.offsetWidth, h = tip.offsetHeight;
  let x = e.clientX+14, y = e.clientY+14; if (x+w > innerWidth-8) x = e.clientX-w-14; if (y+h > innerHeight-8) y = e.clientY-h-14;
  tip.style.left=x+"px"; tip.style.top=y+"px";
});

/* ===================== ИНИЦИАЛИЗАЦИЯ ===================== */
function init(){
  $("#ver").textContent = VERSION; $$(".verS").forEach(e=>e.textContent=VERSION);
  let th = null; try{ th = localStorage.getItem(LS_T); }catch(e){}
  applyTheme(th || (matchMedia && matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light"));
  $("#themeBtn").onclick = () => applyTheme(document.documentElement.getAttribute("data-theme")==="dark" ? "light" : "dark");
  $$("nav.tabs button").forEach(b=>b.onclick=()=>showTab(b.dataset.tab));
  $$(".seg [data-model]").forEach(b=>b.onclick=()=>{ state.model=b.dataset.model; $$(".seg [data-model]").forEach(x=>x.setAttribute("aria-pressed", x===b)); buildInputs(); recalc(); });
  $("#prev").oninput = e => { state.prev=+e.target.value; $("#prevV").textContent=state.prev+"%"; recalc(); };
  $("#age").oninput = recalc;
  $$("[data-ex]").forEach(b=>b.onclick=()=>fillExample(b.dataset.ex));
  $("#clearBtn").onclick = () => { state.values={}; $("#pid").value=""; $("#age").value=""; $("#fk").value=""; buildInputs(); recalc(); };
  $("#saveBtn").onclick = addToJournal;
  $("#printBtn").onclick = () => {
    $("#printMeta").textContent = `Пациент: ${$("#pid").value||"—"} · возраст: ${$("#age").value||"—"} · ФК ХСН: ${$("#fk").value||"—"} · дата: ${new Date().toLocaleDateString("ru-RU")} · КРС-Калькулятор v${VERSION}`;
    $("#printVals").innerHTML = last ? `<table class="t"><thead><tr><th>Показатель (модель ${MODELS[last.model].name})</th><th class="r">Значение</th><th>Единицы</th></tr></thead><tbody>${Object.entries(last.values).map(([k,v])=>`<tr><td>${esc(VARS[k].label)}</td><td class="r num">${fmt(v,VARS[k].dec)}</td><td>${VARS[k].unit}</td></tr>`).join("")}</tbody></table>` : "";
    $("#tab-calc").classList.add("printing"); window.print(); $("#tab-calc").classList.remove("printing");
  };
  $("#s2clear").onclick = () => { state.s2={}; $$("#s2inputs input").forEach(i=>i.value=""); renderS2(); };
  $$(".seg [data-m]").forEach(b=>b.onclick=()=>{ $$(".seg [data-m]").forEach(x=>x.setAttribute("aria-pressed", x===b)); renderThr(b.dataset.m); });
  $("#jTable").addEventListener("click", e=>{
    const o=e.target.closest("[data-open]"), d=e.target.closest("[data-del]");
    if (o) openRecord(+o.dataset.open);
    if (d){ journal = journal.filter(r=>r.id!==+d.dataset.del); saveJournal(); renderJournal(); }
  });
  $("#jCsv").onclick = () => journal.length && exportCSV();
  $("#jJson").onclick = () => download(`krs_journal_backup_${new Date().toISOString().slice(0,10)}.json`, JSON.stringify(journal,null,1), "application/json");
  $("#jImport").onchange = e => { const f=e.target.files[0]; if(!f) return; f.text().then(t=>{ try{ const arr=JSON.parse(t); if(Array.isArray(arr)){ const ids=new Set(journal.map(r=>r.id)); journal = journal.concat(arr.filter(r=>r&&r.id&&!ids.has(r.id)&&r.values&&MODELS[r.model])); journal.sort((a,b)=>b.id-a.id); saveJournal(); renderJournal(); } }catch(err){ $("#jSummary").insertAdjacentHTML("afterbegin", `<p class="hint e">Файл резервной копии не распознан.</p>`); } }); };
  let clearArm = 0;
  $("#jClear").onclick = () => { if (!journal.length) return;
    if (Date.now() - clearArm < 4000){ journal=[]; saveJournal(); renderJournal(); $("#jClear").textContent="Очистить журнал"; clearArm=0; }
    else { clearArm = Date.now(); $("#jClear").textContent="Нажмите ещё раз для удаления"; setTimeout(()=>{ $("#jClear").textContent="Очистить журнал"; }, 4000); } };
  loadJournal(); renderJournal();
  buildInputs(); buildS2(); renderModelTab(); renderAlgo(); recalc();
}
init();
