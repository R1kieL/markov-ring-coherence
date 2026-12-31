(() => {
  "use strict";
  const root = document.getElementById("experiment");
  const el = id => root.querySelector("#mc-" + id);
  const π = Math.PI;
  const ink = "var(--ink)", muted = "var(--muted)", rule = "var(--rule)";
  const fit = "var(--accent)", miss = "var(--second)", paper = "var(--paper)";
  const fmt = (x, n = 4) => Number(x).toFixed(n);
  const clean = (x, n) => String(+fmt(x, n));
  const clamp = (x, a, b) => Math.max(a, Math.min(b, x));
  const label = (x, y, text, color = muted, align = "middle", more = "") =>
    `<text x="${x}" y="${y}" text-anchor="${align}" fill="${color}" ${more}>${text}</text>`;

  // Frequencies lie on a tenths grid. Compare the budget in cents
  // to the infinite-size limit by integer arithmetic before any search.
  function solve(g, w, b) {
    const q = w / g;
    const limit = w * w / g;
    const compare = Math.round(100*b)*Math.round(10*g) - 10*Math.round(10*w)**2;
    const angle = Math.atan2(g, w);
    let first = Math.max(3, Math.floor(π / angle) + 1);
    // For q=1 the four-state endpoint would require a zero reverse rate.
    if (w === g) first = 5;
    function ring(n) {
      if (n < first) return null;
      const k = π / n, t = q * Math.tan(k), z = Math.atanh(t);
      const sum = g / (2 * Math.sin(k)**2);
      const diff = w / Math.sin(2*k);
      return {
        n, cost: 2 * z * diff, J: diff / n, A: 2 * n * z,
        u: sum * (1+t) / 2, v: sum * (1-t) / 2
      };
    }
    let next = null;
    if (compare > 0) {
      let lo = first - 1, hi = first;
      while (ring(hi).cost > b) hi *= 2;
      while (hi - lo > 1) {
        const m = (hi + lo) >> 1;
        if (ring(m).cost <= b) hi = m;
        else lo = m;
      }
      next = hi;
    }
    return {g, w, b, q, limit, first, ring, next, compare};
  }

  const control = (id, title, min, max, step, value) => `
    <div class="mc-control">
      <label for="mc-${id}">${title}</label>
      <input id="mc-${id}" type="number" step="${step}" min="${min}" max="${max}" value="${value}" inputmode="decimal">
      <input id="mc-${id}-range" type="range" step="${step}" min="${min}" max="${max}" value="${value}"
             aria-label="${title}">
    </div>`;

  root.innerHTML = `
  <style>
    #experiment .mc { font-family:var(--sans); color:var(--ink); font-variant-numeric:tabular-nums; line-height:1.42; }
    #experiment .mc :is(p,h2,h3,figure) { margin:0; }
    #experiment .mc :is(input,button,summary) { accent-color:var(--accent); }
    #experiment .mc :is(button,summary,input[type=range]) { cursor:pointer; }
    #experiment .mc :is(input,button,summary,svg[tabindex]):focus-visible { outline:2px solid var(--accent); outline-offset:3px; }
    #experiment .mc-controls { display:grid; grid-template-columns:repeat(3,minmax(0,1fr)); column-gap:clamp(20px,4vw,55px); padding:14px 0 9px; border-block:1px solid var(--rule); }
    #experiment .mc-control { display:grid; grid-template-columns:minmax(0,1fr) auto; align-items:center; column-gap:4px; }
    #experiment .mc-control label { font-size:14px; font-weight:600; }
    #experiment .mc-control input[type=number] { width:5.1em; background:transparent; color:var(--accent); border:0; border-bottom:1px solid var(--rule); border-radius:0; padding:2px 0; font:600 18px var(--mono); text-align:right; }
    #experiment .mc-control input[type=range] { display:block; grid-column:1/-1; width:100%; min-height:30px; margin:2px 0 0; }
    #experiment .mc-result { display:flex; align-items:center; justify-content:space-between; gap:8px 22px; padding:18px 0 19px; border-bottom:1px solid var(--rule); }
    #experiment .mc-result h2 { font:normal clamp(32px,4.1vw,46px)/1.08 var(--serif); letter-spacing:-.035em; color:var(--accent); }
    #experiment .mc-kicker { font:600 11px/1.4 var(--sans); color:var(--muted); letter-spacing:.095em; text-transform:uppercase; }
    #experiment .mc-why { flex:1; max-width:560px; font-size:15px; }
    #experiment .mc-link { background:none; border:0; padding:7px 0; color:var(--accent); text-decoration:underline; text-underline-offset:4px; font-size:14px; }
    #experiment .mc-plates { display:grid; grid-template-columns:minmax(0, 43fr) minmax(0, 57fr); column-gap:clamp(12px,2.5vw,30px); padding-block:20px 16px; }
    #experiment .mc-plates figure { min-width:0; }
    #experiment .mc-plates figure + figure { border-left:1px solid var(--rule); padding-left:clamp(12px,2.5vw,30px); }
    #experiment .mc h3 { font:normal clamp(21px,2.1vw,25px)/1.15 var(--serif); letter-spacing:-.02em; margin-bottom:9px; }
    #experiment .mc-sides { display:grid; gap:2%; grid-template-columns:repeat(2,minmax(0,1fr)); }
    #experiment .mc :is(button,svg) { -webkit-tap-highlight-color:transparent; }
    #experiment .mc-specimen { display:block; background:none; color:var(--ink); border:0; padding:0 0 5px; width:100%; min-width:0; text-align:center; }
    #experiment .mc-specimen:disabled { opacity:1; cursor:default; }
    #experiment .mc-specimen:not(:disabled):hover .mc-cost { text-decoration:underline; text-underline-offset:4px; }
    #experiment .mc-specimen svg { width:100%; height:auto; max-height:188px; margin:auto; }
    #experiment .mc-cost { display:block; font:500 clamp(19px,2.2vw,23px)/1.35 var(--mono); letter-spacing:-.04em; }
    #experiment .mc-verdict { display:block; font:500 13px/1.4 var(--sans); }
    #experiment .mc svg { display:block; overflow:visible; }
    #experiment .mc figcaption { font-size:13px; line-height:1.45; color:var(--muted); padding-top:8px; }
    #experiment #mc-curve { width:100%; font:12px var(--sans); touch-action:pan-y; cursor:crosshair; }
    #experiment .mc-inspect { border-block:1px solid var(--rule); padding:15px 0; display:grid; grid-template-columns:auto repeat(4,minmax(0,1fr)); align-items:center; gap:12px 2.5%; }
    #experiment .mc-metric { min-width:0; }
    #experiment .mc-metric span { display:block; color:var(--muted); font-size:13px; margin-bottom:3px; }
    #experiment .mc-metric strong { display:block; font:500 17px/1.2 var(--mono); }
    #experiment .mc-stepper { display:flex; align-items:center; gap:8px; margin-top:4px; }
    #experiment .mc-stepper button { background:none; width:34px; height:34px; padding:0; line-height:1; font-size:20px; border:1px solid var(--rule); color:var(--accent); border-radius:2px; }
    #experiment .mc-stepper button:disabled { opacity:.35; cursor:default; }
    #experiment .mc-stepper button:enabled:hover { border-color:var(--accent); background:var(--soft); }
    #experiment .mc-stepper output { min-width:3.7em; font:600 15px var(--mono); text-align:center; }
    #experiment .mc-note { font-size:14px; padding:13px 0 0; color:var(--muted); }
    #experiment .mc details { margin-top:12px; font-size:14px; }
    #experiment .mc summary { color:var(--accent); font-weight:600; padding-block:5px; }
    #experiment .mc details p { max-width:78ch; margin-top:8px; }
    #experiment .mc details .mc-eq { font:normal clamp(17px, 2vw,21px)/1.45 var(--serif); }
    @media (max-width:850px) {
      #experiment .mc-result { flex-wrap:wrap; }
      #experiment .mc-why { min-width:240px; }
      #experiment .mc-inspect { grid-template-columns:auto repeat(2,minmax(0,1fr)); }
      #experiment .mc-inspect > div:first-child { grid-row:span 2; }
    }
    @media (max-width:740px) {
      #experiment .mc-controls { grid-template-columns:1fr; padding:8px 0; gap:5px; }
      #experiment .mc-control { grid-template-columns:minmax(8.7em,auto) 1fr auto; gap:9px; }
      #experiment .mc-control input[type=range] { grid-area:1/2; }
      #experiment .mc-control input[type=number] { grid-area:1/3; font-size:16px; }
      #experiment .mc-plates { grid-template-columns:1fr; row-gap:20px; }
      #experiment .mc-plates figure + figure { border-left:0; padding:16px 0 0; border-top:1px solid var(--rule); }
      #experiment .mc-sides { max-width:430px; margin:auto; }
      #experiment .mc-result { display:grid; grid-template-columns:1fr auto; }
      #experiment .mc-why { grid-area:2/1/3/-1; min-width:0; }
      #experiment .mc-result h2 { font-size:32px; }
      #experiment .mc-specimen svg { max-height:160px; }
    }
    @media (max-width:520px) {
      #experiment .mc-inspect { grid-template-columns:repeat(2,minmax(0,1fr)); }
      #experiment .mc-inspect > div:first-child { grid-column:1/-1; grid-row:auto; display:flex; align-items:center; justify-content:space-between; }
      #experiment .mc-stepper { margin:0; }
      #experiment .mc-metric strong { font-size:16px; }
      #experiment .mc-verdict { font-size:12px; }
      #experiment .mc-control { grid-template-columns:116px 1fr auto; gap:6px; }
      #experiment .mc-control label { font-size:13px; }
      #experiment .mc-control input[type=number] { width:4.4em; }
      #experiment .mc-control input[type=range] { min-width:0; }
      #experiment .mc-result { gap:10px 4px; }
      #experiment .mc-result h2 { font-size:28px; }
      #experiment .mc-link { font-size:13px; }
    }
  </style>
  <div class="mc">
    <div class="mc-controls" role="group" aria-label="Clock parameters per unit time">
      ${control("g","Decay rate γ",0.5,2.5,0.1,"1.0")}
      ${control("w","Angular frequency ω",0.5,5,0.1,"2.0")}
      ${control("b","Entropy budget",0,100,0.01,"5.00")}
    </div>
    <div class="mc-result">
      <div><div class="mc-kicker">Smallest ring</div><h2 id="mc-answer" aria-live="polite"></h2></div>
      <p class="mc-why" id="mc-reason"></p>
      <button class="mc-link" type="button" id="mc-reset">Reset example</button>
    </div>
    <div class="mc-plates">
      <figure>
        <h3 id="mc-comp-title">One more state</h3>
        <div class="mc-sides" id="mc-sides"></div>
        <figcaption id="mc-pairnote"></figcaption>
      </figure>
      <figure>
        <h3>Least entropy production</h3>
        <svg id="mc-curve" role="slider" tabindex="0" aria-label="Inspect a state count on the cost curve"></svg>
        <figcaption id="mc-plotnote"></figcaption>
      </figure>
    </div>
    <div class="mc-inspect" aria-label="Optimal homogeneous ring at the inspected size">
      <div>
        <div class="mc-kicker">Inspect ring</div>
        <div class="mc-stepper">
          <button id="mc-smaller" type="button" aria-label="One fewer state">−</button>
          <output id="mc-size"></output>
          <button id="mc-larger" type="button" aria-label="One more state">+</button>
        </div>
      </div>
      <div class="mc-metric"><span>Cost σ<sub>min</sub></span><strong id="mc-sigma"></strong></div>
      <div class="mc-metric"><span>Forward rate u</span><strong id="mc-forward"></strong></div>
      <div class="mc-metric"><span>Reverse rate w</span><strong id="mc-reverse"></strong></div>
      <div class="mc-metric"><span>Edge current J</span><strong id="mc-current"></strong></div>
    </div>
    <p class="mc-note">Use the slowest nonzero pair −γ ± iω on a single ring with positive rates in both directions. This calculator keeps ω ≥ γ. Rates and budget use the same time unit, with entropy in units of <i>k</i><sub>B</sub>.</p>
    <details>
      <summary>Why does one comparison settle every size?</summary>
      <p>Write κ = π/N and q = ω/γ. The angle test q tan κ &lt; 1 is strict because both directions must remain possible. For q ≥ 1 the minimum at each feasible size occurs when all forward rates agree and all reverse rates agree.</p>
      <p class="mc-eq">σ<sub>min</sub> = 2ω artanh(q tan κ) / sin(2κ).</p>
      <p>This cost decreases strictly with N and approaches ω²/γ from above. A budget equal to that limit still excludes every finite ring. The two neighboring costs decide exactly where a larger budget first works.</p>
      <p>To recover the rates, solve u + w = γ / (2 sin² κ) and u − w = ω / sin(2κ). Then J = (u − w)/N and σ = J N log(u/w). At ω &lt; γ the optimum can involve unequal rates. The low-frequency manuscript treats that regime.</p>
    </details>
  </div>`;

  let state, selection, chart;
  const defaults = {g:1, w:2, b:5};
  let inputs = {...defaults};

  function specimen(n) {
    const data = state.ring(n);
    const ok = data && data.cost <= state.b;
    const col = data ? (ok ? fit : miss) : muted;
    const many = n > 96;
    const point = (angle, radius) => [100+radius*Math.sin(angle), 90-radius*Math.cos(angle)];
    const xy = ([x,y]) => fmt(x,2) + "," + fmt(y,2);
    const dots = [];
    if (!many) {
      for (let j=0; j<n; j++) dots.push(point(j*2*π/n, 77));
    }
    const size = Math.max(1.25, Math.min(6.4, 130/n));
    const edges = many
      ? `<circle cx="100" cy="90" r="76" stroke="${col}" stroke-width="5" fill="none" opacity=".7"/>`
      : `<polygon points="${dots.map(xy).join(" ")}" fill="none" stroke="${col}" stroke-width="1.5" opacity=".66"/>
        ${dots.map(([x,y])=>`<circle cx="${x}" cy="${y}" r="${size}" fill="${paper}" stroke="${col}" stroke-width="${Math.min(2.3,size*.62)}"/>`).join("")}`;
    // Two counter-rotating arrows indicate positive rates in both directions.
    let arrows = "";
    if (data) {
      for (const [start, direction, width] of [[-.78,1,2.5],[π+.78,-1,1.25]]) {
        const end = start + direction*1.56;
        const r = 51;
        arrows += `<path d="M${xy(point(start,r))} A${r},${r} 0 0,${direction>0 ? 1 : 0} ${xy(point(end,r))}"
          fill="none" stroke="${col}" stroke-width="${width}" stroke-linecap="round"/>
          <path d="M${xy(point(end-direction*.16,r-4))} L${xy(point(end,r))} L${xy(point(end-direction*.16,r+4))}"
          fill="none" stroke="${col}" stroke-width="${width}" stroke-linejoin="round"/>`;
      }
    }
    const delta = data ? Math.abs(data.cost-state.b) : 0;
    const exact = data && delta === 0;
    const digits = data && delta>0 && delta<.001 ? Math.min(9,Math.max(4,1-Math.floor(Math.log10(delta)))) : 4;
    const message = !data ? "Angle excluded" : exact ? "At budget" :
      (delta < 1e-4 ? delta.toExponential(1) : clean(delta,4)) + (ok ? " spare" : " over");
    const val = data ? fmt(data.cost,digits) : "—";
    return `<button class="mc-specimen" type="button" data-size="${n}" style="color:${col}"
      aria-label="${n} states, ${data ? "minimum cost " + val + ", " : ""}${message}" ${data?"":"disabled"}>
      <svg viewBox="0 0 200 180" aria-hidden="true">
        <circle cx="100" cy="90" r="63" fill="${col}" opacity=".045"/>
        ${edges}${arrows}
        ${label(100,94,n,col,"middle",`style="font:normal ${n>=1000 ? 33:42}px var(--serif)"`)}
        ${label(100,114,"states",muted,"middle",'style="font:14px var(--sans)"')}
      </svg>
      <span class="mc-cost" ${digits>5 ? 'style="font-size:15px"':""}>${val}</span>
      <span class="mc-verdict">${message}</span>
    </button>`;
  }

  function render() {
    const {g,w,b} = inputs;
    state = solve(g,w,b);
    const {first,next,limit,compare} = state;
    for (const key of ["g","w","b"]) {
      const range = el(key+"-range");
      if (key==="w") {
        range.min = g;
        el("w").min = g;
      }
      if (key==="b") range.max = Math.max(10,5*Math.ceil(2*limit/5),5*Math.ceil(b/5));
      range.value = inputs[key];
      if (document.activeElement!==el(key)) el(key).value = fmt(inputs[key],key==="b"?2:1);
    }
    const left = next ? next-1 : first;
    const right = next || Math.max(first+1,2*first);
    selection = right;
    el("answer").textContent = next ? next+" states" : "No finite ring";
    el("reason").textContent = next
      ? `The spectral angle requires at least ${first} states. ${first===next
          ? "That smallest ring also meets the budget."
          : `The budget requires ${next-first} more.`} The large-ring limit is ${fmt(limit)}.`
      : `The budget is ${compare===0?"equal to":"below"} the large-ring limit of ${fmt(limit)}. Every finite ring costs more.`;
    el("comp-title").textContent = next ? "One more state" : "Even doubling falls short";
    el("sides").innerHTML = specimen(left)+specimen(right);
    el("pairnote").textContent = (next && first===next
      ? "At the smaller size no positive pair of rates can realize this angle."
      : "The number below each ring is its least cost. Choose a ring to inspect the rates.") +
      (right>96 ? " A solid band represents more than 96 sites." : "");
    draw();
  }

  function draw() {
    const svg=el("curve");
    const {first, next, b, limit, ring} = state;
    const width = Math.max(245, Math.round(svg.getBoundingClientRect().width || 460));
    const height = width<370 ? 235 : 254;
    const last = next ? next+Math.max(6,Math.ceil(.47*next)) : 2*first+4;
    let start = next ? Math.max(first,next-Math.max(3,Math.ceil(.24*next))) : first;
    // Trim the distant, steep part of the curve so the crossing stays legible.
    while(next && start < next-1 && ring(start).cost-limit>3.25*(b-limit)) start++;
    const topCost = ring(start).cost, span = topCost-limit;
    const above=b>topCost+span*.6, below=b<limit-span*.28;
    const ymax = Math.max(topCost, above ? topCost : b);
    const ymin = below ? limit : Math.min(limit,b);
    const precision = clamp(1-Math.floor(Math.log10(ymax-ymin)),1,6);
    const left = Math.max(35,12+7.1*fmt(ymax,precision).length);
    const right=width-17, top=26, base=height-42;
    const x = n => left+(right-left)*(n-start)/(last-start);
    const y = z => top+(base-top)*(ymax-z)/(ymax-ymin);
    const jump = Math.max(1,Math.ceil((last-start)/Math.max(3,Math.floor((right-left)/14))));
    chart = {start,last,x,y,left,right,width};
    const path = [], dots = [], ticks = [];
    const choices = new Set([start,last,selection]);
    if (next) { choices.add(next); if(next>first) choices.add(next-1); }
    for(let n=start; n<=last; n+=jump) choices.add(n);
    const axis = [...choices].sort((a,b)=>a-b);
    let parts="";
    for(let i=0; i<=4; i++) {
      const z = ymin+(ymax-ymin)*i/4, Y=y(z);
      if (Math.abs(Y-y(limit))<10) continue;
      if(!above && !below && Math.abs(Y-y(b))<14) continue;
      parts += `<path d="M${left} ${Y}H${right}" stroke="${rule}" fill="none"/>`;
      parts += label(left-7,Y+4,clean(z,precision),muted,"end");
    }
    parts += `<path d="M${left} ${y(limit)}H${right}" stroke="${muted}" stroke-dasharray="2 4" stroke-width="1.2"/>`;
    const coincide = !above && !below && Math.abs(y(limit)-y(b))<15;
    const capLabel = above ? "Budget above range" : below ? "Budget below range"
      : b===limit ? "Budget = limit" : "Budget "+fmt(b,2);
    if(!above && !below) {
      parts += `<path d="M${left} ${y(b)}H${right}" stroke="${miss}" stroke-dasharray="6 4" stroke-width="1.5"/>`;
    }
    // The top-right corner is reserved for the budget label when it
    // lies outside the range or visually coincides with the lower limit.
    const capY = above || below || coincide ? 13 : Math.max(13,y(b)-7);
    parts += label(right,capY,capLabel,miss,"end",'font-weight="600"');
    parts += label(left, y(limit)+15, "Limit "+clean(limit,Math.max(2,precision)), muted, "start");
    for (const n of axis) {
      if(n<start || n>last) continue;
      const X=x(n), cost=ring(n).cost, Y=y(cost), col=cost<=b?fit:miss;
      path.push(`${fmt(X,2)},${fmt(Y,2)}`);
      if(next && (n===next || n===next-1)) {
        parts += `<path d="M${X} ${Y}V${base}" stroke="${col}" stroke-width="1" stroke-opacity=".48" stroke-dasharray="2 3"/>`;
      }
      dots.push(`<circle cx="${X}" cy="${Y}" r="${next&&(n===next||n===next-1)?4.3:2.6}" fill="${col}" stroke="${paper}" stroke-width="1"/>`);
    }
    const tickDistance = (String(last).length+1)*8.3;
    const preferred = [next, start,last, next ? next-1 : 2*first, ...axis];
    const marked=[];
    for (const t of preferred) {
      if(t==null||t<start||t>last||marked.some(n=>Math.abs(x(n)-x(t))<tickDistance)) continue;
      marked.push(t);
      ticks.push(label(x(t),height-6,t,t===next?fit:muted,"middle",t===next?'font-weight="700"':""));
      ticks.push(`<path d="M${x(t)} ${base+20}v4" stroke="${muted}"/>`);
    }
    parts += `<polyline points="${path.join(" ")}" fill="none" stroke="${ink}" stroke-opacity=".7" stroke-width="1.5" stroke-linejoin="round"/>
      ${dots.join("")}${ticks.join("")}
      ${label(left-10,height-6,"N",ink,"end",'font-style="italic"')}
      <circle id="mc-halo" cx="0" cy="0" r="7.2" stroke-width="1.7" fill="none"/>`;
    svg.setAttribute("viewBox",`0 0 ${width} ${height}`);
    svg.setAttribute("aria-valuemin",start);
    svg.setAttribute("aria-valuemax",last);
    svg.innerHTML=parts;
    el("plotnote").textContent = `Select a point or use the arrow keys to inspect N. ${jump===1 ? "Dots are integer sizes." : "Only some sizes are marked."} Lines guide the eye.`;
    inspect(selection);
  }

  function inspect(n) {
    selection=clamp(n,chart.start,chart.last);
    const {cost,u,v,J} = state.ring(selection);
    const col=cost<=state.b?fit:miss;
    const data={sigma:cost,forward:u,reverse:v,current:J};
    for(const [key,x] of Object.entries(data)) {
      el(key).textContent=x>99999 ? x.toPrecision(5) : x<.0001 ? x.toExponential(3) : fmt(x);
    }
    el("size").textContent="N = "+selection;
    el("smaller").disabled=selection===chart.start;
    el("larger").disabled=selection===chart.last;
    el("sigma").style.color=col;
    el("halo").setAttribute("cx",chart.x(selection));
    el("halo").setAttribute("cy",chart.y(cost));
    el("halo").setAttribute("stroke",col);
    el("curve").setAttribute("aria-valuenow",selection);
    el("curve").setAttribute("aria-valuetext",`${selection} states, cost ${fmt(cost,6)}`);
  }

  for(const key of ["g","w","b"]) {
    for(const target of [el(key),el(key+"-range")]) {
      target.addEventListener("input",()=>{
        const value=target.valueAsNumber;
        if (!Number.isFinite(value) || (target.type==="number" && !target.validity.valid)) return;
        inputs[key]=value;
        if (key==="g" && inputs.w<value) inputs.w=value;
        render();
      });
    }
    el(key).addEventListener("change",()=>{
      const input=el(key), raw=input.valueAsNumber, scale=key==="b"?100:10;
      if(Number.isFinite(raw)) inputs[key]=clamp(Math.round(raw*scale)/scale,+input.min,+input.max);
      if(inputs.w<inputs.g) inputs.w=inputs.g;
      input.value=fmt(inputs[key],key==="b"?2:1);
      render();
    });
  }
  el("reset").onclick = () => { inputs={...defaults}; render(); };
  el("smaller").onclick = () => inspect(selection-1);
  el("larger").onclick = () => inspect(selection+1);
  el("sides").addEventListener("click",event=>{
    const btn=event.target.closest("[data-size]");
    if(btn && !btn.disabled) inspect(+btn.dataset.size);
  });
  const svg=el("curve");
  function pointAt(event) {
    const x=event.clientX-svg.getBoundingClientRect().left;
    inspect(Math.round(chart.start+(chart.last-chart.start)*(x-chart.left)/(chart.right-chart.left)));
  }
  svg.addEventListener("pointerdown",pointAt);
  svg.addEventListener("pointermove",event=>{if(event.buttons===1)pointAt(event);});
  svg.addEventListener("keydown",event=>{
    const moves={ArrowLeft:selection-1,ArrowDown:selection-1,ArrowRight:selection+1,ArrowUp:selection+1,Home:chart.start,End:chart.last};
    if(Object.hasOwn(moves,event.key)) {event.preventDefault(); inspect(moves[event.key]);}
  });

  if (window.location?.hash === "#tight") inputs.b=4.01;
  if (window.location?.hash === "#limit") inputs.b=4;
  render();
  if(window.ResizeObserver) {
    new ResizeObserver(()=>{if(Math.round(svg.getBoundingClientRect().width)!==chart.width) draw();}).observe(svg);
  } else window.addEventListener("resize",draw);
})();
