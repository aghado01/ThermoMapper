// The measurement cache is shared with the point-cloud slider. BARS sees a fixed snapshot of it.
function createEyeThermal({ frames, grid, selectedTemperature, selectTemperature, getFrame, applySpc, applyGrid, applyGraph }) {
  const el = id => document.getElementById(id);
  const panel = el("eye-clustering"), chart = el("eye-chart-window"), plot = el("eye-plot");
  const toggle = el("eye-chart-toggle"), pop = el("eye-pop-chart"), close = el("eye-close-chart");
  const home = chart.parentNode, sidebar = el("eye-sidebar");
  const plotLabel = el("eye-plot-label"), readout = el("eye-plot-readout"), diagnostic = el("eye-fit-diagnostic");
  const status = el("eye-analysis-status"), chartStatus = el("eye-chart-status");
  const spcForm = el("eye-spc-form"), bars = el("eye-bars-form");
  const range = el("eye-grid-form"), gridError = el("eye-grid-error");
  const graph = el("eye-graph-form"), graphStatus = el("eye-graph-status"), graphSummary = el("eye-graph-summary");
  const partial = el("eye-fit-measured"), sweep = el("eye-sweep-fit");
  const response = bars.elements.response, coordinate = bars.elements.coordinate;
  const descriptions = {
    magnetic: "Magnetic susceptibility χₘ = N Var(m) / T",
    scaledMagnetic: "Scaled susceptibility Tχₘ/N = Var(m)",
    fk: "FK susceptibility χ = ⟨Σ |C|²⟩ / N"
  };
  let endpoint, gridEndpoint, rangeRequest, appliedSpc, fit = null, job = null, popup = null, message = "";
  let appliedGraph, graphRequest;
  const format = n => Number(n.toPrecision(4)).toString();
  const values = form => Object.fromEntries([...form.elements].filter(e => e.name)
    .map(e => [e.name, e.type === "number" ? e.valueAsNumber : e.value]));
  function fill(form, settings) {
    for (const [name, value] of Object.entries(settings)) {
      const field = form.elements.namedItem(name);
      if (field?.type === "checkbox") field.checked = value;
      else if (field) field.value = value;
    }
  }
  function rows() {
    return grid().filter(t => frames.get(t)?.measurement)
      .map(t => ({temperature: t, value: frames.get(t).measurement[response.value]}));
  }
  function cancelFit() {
    job?.abort(); job = null; fit = null; message = "";
  }
  function openChart() {
    chart.hidden = false; toggle.setAttribute("aria-expanded", "true");
    if (popup && !popup.closed) popup.focus();
    draw();
  }
  function closeChart() {
    if (popup && !popup.closed) popup.close();
    chart.hidden = true; toggle.setAttribute("aria-expanded", "false");
  }
  toggle.onclick = () => chart.hidden ? openChart() : closeChart();
  close.onclick = closeChart;
  pop.onclick = () => {
    const win = window.open("", "_blank", "popup,width=660,height=495");
    if (!win) { message = "Allow pop-ups to open the chart in a separate browser window."; draw(); return; }
    popup = win; win.document.title = "EyeTorusToy · Susceptibility";
    win.document.head.append(document.querySelector("style").cloneNode(true));
    win.document.body.className = "eye-chart-popout";
    win.document.body.append(chart); pop.hidden = true;
    win.addEventListener("pagehide", () => {
      home.append(chart); pop.hidden = false; popup = null;
    }, { once: true });
  };
  window.addEventListener("pagehide", () => popup?.close());

  const left = 55, right = 406, top = 12, bottom = 164;
  function scaleX() {
    const ts = grid(), log = coordinate.value === "log", transform = log ? Math.log : t => t;
    const a = transform(ts[0]), span = transform(ts.at(-1)) - a;
    return {
      x: t => left + (transform(t) - a) / span * (right - left),
      t: frac => log ? Math.exp(a + frac * span) : a + frac * span
    };
  }
  function svg(tag, attrs, content) {
    const node = plot.ownerDocument.createElementNS("http://www.w3.org/2000/svg", tag);
    for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
    if (content !== undefined) node.textContent = content;
    plot.append(node);
    return node;
  }
  function draw() {
    if (!endpoint) return;
    const data = rows(), ts = grid();
    const built = frames.values().next().value?.graph;
    if (built) {
      const widths = built.mixtureBandwidth;
      const scale = widths ? "widths (G/C/L) " + [widths.gaussian, widths.cauchy, widths.laplacian].map(format).join(" / ") :
        built.bandwidth != null ? "width " + format(built.bandwidth) : "width unavailable";
      const topology = built.k == null ? "ε = " + format(built.radius) : built.filter + " K = " + built.k;
      graphSummary.textContent = built.edges.toLocaleString() + " edges · " + built.coupledComponents +
        " coupled components · " + built.repairEdges + " repair edges. " + built.metric + " · " + topology + " · " +
        built.kernel + " · " + scale + " · gauge ×" + format(built.gaugeFactor) + " · LMP " + (built.lmp ? "on" : "off") +
        (built.annularPaths ? " · paths admitted " + built.annularPaths.accepted.toLocaleString() + " of " + built.annularPaths.tested.toLocaleString() : "") +
        (built.magneticDiffusion ? " · heat time " + format(built.magneticDiffusion.time) + ", flux density " + format(built.magneticDiffusion.fluxDensity) : "");
    } else graphSummary.textContent = "";
    const counts = built?.birthCountsBelow15DegreeSteps;
    el("eye-birth-summary").hidden = !counts;
    if (counts) {
      const lines = counts.map((count, i) => "Below " + (15 * (i + 1)) + "° · " + count.toLocaleString());
      lines.push("No acute witness · " + (built.annularPaths.tested - counts.at(-1)).toLocaleString());
      el("eye-birth-counts").replaceChildren(...lines.map(line => {
        const entry = document.createElement("div"); entry.textContent = line; return entry;
      }));
    }
    partial.disabled = !!job || data.length < 4;
    sweep.disabled = !!job;
    sweep.textContent = ts.length < 4 ? "Measure sweep" : data.length === ts.length ? "Refit full sweep" : "Measure sweep & fit";
    status.textContent = chartStatus.textContent = data.length + " / " + ts.length + " temperatures measured" + (message ? " · " + message : "");
    if (chart.hidden || !ts.length) return;
    plot.replaceChildren();
    const { x, t } = scaleX();
    const ys = [0, ...data.map(d => d.value)];
    if (fit) fit.mean.forEach((v, i) => ys.push(v - fit.sd[i], v + fit.sd[i]));
    const lo = Math.min(...ys), hi = Math.max(...ys);
    const y = value => bottom - (bottom - top) * (value - lo) / (hi - lo || 1);
    const label = (px, py, text, anchor) => svg("text", {x: px, y: py, fill: "#aebdcb",
      "font-size": 10.5, "text-anchor": anchor}, text);
    const line = (x1, y1, x2, y2, color, dash = "") => svg("line", {x1, y1, x2, y2, stroke: color, "stroke-dasharray": dash});
    for (let i = 0; i <= 4; i++) {
      const tick = lo + (hi - lo || 1) * i / 4;
      line(left, y(tick), right, y(tick), "#35404d"); label(left - 6, y(tick) + 3, format(tick), "end");
      const tx = left + (right - left) * i / 4;
      label(tx, bottom + 17, format(t(i / 4)), "middle");
    }
    label((left + right) / 2, 201, coordinate.value === "log" ? "Temperature T (log scale)" : "Temperature T", "middle");
    if (fit) {
      const coords = (i, value) => x(fit.temperatures[i]) + "," + y(value);
      const upper = fit.mean.map((v, i) => coords(i, v + fit.sd[i]));
      const lower = fit.mean.map((v, i) => coords(i, v - fit.sd[i])).reverse();
      svg("polygon", {points: [...upper, ...lower].join(" "), fill: "#63cdd2", opacity: .19});
      svg("polyline", {points: fit.mean.map((v, i) => coords(i, v)).join(" "), fill: "none", stroke: "#71d7d4", "stroke-width": 2});
    }
    const selected = selectedTemperature();
    if (selected !== undefined) line(x(selected), top, x(selected), bottom, "#d5dae2", "3 4");
    for (const row of data) {
      const node = svg("circle", {cx: x(row.temperature), cy: y(row.value),
        r: row.temperature === selected ? 4.1 : 2.8, fill: "#f2bc7b", stroke: "#2d241c"});
      const title = plot.ownerDocument.createElementNS(node.namespaceURI, "title");
      title.textContent = "T = " + format(row.temperature) + " · " + format(row.value); node.append(title);
    }
    plotLabel.textContent = descriptions[response.value];
    const current = data.find(r => r.temperature === selected);
    readout.textContent = selected === undefined ? "" : "Selected T = " + format(selected) +
      (current ? " · measured " + format(current.value) : " · awaiting measurement");
    diagnostic.textContent = fit ? "BARS on " + fit.count + " temperatures · " +
      ({Converged: "converged", NotConverged: "convergence criteria unmet", Undetermined: "convergence undetermined"}[fit.verdict]) +
      " · max fit R̂ " + (fit.fitRHat === null ? fit.fitRHatState : fit.fitRHat.toFixed(3)) +
      ". Global peak T, posterior mean " + format(fit.peak.mean) + " (95% interval " +
      format(fit.peak.lower) + "–" + format(fit.peak.upper) + ")." : "";
  }
  plot.onclick = event => {
    const matrix = plot.getScreenCTM(), data = rows();
    if (!matrix || !data.length) return;
    const pt = plot.createSVGPoint(); pt.x = event.clientX; pt.y = event.clientY;
    const px = pt.matrixTransform(matrix.inverse()).x, { x } = scaleX();
    const closest = data.reduce((a, b) => Math.abs(x(a.temperature) - px) <= Math.abs(x(b.temperature) - px) ? a : b);
    selectTemperature(closest.temperature);
  };

  async function run(full) {
    if (job || !bars.reportValidity()) return;
    openChart();
    const controller = new AbortController(), signal = controller.signal;
    const settings = values(bars);
    delete settings.response;
    job = controller;
    try {
      if (full) {
        message = "Sampling the current cloud"; draw();
        const needed = grid().filter(t => !frames.has(t));
        async function measure() {
          while (needed.length) {
            signal.throwIfAborted();
            await getFrame(needed.shift());
          }
        }
        await Promise.all([measure(), measure()]);
      }
      signal.throwIfAborted();
      const observations = rows();
      if (full && grid().length < 4) { message = "Sweep complete. A cubic fit needs at least four temperatures."; return; }
      if (observations.length < 4) throw new Error("A cubic fit needs at least four temperatures with SW draws.");
      message = "Fitting " + settings.chains + " BARS chains…"; draw();
      const res = await fetch(endpoint, {method: "POST", signal, headers: {"Content-Type": "application/json"},
        body: JSON.stringify({observations, settings})});
      if (!res.ok) throw new Error((await res.json().catch(() => ({}))).error || "BARS returned HTTP " + res.status);
      const fitted = await res.json(); signal.throwIfAborted();
      fit = fitted; message = "";
    } catch (error) {
      if (!signal.aborted) { message = error.message; controller.abort(); }
    } finally {
      if (job === controller) { job = null; draw(); }
    }
  }
  partial.onclick = () => run(false);
  bars.onsubmit = e => { e.preventDefault(); run(true); };
  bars.oninput = () => { cancelFit(); draw(); };
  range.onsubmit = async e => {
    e.preventDefault();
    const settings = values(range);
    rangeRequest?.abort();
    const controller = new AbortController(); rangeRequest = controller;
    gridError.hidden = true;
    try {
      const res = await fetch(gridEndpoint, {method: "POST", signal: controller.signal,
        headers: {"Content-Type": "application/json"}, body: JSON.stringify(settings)});
      if (!res.ok) throw new Error((await res.json()).error);
      const next = await res.json(); controller.signal.throwIfAborted();
      if (next.length === grid().length && next.every((t, i) => t === grid()[i])) return;
      cancelFit(); applyGrid(next); draw();
    } catch (error) {
      if (!controller.signal.aborted) { gridError.textContent = error.message; gridError.hidden = false; }
    }
  };
  spcForm.onsubmit = e => {
    e.preventDefault(); const next = values(spcForm);
    if (Object.keys(next).every(k => next[k] === appliedSpc[k])) return;
    cancelFit(); appliedSpc = { ...appliedSpc, ...next }; applySpc(appliedSpc); draw();
  };
  function graphFields() {
    const inputs = graph.elements;
    function show(name, visible) {
      inputs[name].disabled = !visible;
      inputs[name].closest("label").hidden = !visible;
    }
    const mode = inputs.neighborhood.value;
    const landmarks = mode === "LandmarkAnnularPaths";
    const annular = landmarks || mode === "AnnularPaths";
    for (const option of inputs.metric.options) option.disabled = annular && option.value !== "euclidean";
    if (annular) inputs.metric.value = "euclidean";
    show("minkowskiP", inputs.metric.value === "minkowski");
    const knn = !annular && mode !== "EpsilonBall";
    show("k", knn); show("radius", mode === "EpsilonBall");
    for (const name of ["outerRadius", "innerRadius", "stepRadius", "angleDegrees", "captureBirthAngles"]) show(name, annular);
    show("diffusionTime", inputs.diffusion.value !== "Off");
    show("fluxDensity", ["XY", "XZ", "YZ"].includes(inputs.diffusion.value));
    for (const name of ["landmarkCount", "nearestLandmarks", "proposalDraws", "landmarkBandwidth", "landmarkSeed"]) show(name, landmarks);
    for (const weight of ["gaussianWeight", "cauchyWeight", "laplacianWeight"])
      show(weight, inputs.kernel.value === "Mixture");
    show("fixedBandwidth", inputs.bandwidth.value === "Fixed");
    show("scaleRank", knn && inputs.bandwidth.value !== "Fixed");
    inputs.scaleRank.max = inputs.k.value;
    show("scaleEdges", inputs.bandwidth.value === "MeanEdgeDistance" && inputs.repair.value !== "NoRepair" && (!knn || !inputs.scaleRank.value));
    show("lmpRank", inputs.lmp.value !== "Off");
  }
  graph.oninput = () => { graphRequest?.abort(); graphStatus.textContent = "Unapplied settings"; graphFields(); };
  graph.onsubmit = async event => {
    event.preventDefault();
    const next = { ...appliedGraph };
    for (const field of graph.elements) {
      if (!field.name || field.name === "k" || field.disabled) continue;
      next[field.name] = field.type === "checkbox" ? field.checked :
        field.type !== "number" ? field.value : field.value === "" ? null : field.valueAsNumber;
    }
    const k = graph.elements.k.disabled ? appliedSpc.k : graph.elements.k.valueAsNumber;
    if (k === appliedSpc.k && Object.keys(next).every(key => next[key] === appliedGraph[key])) {
      graphStatus.textContent = "Using the current graph settings.";
      if (!frames.has(selectedTemperature())) selectTemperature(selectedTemperature());
      return;
    }
    graphRequest?.abort();
    const controller = new AbortController(); graphRequest = controller;
    graphStatus.textContent = "Compiling graph and sampling the selected temperature…";
    try {
      const settings = await applyGraph(next, k, controller.signal);
      cancelFit(); appliedGraph = next; appliedSpc = settings;
      graphStatus.textContent = "Graph applied."; draw();
    } catch (error) {
      if (!controller.signal.aborted) graphStatus.textContent = error.name === "AbortError" ? "Graph update interrupted." : error.message;
    }
  };
  el("eye-open-graph").onclick = () => { sidebar.value = "graph"; sidebar.onchange(); };
  function setScene(params, spc, graphSettings, first) {
    cancelFit(); rangeRequest?.abort(); gridError.hidden = true;
    graphRequest?.abort(); graphStatus.textContent = "";
    endpoint = params?.barsEndpoint; gridEndpoint = params?.gridEndpoint;
    const live = Boolean(endpoint && params?.assignmentEndpoint);
    panel.hidden = toggle.hidden = !live;
    sidebar.querySelector('[value="clustering"]').disabled = !live;
    sidebar.querySelector('[value="graph"]').disabled = !live || !graphSettings;
    el("eye-open-graph").hidden = !live || !graphSettings;
    if (!live) {
      closeChart();
      if (sidebar.value === "clustering" || sidebar.value === "graph") { sidebar.value = "graphics"; sidebar.onchange(); }
      return;
    }
    appliedSpc = spc; fill(spcForm, spc);
    appliedGraph = graphSettings;
    if (appliedGraph) { fill(graph, { ...appliedGraph, k: spc.k }); graphFields(); }
    fill(range, {minimum: grid()[0], maximum: grid().at(-1), count: grid().length});
    if (first) fill(bars, params.barsSettings);
    draw();
    if (first && new URLSearchParams(location.search).get("analysis") === "1") run(true);
  }
  return {setScene, draw};
}
