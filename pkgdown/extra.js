// Keep long column labels and numbers intact on small screens. Only the
// table scrolls. Make the region focusable when there are more columns.
document.addEventListener("DOMContentLoaded", () => {
  for (const table of document.querySelectorAll("main table.table")) {
    if (!table.rows.length || table.rows[0].cells.length < 4) continue;
    const region = document.createElement("div");
    region.className = "wide-results";
    table.before(region);
    region.append(table);
    const adjust = () => {
      if (region.scrollWidth > region.clientWidth + 1) {
        region.tabIndex = 0;
        region.setAttribute("role", "region");
        region.setAttribute("aria-label", "Results table. Scroll horizontally for more columns.");
      } else {
        for (const key of ["tabindex", "role", "aria-label"]) region.removeAttribute(key);
      }
    };
    adjust();
    if (window.ResizeObserver) new ResizeObserver(adjust).observe(region);
  }
});

// Only replace the tutorial's printed table when the explorer has loaded.
// Some local viewers prevent access to the embedded document.
document.addEventListener("DOMContentLoaded", () => {
  const frame = document.querySelector("iframe.paper-demo");
  if (!frame) return;
  let observer;
  function fitFigure() {
    if (observer) observer.disconnect();
    const content = frame.contentDocument?.querySelector("main");
    if (frame.classList.contains("tutorial-demo")) {
      const selector = content?.querySelector("#rho");
      const ready = !!selector && content.classList.contains("ready");
      frame.hidden = !ready;
      const fallback = document.querySelector(".tutorial-static");
      if (fallback) fallback.hidden = ready;
    }
    if (!content || frame.hidden || !window.ResizeObserver) return;
    observer = new ResizeObserver(() => {
      frame.style.height = Math.ceil(content.getBoundingClientRect().height) + "px";
    });
    observer.observe(content);
  }
  frame.addEventListener("load", fitFigure);
  fitFigure();
});

// Read the vignette's own results. If scripts are disabled, the complete
// tables remain available just as they are in the installed R guides.
document.addEventListener("DOMContentLoaded", () => {
  function comparison(root, settings, selectRows, fields, summarize, label) {
    const source = root?.querySelector("table");
    if (!source?.tHead || !source.tBodies.length) return;
    const rows = Array.from(source.tBodies[0].rows, row =>
      Array.from(row.cells, cell => cell.textContent.trim()));
    const titles = fields.map(i => source.tHead.rows[0].cells[i].textContent.trim());
    const panel = document.createElement("div");
    panel.className = "itr-benchmark";
    const controls = document.createElement("div");
    controls.className = "itr-options";
    const table = document.createElement("table");
    table.setAttribute("aria-label", label);
    const summary = document.createElement("p");
    summary.setAttribute("role", "status");
    panel.append(controls, table, summary);

    const inputs = settings.map(([id, name, options, initial]) => {
      const field = document.createElement("label");
      field.textContent = name;
      const input = document.createElement("select");
      input.id = field.htmlFor = id;
      for (const [value, text] of options) input.add(new Option(text, value));
      input.value = initial;
      field.append(input);
      controls.append(field);
      return input;
    });
    // Transpose compact tables on phones so values remain side by side.
    const small = window.matchMedia("(max-width: 575px)");
    function draw() {
      const choices = inputs.map(input => input.value);
      const subset = rows.filter(row => selectRows(row, choices));
      if (!subset.length) return false;
      const data = [titles, ...subset.map(row => fields.map(i => row[i]))];
      const display = small.matches ? titles.map((_, i) => data.map(r => r[i])) : data;
      table.replaceChildren();
      const header = table.createTHead(), body = table.createTBody();
      display.forEach((row, i) => {
        const tr = (i === 0 ? header : body).insertRow();
        row.forEach((text, j) => {
          const cell = document.createElement(i && j ? "td" : "th");
          if (!i || !j) cell.scope = i === 0 ? "col" : "row";
          cell.textContent = small.matches && !i && !j ? "Measure" : text;
          tr.append(cell);
        });
      });
      summary.textContent = summarize(subset, choices);
      return true;
    }
    if (!draw()) return;
    inputs.forEach(input => input.addEventListener("change", draw));
    small.addEventListener("change", draw);
    (source.closest(".wide-results") || source).hidden = true;
    root.prepend(panel);
  }

  const levels = ["0.4", "0.5", "0.6", "0.7", "0.8", "0.9", "1.0"];
  comparison(document.querySelector(".gao-results"),
    [["gao-rho", "Similarity of treatment effects (ρ)", levels.map(s => [s, s]), "0.9"]],
    (r, [rho]) => r[0] === rho, [1, 2, 3, 4, 5],
    (rows, [rho]) => "At ρ = " + rho + ", value RMSE was " +
      rows.find(r => r[1] === "FITR-IntL")[6] + " with FITR-IntL than with SepL.",
    "Primary outcome and agreement with the secondary rule");

  const mixes = [
    "Each of the four subgroups makes up 25% of the population.",
    "Groups 1 and 2 each make up 20% of the population. Groups 3 and 4 each make up 30%.",
    "Half the patients come from group 1 and half from group 3. Both groups have larger average treatment effects.",
    "Half the patients come from group 2 and half from group 4. Both groups have smaller average treatment effects."
  ];
  comparison(document.querySelector(".qiu-results"),
    [["qiu-panel", "Covariates in the target trial", [["4", "4 covariates"], ["6", "6 covariates"]], "4"],
     ["qiu-population", "Test population", mixes.map((_, i) => [String(i + 1), "Population " + (i + 1)]), "1"]],
    (r, [panel, pop]) => r[0] === panel && r[1] === pop, [2, 3, 4, 5],
    (_, [, pop]) => mixes[Number(pop) - 1],
    "Treatment rules for the target trial");
});
