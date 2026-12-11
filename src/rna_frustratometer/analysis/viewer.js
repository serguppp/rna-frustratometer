function installDiagramNavigation(svg, resetZoom, fullWidth, fullHeight) {
  let zoom = 1;
  let viewX = 0;
  let viewY = 0;

  function updateViewBox() {
    svg.setAttribute(
      "viewBox",
      [viewX, viewY, fullWidth / zoom, fullHeight / zoom].join(" "),
    );
    resetZoom.disabled = zoom === 1 && viewX === 0 && viewY === 0;
  }

  function changeZoom(
    factor,
    x = viewX + fullWidth / (2 * zoom),
    y = viewY + fullHeight / (2 * zoom),
  ) {
    const next = Math.max(0.25, Math.min(12, zoom * factor));
    const ratio = zoom / next;
    viewX = x - (x - viewX) * ratio;
    viewY = y - (y - viewY) * ratio;
    zoom = next;
    updateViewBox();
  }

  resetZoom.addEventListener("click", () => {
    zoom = 1;
    viewX = viewY = 0;
    updateViewBox();
  });
  svg.addEventListener(
    "wheel",
    (event) => {
      const transform = svg.getScreenCTM();
      if (!transform || !event.deltaY) return;
      event.preventDefault();
      const point = new DOMPoint(event.clientX, event.clientY).matrixTransform(
        transform.inverse(),
      );
      changeZoom(event.deltaY < 0 ? 1.2 : 1 / 1.2, point.x, point.y);
    },
    { passive: false },
  );
  svg.addEventListener("keydown", (event) => {
    const steps = {
      ArrowLeft: [-1, 0],
      ArrowRight: [1, 0],
      ArrowUp: [0, -1],
      ArrowDown: [0, 1],
    };
    if (Object.hasOwn(steps, event.key)) {
      const [dx, dy] = steps[event.key];
      viewX += (dx * fullWidth) / (10 * zoom);
      viewY += (dy * fullHeight) / (10 * zoom);
      updateViewBox();
    } else if (event.key === "+" || event.key === "=" || event.key === "-") {
      changeZoom(event.key === "-" ? 1 / 1.2 : 1.2);
    } else {
      return;
    }
    event.preventDefault();
  });
  let drag;
  let suppressClick = false;
  svg.addEventListener("pointerdown", (event) => {
    suppressClick = false;
    if (event.button !== 0 || drag) return;
    const matrix = svg.getScreenCTM();
    if (!matrix) return;
    drag = {
      id: event.pointerId,
      x: event.clientX,
      y: event.clientY,
      viewX,
      viewY,
      inverse: matrix.inverse(),
      moved: false,
    };
  });
  svg.addEventListener("pointermove", (event) => {
    if (drag?.id !== event.pointerId) return;
    const dx = event.clientX - drag.x;
    const dy = event.clientY - drag.y;
    if (!drag.moved && Math.hypot(dx, dy) < 4) return;
    if (!drag.moved) {
      svg.setPointerCapture(event.pointerId);
      svg.classList.add("is-panning");
    }
    drag.moved = true;
    const shiftX = drag.inverse.a * dx + drag.inverse.c * dy;
    const shiftY = drag.inverse.b * dx + drag.inverse.d * dy;
    viewX = drag.viewX - shiftX;
    viewY = drag.viewY - shiftY;
    updateViewBox();
  });
  function stopDrag(event) {
    if (drag?.id !== event.pointerId) return;
    suppressClick = drag.moved;
    drag = undefined;
    svg.classList.remove("is-panning");
  }
  svg.addEventListener("pointerup", stopDrag);
  svg.addEventListener("pointercancel", stopDrag);
  svg.addEventListener("lostpointercapture", stopDrag);
  svg.addEventListener("pointerleave", (event) => {
    if (!drag?.moved) stopDrag(event);
  });
  svg.addEventListener(
    "click",
    (event) => {
      if (suppressClick) event.stopPropagation();
      suppressClick = false;
    },
    true,
  );
  updateViewBox();
}

function mountView(container, settings, panelLabel, data, previous) {
  container.replaceChildren(
    document.getElementById("result-view").content.cloneNode(true),
  );
  settings.replaceChildren(
    container.querySelector(".view-controls"),
    container.querySelector('[data-role="legend"]'),
  );
  const find = (name) => {
    const selector = `[data-role="${name}"]`;
    return (
      container.querySelector(selector) ?? settings.querySelector(selector)
    );
  };
  const { nodes, pairs } = data;
  const basePairs = new Set(pairs.map(([i, j]) => contactKey(i, j)));
  const contacts = data.contacts.map((contact) => {
    const annotated = interactionLabel(contact.interaction);
    const interaction =
      annotated ||
      (basePairs.has(contactKey(contact.i, contact.j))
        ? "Base pair (DBN)"
        : "");
    return { ...contact, interaction };
  });
  const hasInteractionAnnotations = data.contacts.some((contact) =>
    interactionLabel(contact.interaction),
  );

  const classes = {
    low: {
      color: "#a61b29",
      label: "Low score",
      opacity: 0.95,
    },
    neutral: {
      color: "#b5bfc7",
      label: "Between thresholds",
      opacity: 0.28,
    },
    high: {
      color: "#13703b",
      label: "High score",
      opacity: 0.95,
    },
    undefined: {
      color: "#727782",
      label: "Missing scores",
      opacity: 0.85,
    },
  };

  const metric = find("metric");
  const metricNames = { f: "Fmut", g: "Gmut" };
  const fixed = [-1, 1];
  const saved = [data.low, data.high];
  const hasSavedPreset = data.low !== -1 || data.high !== 1;
  const modes = { f: hasSavedPreset ? "saved" : "fixed", g: "continuous" };
  if (!previous && compare.checked) modes.f = "continuous";
  const customThresholds = previous?.preferences.customThresholds ?? {
    f: [...saved],
    g: [...fixed],
  };
  if (previous) {
    Object.assign(modes, previous.preferences.modes);
    if (modes.f === "saved" && !hasSavedPreset) modes.f = "fixed";
  }
  let anchors = [];
  let colors = [];
  const thresholdMode = find("threshold-mode");
  const lowInput = find("low-threshold");
  const highInput = find("high-threshold");
  const cutoffInput = find("distance-cutoff");
  const status = find("filter-status");
  const picked = find("picked");
  let selectedContact;

  const distance = (contact) => {
    const [x, y, z] = nodes[contact.i].xyz;
    const [xx, yy, zz] = nodes[contact.j].xyz;
    return Math.hypot(x - xx, y - yy, z - zz);
  };
  let maxDistance = 0;
  for (const contact of contacts) {
    contact.distance = distance(contact);
    maxDistance = Math.max(maxDistance, contact.distance);
  }
  const scoringCutoff = Number.isFinite(data.scoringCutoff)
    ? data.scoringCutoff
    : Math.ceil(maxDistance * 1000) / 1000;
  cutoffInput.max = scoringCutoff;
  cutoffInput.value = Math.min(
    previous?.preferences.cutoff ?? scoringCutoff,
    scoringCutoff,
  );
  const savedOption = thresholdMode.querySelector('[value="saved"]');
  savedOption.textContent = `Saved Fmut thresholds (${data.low}, ${data.high})`;
  if (!contacts.some((c) => Number.isFinite(c.g))) {
    metric.options[1].disabled = true;
    metric.options[1].textContent += " (no scores available)";
  }

  function mixColors(start, end, amount) {
    let color = "#";

    for (const offset of [1, 3, 5]) {
      const a = parseInt(start.slice(offset, offset + 2), 16);
      const b = parseInt(end.slice(offset, offset + 2), 16);
      const channel = Math.round(a + (b - a) * amount);
      color += channel.toString(16).padStart(2, "0");
    }

    return color;
  }

  function gradientColor(value) {
    const right = anchors.findIndex((anchor) => anchor >= value);
    if (right <= 0) {
      return (
        (right === -1 ? colors.at(-1) : colors[0]) ?? classes.undefined.color
      );
    }
    const left = right - 1;
    const fraction = (value - anchors[left]) / (anchors[right] - anchors[left]);
    return mixColors(colors[left], colors[right], fraction);
  }

  function contactStyle(contact) {
    if (
      (showSpheres() || thresholdMode.value === "continuous") &&
      Number.isFinite(contact[metric.value])
    ) {
      return {
        color: gradientColor(contact[metric.value]),
        opacity: 0.95,
        width: 1.7,
        radius: 0.12,
      };
    }

    const { color, opacity } = classes[contact.group];
    const neutral = contact.group === "neutral";

    return {
      color,
      opacity,
      width: neutral ? 1 : 1.7,
      radius: neutral ? 0.065 : 0.12,
    };
  }

  const formatThreshold = (value) => Number(value.toPrecision(6));
  const scale = find("scale");
  function updateGradient() {
    const bar = find("scale-bar");
    const ticks = find("scale-ticks");
    ticks.replaceChildren();
    const key = metric.value;
    anchors = gradientAnchors[key];
    colors = anchors.map((_, i) =>
      anchors.length === 1
        ? palette[2]
        : palette[
            Math.round((i * (palette.length - 1)) / (anchors.length - 1))
          ],
    );
    const label = metricNames[key];
    const title = find("scale-title");
    title.textContent = anchors.length ? label : `${label} · No scores`;
    title.title = "Reference scale for this metric";
    bar.style.background =
      colors.length > 1
        ? `linear-gradient(to top, ${colors.join(", ")})`
        : (colors[0] ?? classes.undefined.color);
    for (const value of anchors) {
      const tick = document.createElement("span");
      tick.textContent = Number(value.toPrecision(4));
      ticks.append(tick);
    }
  }

  find("heading").textContent = `${panelLabel} · ${data.title}`;
  let mol = find("mol");
  if (previous?.viewer) {
    mol.replaceWith(previous.mol);
    mol = previous.mol;
  }
  const svg = find("diagram");
  const legend = find("legend");
  const byGroup = new Map(Object.keys(classes).map((key) => [key, []]));
  byGroup.set("continuous", []);
  const layers = {};
  const enabled = {};
  const contactEdges = [];
  const matrix = find("contact-matrix");
  const profile = find("local-profile");
  const profileRule = find("profile-rule");
  const plotGroups = ["low", "neutral", "high"];
  const plotLabels = {
    low: "Low score",
    neutral: "Between thresholds",
    high: "High score",
  };
  let plotSettings;
  const countLabels = {};

  function element(parent, name, attrs = {}) {
    const item = document.createElementNS("http://www.w3.org/2000/svg", name);
    for (const [key, value] of Object.entries(attrs)) {
      item.setAttribute(key, value);
    }
    parent.append(item);
    return item;
  }

  function drawContactMatrix(visible, cutoff) {
    if (!showSpheres() && thresholdMode.value !== "continuous") {
      visible = visible.filter((contact) => enabled[contact.group]);
    }
    find("matrix-scope").textContent =
      `${visible.length} ${directOnly.checked ? "annotated " : ""}contacts · cutoff ${cutoff} Å`;
    matrix.replaceChildren();
    const margin = 52;
    const size = 300;
    const cell = size / Math.max(nodes.length, 1);
    matrix.setAttribute("viewBox", "0 0 380 382");
    element(matrix, "rect", {
      x: margin,
      y: 12,
      width: size,
      height: size,
      fill: "#f6f8fa",
      stroke: "#d5dee5",
    });
    for (const contact of visible) {
      for (const [i, j] of [
        [contact.i, contact.j],
        [contact.j, contact.i],
      ]) {
        const rect = element(matrix, "rect", {
          x: margin + i * cell,
          y: 12 + j * cell,
          width: cell,
          height: cell,
          fill: contactStyle(contact).color,
          class: "contact-cell",
        });
        element(rect, "title").textContent = describe(contact);
        rect.addEventListener("click", () => selectContact(contact));
      }
    }
    for (const i of axisPositions()) {
      const label = nodes[i].id.join(":");
      element(matrix, "text", {
        x: margin + i * cell + cell / 2,
        y: 328,
        "text-anchor": "middle",
      }).textContent = label;
      element(matrix, "text", {
        x: margin - 5,
        y: 16 + (i + 0.5) * cell,
        "text-anchor": "end",
      }).textContent = label;
    }
    element(matrix, "text", {
      x: 202,
      y: 351,
      "text-anchor": "middle",
    }).textContent = "Nucleotide";
  }

  function axisPositions() {
    if (!nodes.length) return [];
    return [
      ...new Set(
        [0, 0.25, 0.5, 0.75, 1].map((f) => Math.round((nodes.length - 1) * f)),
      ),
    ];
  }

  function drawLocalProfile({ visible, continuous, low, high, percentile }) {
    const measure = metricNames[metric.value];
    const scores = visible.filter((contact) =>
      Number.isFinite(contact[metric.value]),
    );
    if (continuous && metric.value === "g") {
      const sorted = scores.map((contact) => contact.g).sort((a, b) => a - b);
      low = quantile(sorted, 0.1);
      high = quantile(sorted, 0.9);
      percentile = true;
    } else if (continuous) {
      low = -1;
      high = 1;
    }
    profileRule.textContent =
      low === undefined
        ? `No ${measure} scores within this cutoff.`
        : `${measure} · ${percentile ? "Percentile thresholds" : "Thresholds"} ${formatThreshold(low)} and ${formatThreshold(high)}${continuous && percentile ? " (10/90)" : ""}`;

    const scoredMidpoints = scores.map((contact) => ({
      midpoint: nodes[contact.i].xyz.map(
        (value, k) => (value + nodes[contact.j].xyz[k]) / 2,
      ),
      group: classifyScore(contact[metric.value], low, high, percentile),
    }));
    const fractions = nodes.map(({ xyz }) => {
      const counts = { low: 0, neutral: 0, high: 0 };
      let total = 0;
      for (const { midpoint, group } of scoredMidpoints) {
        const dx = midpoint[0] - xyz[0];
        const dy = midpoint[1] - xyz[1];
        const dz = midpoint[2] - xyz[2];
        if (dx * dx + dy * dy + dz * dz > 25) continue;
        counts[group]++;
        total++;
      }
      return { counts, total };
    });

    profile.replaceChildren();
    profile.setAttribute("viewBox", "0 0 380 193");
    const left = 44,
      right = 354,
      top = 14,
      bottom = 134;
    const x = (i) =>
      left + (i * (right - left)) / Math.max(nodes.length - 1, 1);
    const y = (fraction) => bottom - fraction * (bottom - top);
    for (const fraction of [0, 0.5, 1]) {
      const position = y(fraction);
      element(profile, "line", {
        x1: left,
        x2: right,
        y1: position,
        y2: position,
        stroke: "#d5dee5",
      });
      element(profile, "text", {
        x: left - 6,
        y: position + 4,
        "text-anchor": "end",
      }).textContent = `${fraction * 100}%`;
    }
    for (const i of axisPositions()) {
      element(profile, "text", {
        x: x(i),
        y: 151,
        "text-anchor": "middle",
      }).textContent = nodes[i].id.join(":");
    }
    for (const [seriesIndex, group] of plotGroups.entries()) {
      const color = group === "neutral" ? "#687685" : classes[group].color;
      let path = "";
      let previous;
      for (const [i, { counts, total }] of fractions.entries()) {
        if (!total) {
          previous = undefined;
          continue;
        }
        const connect =
          previous === i - 1 && nodes[i].id[0] === nodes[previous].id[0];
        const fraction = counts[group] / total;
        path += `${connect ? "L" : "M"}${x(i)} ${y(fraction)} `;
        previous = i;
      }
      element(profile, "path", {
        d: path,
        fill: "none",
        stroke: color,
        "stroke-width": 1.6,
      });
      for (const [i, { counts, total }] of fractions.entries()) {
        if (!total) continue;
        const point = element(profile, "circle", {
          cx: x(i),
          cy: y(counts[group] / total),
          r: 2,
          fill: color,
        });
        element(point, "title").textContent =
          `${nodes[i].id.join(":")} · ${plotLabels[group]}: ${counts[group]}/${total}`;
      }
      const keyX = left + seriesIndex * 102;
      element(profile, "rect", {
        x: keyX,
        y: 166,
        width: 9,
        height: 9,
        fill: color,
      });
      element(profile, "text", { x: keyX + 13, y: 175 }).textContent =
        plotLabels[group];
    }
  }

  function updateAnalysisPlots() {
    drawContactMatrix(plotSettings.visible, plotSettings.cutoff);
    drawLocalProfile(plotSettings);
  }

  function line(parent, i, j, attrs) {
    const [x1, y1] = nodes[i].xy;
    const [x2, y2] = nodes[j].xy;
    return element(parent, "line", { x1, y1, x2, y2, ...attrs });
  }

  function contactPair({ i, j }) {
    const residueLabel = ({ id, base }) => id.join(":") + " " + base;
    return `${residueLabel(nodes[i])} ↔ ${residueLabel(nodes[j])}`;
  }

  function describe({ i, j, f, g, distance }) {
    return (
      contactPair({ i, j }) +
      " · Fmut = " +
      (f?.toFixed(4) ?? "—") +
      " · Gmut = " +
      (g?.toFixed(4) ?? "—") +
      " · " +
      distance.toFixed(2) +
      " Å"
    );
  }

  function selectContact(contact) {
    selectedContact = contact;
    updateContactDetails();
    updateResidueContactPicker();
    updateContactHighlight();
  }

  function updateContactDetails() {
    find("contact-pair").textContent = selectedContact
      ? contactPair(selectedContact)
      : showSpheres()
        ? "Select a contact from the nucleotide’s list or the contact matrix."
        : "Click a contact in 2D or 3D.";
    find("contact-f").textContent = selectedContact?.f?.toFixed(4) ?? "—";
    find("contact-g").textContent = selectedContact?.g?.toFixed(4) ?? "—";
    find("contact-distance").textContent = selectedContact
      ? `${selectedContact.distance.toFixed(2)} Å`
      : "—";
    find("clear-contact").disabled = !selectedContact;
    const details = find("contact-interaction");
    details.hidden = !selectedContact;
    details.textContent =
      selectedContact?.interaction || "No interaction annotation";
  }
  find("clear-contact").addEventListener("click", clearSelectedContact);

  const [width, height] = nodes.reduce(
    ([maxX, maxY], { xy: [x, y] }) => [Math.max(maxX, x), Math.max(maxY, y)],
    [0, 0],
  );
  const fullWidth = width + 16;
  const fullHeight = height + 16;
  installDiagramNavigation(svg, find("zoom-reset"), fullWidth, fullHeight);

  for (let i = 1; i < nodes.length; i++) {
    if (nodes[i - 1].id[0] === nodes[i].id[0]) {
      line(svg, i - 1, i, { stroke: "#a9b5bf", "stroke-width": 0.9 });
    }
  }

  for (const [i, j] of pairs) {
    line(svg, i, j, { stroke: "#a9b5bf", "stroke-dasharray": "2 2" });
  }

  for (const key of ["neutral", "low", "high", "continuous", "undefined"]) {
    layers[key] = element(svg, "g");
  }
  const hiddenEdges = element(svg, "g", { display: "none" });
  for (const contact of contacts) {
    const edge = line(hiddenEdges, contact.i, contact.j, {
      class: "contact",
    });
    element(edge, "title").textContent = describe(contact);
    edge.addEventListener("click", () => selectContact(contact));
    contactEdges.push({ edge, contact });
  }
  const selectedLine = element(svg, "line", {
    visibility: "hidden",
    "pointer-events": "none",
    stroke: highlightColor,
    "stroke-width": 3.8,
    "stroke-linecap": "round",
    "data-role": "selected-contact",
  });

  let residueScores = [];
  let selectedResidue;
  function describeResidue(index) {
    const node = nodes[index];
    const { mean, count } = residueScores[index];
    const label = node.id.join(":") + " " + node.base;
    return count
      ? `${label} · Mean ${metricNames[metric.value]} = ${formatThreshold(mean)} (${count} contacts)`
      : `${label} · No scored contacts within the cutoff`;
  }
  function selectResidue(index) {
    selectedResidue = index;
    picked.textContent = describeResidue(index);
    updateResidueContactPicker();
  }
  const residueContact = find("residue-contact");
  let residueContacts = [];
  function updateResidueContactPicker() {
    residueContacts =
      showSpheres() && selectedResidue !== undefined
        ? contacts.filter(
            (contact) =>
              contact.inRange &&
              (contact.i === selectedResidue || contact.j === selectedResidue),
          )
        : [];
    const prompt =
      selectedResidue === undefined
        ? "Click a nucleotide first"
        : residueContacts.length
          ? "Select a contact"
          : "No visible contacts";
    residueContact.replaceChildren(
      new Option(prompt, ""),
      ...residueContacts.map((contact, index) => {
        const label = contactPair(contact);
        return new Option(
          contact.interaction ? `${label} · ${contact.interaction}` : label,
          String(index),
        );
      }),
    );
    residueContact.disabled = !residueContacts.length;
    const index = residueContacts.indexOf(selectedContact);
    residueContact.value = index < 0 ? "" : String(index);
  }
  residueContact.addEventListener("change", () => {
    if (residueContact.value !== "")
      selectContact(residueContacts[Number(residueContact.value)]);
  });
  const circles = nodes.map((node, index) => {
    const [x, y] = node.xy;
    const circle = element(svg, "circle", {
      cx: x,
      cy: y,
      r: 4.7,
      fill: "white",
      stroke: "#93a5b4",
    });
    element(circle, "title").textContent = node.id.join(":") + " " + node.base;
    element(svg, "text", { x, y }).textContent = node.base;
    circle.addEventListener("click", () => {
      if (showSpheres()) selectResidue(index);
    });
    return circle;
  });

  function update2DColors() {
    circles.forEach((circle, index) => {
      const score = residueScores[index];
      const colored = showSpheres() && score.count > 0;
      circle.setAttribute(
        "fill",
        colored ? gradientColor(score.mean) : "white",
      );
      circle.setAttribute("fill-opacity", colored ? 0.72 : 1);
      circle.style.cursor = showSpheres() ? "pointer" : "";
      circle.firstElementChild.textContent = showSpheres()
        ? describeResidue(index)
        : nodes[index].id.join(":") + " " + nodes[index].base;
    });
    for (const { edge, contact } of contactEdges) {
      if (!contact.inRange) continue;
      const { color, opacity, width } = contactStyle(contact);
      edge.setAttribute("stroke", color);
      edge.setAttribute("stroke-opacity", opacity);
      edge.setAttribute("stroke-width", width);
    }
  }

  function markSelectedNucleotides() {
    circles.forEach((circle, index) => {
      const marked = showSpheres() && isSelectedEndpoint(index);
      circle.setAttribute("stroke", marked ? highlightColor : "#93a5b4");
      circle.setAttribute("stroke-width", marked ? "2" : "1");
    });
  }

  function isSelectedEndpoint(index) {
    return selectedContact?.i === index || selectedContact?.j === index;
  }

  let viewer;
  let homeView;
  let selectedShape;
  const reset3D = find("reset-3d");
  reset3D.addEventListener("click", () => {
    if (!viewer || !homeView) return;
    viewer.setView([...homeView]);
    viewer.render();
  });

  function selectedEndpoints() {
    if (!selectedContact) return;
    return [nodes[selectedContact.i].xyz, nodes[selectedContact.j].xyz];
  }

  function updateContactHighlight() {
    selectedLine.setAttribute(
      "visibility",
      selectedContact ? "visible" : "hidden",
    );
    if (selectedContact) {
      const [a, b] = [nodes[selectedContact.i].xy, nodes[selectedContact.j].xy];
      for (const [name, value] of Object.entries({
        x1: a[0],
        y1: a[1],
        x2: b[0],
        y2: b[1],
      })) {
        selectedLine.setAttribute(name, value);
      }
    }
    markSelectedNucleotides();
    if (showSpheres()) {
      render3D();
    } else if (viewer) {
      if (selectedShape) viewer.removeShape(selectedShape);
      const endpoints = selectedEndpoints();
      selectedShape = endpoints
        ? addContactHighlight(viewer, endpoints)
        : undefined;
      viewer.render();
    }
    updateOverlayHighlights();
  }

  function styleStructure() {
    const stick = showSpheres()
      ? { radius: 0.07, color: "#bfc9d3" }
      : { radius: 0.1, color: "#a5b2bf" };
    viewer?.setStyle({}, { stick });
  }

  function render3D() {
    if (!viewer) return;

    viewer.removeAllShapes();
    selectedShape = undefined;
    const point = ([x, y, z]) => ({ x, y, z });
    if (showSpheres()) {
      residueScores.forEach(({ mean, count }, index) => {
        if (!count && !isSelectedEndpoint(index)) return;
        viewer.addSphere({
          center: point(nodes[index].xyz),
          radius: 2.6,
          color: count ? gradientColor(mean) : classes.undefined.color,
          opacity: isSelectedEndpoint(index) ? 0.28 : 0.8,
          clickable: true,
          callback: () => selectResidue(index),
        });
      });
      const endpoints = selectedEndpoints();
      if (endpoints) selectedShape = addContactHighlight(viewer, endpoints);
      viewer.render();
      return;
    }

    for (const [key, group] of byGroup) {
      if (thresholdMode.value !== "continuous" && !enabled[key]) continue;

      for (const contact of group) {
        const { color, opacity, radius } = contactStyle(contact);
        viewer.addCylinder({
          start: point(nodes[contact.i].xyz),
          end: point(nodes[contact.j].xyz),
          radius,
          color,
          opacity,
          clickable: true,
          callback: () => selectContact(contact),
        });
      }
    }

    const endpoints = selectedEndpoints();
    if (endpoints) selectedShape = addContactHighlight(viewer, endpoints);
    viewer.render();
  }

  for (const [key, { color }] of Object.entries(classes)) {
    const item = document.createElement("label");
    const checkbox = document.createElement("input");
    checkbox.type = "checkbox";
    checkbox.checked = true;
    enabled[key] = true;

    checkbox.addEventListener("change", () => {
      enabled[key] = checkbox.checked;
      layers[key].style.display = checkbox.checked ? "" : "none";
      if (!checkbox.checked && selectedContact?.group === key)
        clearSelectedContact();
      if (plotSettings) {
        drawContactMatrix(plotSettings.visible, plotSettings.cutoff);
      }
      render3D();
    });

    item.style.color = color;
    countLabels[key] = document.createTextNode("");
    item.append(checkbox, countLabels[key]);
    legend.append(item);
  }

  function updateFilters() {
    const cutoff = cutoffInput.valueAsNumber;
    if (!cutoffInput.validity.valid) {
      status.textContent = `Cutoff must be between 0 and ${scoringCutoff} Å.`;
      return;
    }
    const spheres = showSpheres();
    const mode = spheres ? "continuous" : thresholdMode.value;
    const continuous = mode === "continuous";
    const percentile = ["5", "10", "15", "20"].includes(mode);
    let low = lowInput.valueAsNumber;
    let high = highInput.valueAsNumber;
    if (
      !continuous &&
      !percentile &&
      (!Number.isFinite(low) || !Number.isFinite(high) || low >= high)
    ) {
      status.textContent = "Enter two thresholds with the lower value first.";
      return;
    }

    const visible = contacts.filter(
      (contact) =>
        contact.distance <= cutoff + 1e-9 &&
        (!directOnly.checked || contact.interaction),
    );
    const visibleContacts = new Set(visible);
    const label = metricNames[metric.value];
    residueScores = nodes.map(() => ({ mean: 0, count: 0 }));
    if (spheres) {
      for (const contact of visible) {
        const score = contact[metric.value];
        if (!Number.isFinite(score)) continue;
        for (const index of [contact.i, contact.j]) {
          const stat = residueScores[index];
          stat.mean += (score - stat.mean) / ++stat.count;
        }
      }
    }
    const visibleRange = find("visible-range");
    visibleRange.hidden = !continuous;
    if (continuous) {
      updateGradient();
      let min = Infinity;
      let max = -Infinity;
      const values = spheres
        ? residueScores
            .filter((score) => score.count)
            .map((score) => score.mean)
        : visible.map((contact) => contact[metric.value]);
      for (const value of values) {
        if (!Number.isFinite(value)) continue;
        min = Math.min(min, value);
        max = Math.max(max, value);
      }
      visibleRange.textContent =
        min <= max
          ? `${spheres ? "Mean " : ""}${label}: ${formatThreshold(min)} to ${formatThreshold(max)}`
          : `No ${label} scores`;
    } else if (percentile) {
      const sorted = visible
        .map((c) => c[metric.value])
        .filter(Number.isFinite)
        .sort((a, b) => a - b);
      const tail = Number(mode) / 100;
      low = quantile(sorted, tail);
      high = quantile(sorted, 1 - tail);
      lowInput.value = low === undefined ? "" : formatThreshold(low);
      highInput.value = high === undefined ? "" : formatThreshold(high);
    }
    for (const key of Object.keys(classes)) {
      layers[key].style.display =
        !spheres && (continuous || enabled[key]) ? "" : "none";
    }
    layers.continuous.style.display = spheres ? "none" : "";
    for (const group of byGroup.values()) group.length = 0;
    for (const { edge, contact } of contactEdges) {
      contact.inRange = visibleContacts.has(contact);
      if (!contact.inRange) {
        hiddenEdges.append(edge);
        continue;
      }
      const score = contact[metric.value];
      const group =
        continuous && Number.isFinite(score)
          ? "continuous"
          : classifyScore(score, low, high, percentile);
      contact.group = group;
      byGroup.get(group).push(contact);
      layers[group].append(edge);
    }

    for (const [key, { label }] of Object.entries(classes)) {
      const operator =
        key === "low" ? (percentile ? "<" : "≤") : percentile ? ">" : "≥";
      const boundary = key === "low" ? low : high;
      const rule =
        ["low", "high"].includes(key) && boundary !== undefined
          ? ` ${operator} ${formatThreshold(boundary)}`
          : "";
      countLabels[key].textContent =
        ` ${label}${rule} (${byGroup.get(key).length})`;
    }

    if (
      selectedContact &&
      (!selectedContact.inRange ||
        (!continuous && !enabled[selectedContact.group]))
    ) {
      clearSelectedContact();
    }
    if (selectedResidue !== undefined)
      picked.textContent = describeResidue(selectedResidue);
    updateResidueContactPicker();
    const scope =
      directOnly.checked && !hasInteractionAnnotations
        ? " · DBN base pairs only"
        : "";
    const missing = byGroup.get("undefined").length;
    status.textContent = `${visible.length}/${contacts.length} contacts${scope}${missing ? ` · ${missing} unscored` : ""}`;
    plotSettings = { visible, cutoff, continuous, low, high, percentile };
    updateAnalysisPlots();
    update2DColors();
    markSelectedNucleotides();
    render3D();
  }

  function changeThresholdMode() {
    const mode = thresholdMode.value;
    modes[metric.value] = mode;
    const continuous = showSpheres() || mode === "continuous";
    thresholdMode.disabled = showSpheres();
    legend.hidden = continuous;
    scale.hidden = !continuous;
    find("low-label").hidden = continuous;
    find("high-label").hidden = continuous;
    lowInput.readOnly = highInput.readOnly = mode !== "custom";
    if (mode === "custom" || mode === "saved" || mode === "fixed") {
      [lowInput.value, highInput.value] =
        mode === "custom"
          ? customThresholds[metric.value]
          : mode === "saved"
            ? saved
            : fixed;
    }
    updateFilters();
  }

  function clearSelectedContact() {
    if (!selectedContact) return;
    selectedContact = undefined;
    updateContactDetails();
    updateResidueContactPicker();
    updateContactHighlight();
  }

  function changeMetric() {
    savedOption.hidden = savedOption.disabled =
      metric.value !== "f" || !hasSavedPreset;
    thresholdMode.value = modes[metric.value];
    changeThresholdMode();
  }
  metric.addEventListener("change", changeMetric);
  thresholdMode.addEventListener("change", changeThresholdMode);
  cutoffInput.addEventListener("input", updateFilters);
  for (const input of [lowInput, highInput]) {
    input.addEventListener("input", () => {
      if (
        lowInput.validity.valid &&
        highInput.validity.valid &&
        lowInput.valueAsNumber < highInput.valueAsNumber
      ) {
        customThresholds[metric.value] = [lowInput.value, highInput.value];
      }
      updateFilters();
    });
  }
  if (previous?.preferences.metric === "g" && !metric.options[1].disabled)
    metric.value = "g";
  updateSelectionDisplay();
  changeMetric();

  try {
    viewer =
      previous?.viewer ??
      $3Dmol.createViewer(mol, { backgroundColor: "white" });
    if (previous?.homeView) viewer.setView([...previous.homeView]);
    viewer.removeAllModels();
    viewer.removeAllShapes();
    viewer.resize();
    viewer.addModel(data.cif, "cif");
    styleStructure();
    viewer.zoomTo();
    homeView = [...viewer.getView()];
    reset3D.disabled = false;
    render3D();
  } catch (error) {
    viewer = undefined;
    reset3D.disabled = true;
    mol.textContent = "The 3D view requires WebGL and access to 3Dmol.js.";
    console.error(error);
  }
  function updateSelectionDisplay() {
    const spheres = showSpheres();
    find("residue-contact-picker").hidden = !spheres;
    updateContactDetails();
    picked.hidden = !spheres;
    picked.textContent = spheres
      ? "Click a nucleotide to see the mean score of its contacts within the cutoff."
      : "";
  }

  return {
    viewer,
    homeView,
    mol,
    scale,
    selectedEndpoints,
    updateFilters,
    get preferences() {
      return {
        metric: metric.value,
        cutoff: cutoffInput.validity.valid
          ? cutoffInput.valueAsNumber
          : scoringCutoff,
        modes: { ...modes },
        customThresholds: { ...customThresholds },
      };
    },
    get metric() {
      return metric.value;
    },
    get mode() {
      return showSpheres() ? "continuous" : thresholdMode.value;
    },
    changeDisplay() {
      selectedResidue = undefined;
      updateSelectionDisplay();
      styleStructure();
      changeThresholdMode();
    },
  };
}

function quantile(sorted, fraction) {
  if (!sorted.length) return undefined;
  const index = (sorted.length - 1) * fraction;
  const left = Math.floor(index);
  return (
    sorted[left] + (index - left) * (sorted[Math.ceil(index)] - sorted[left])
  );
}

function classifyScore(score, low, high, percentile) {
  if (!Number.isFinite(score)) return "undefined";
  if (percentile ? score < low : score <= low) return "low";
  if (percentile ? score > high : score >= high) return "high";
  return "neutral";
}

function scoreAnchors(scores) {
  const sorted = scores.filter(Number.isFinite).sort((a, b) => a - b);
  return sorted.length
    ? [...new Set([0, 0.25, 0.5, 0.75, 1].map((q) => quantile(sorted, q)))]
    : [];
}

function contactKey(i, j) {
  return `${Math.min(i, j)}:${Math.max(i, j)}`;
}

function interactionLabel(value) {
  if (typeof value !== "string" || !value.trim() || value === "unannotated")
    return "";
  const names = {
    WC: "Watson–Crick pair",
    wobble: "Wobble pair",
    stack: "Base stacking",
    noncanonical: "Noncanonical base pair",
    BPh: "Base–phosphate interaction",
  };
  return value
    .split("+")
    .map((part) => (Object.hasOwn(names, part) ? names[part] : part))
    .join(" + ");
}

const { datasets: reportDatasets, alignments } = JSON.parse(
  document.getElementById("data").textContent,
);
const bundled = reportDatasets.map((data, geometryIndex) => ({
  ...data,
  geometryIndex,
}));
const gradientAnchors = {};
for (const metric of ["f", "g"]) {
  gradientAnchors[metric] = scoreAnchors(
    bundled.flatMap(({ contacts }) =>
      contacts.map((contact) => contact[metric]),
    ),
  );
}
const datasets = [...bundled];
const panelTemplate = document.getElementById("result-panel");
const optionsTemplate = document.getElementById("result-options");
const options = document.getElementById("result-settings");
const panels = document.getElementById("panels");
const directOnly = document.getElementById("direct-only");
const compare = document.getElementById("compare");
const overlayToggle = document.getElementById("overlay-toggle");
const overlayControl = document.getElementById("overlay-control");
const overlayPanel = document.getElementById("overlay-panel");
const overlayKey = document.getElementById("overlay-key");
const overlayStatus = document.getElementById("overlay-status");
const overlayContainer = document.getElementById("overlay-view");
const overlayReset = document.getElementById("overlay-reset");
let overlayViewer;
let overlayHomeView;
overlayReset.addEventListener("click", () => {
  if (!overlayViewer || !overlayHomeView) return;
  overlayViewer.setView([...overlayHomeView]);
  overlayViewer.render();
});
let renderedPair;
let overlayFit;
let overlayHighlights = [];
const highlightColor = "#005fcc";

function transformPoint(point, { rotation, translation }) {
  return translation.map((offset, axis) =>
    point.reduce((sum, value, i) => sum + value * rotation[i][axis], offset),
  );
}

function transformModel(model, alignment) {
  for (const atom of model.selectedAtoms({})) {
    [atom.x, atom.y, atom.z] = transformPoint(
      [atom.x, atom.y, atom.z],
      alignment,
    );
  }
}

function addContactHighlight(viewer, [start, end]) {
  const point = ([x, y, z]) => ({ x, y, z });
  return viewer.addCylinder({
    start: point(start),
    end: point(end),
    color: highlightColor,
    radius: 0.28,
    opacity: 1,
  });
}

function updateOverlayHighlights() {
  if (!overlayViewer || overlayPanel.hidden || overlayContainer.hidden) return;
  for (const shape of overlayHighlights) overlayViewer.removeShape(shape);
  overlayHighlights = [];
  for (const panel of [left, right]) {
    let endpoints = panel.view?.selectedEndpoints();
    if (!endpoints) continue;
    if (
      overlayFit &&
      datasets[panel.select.value].geometryIndex === overlayFit.movingIndex
    ) {
      endpoints = endpoints.map((point) =>
        transformPoint(point, overlayFit.alignment),
      );
    }
    overlayHighlights.push(addContactHighlight(overlayViewer, endpoints));
  }
  overlayViewer.render();
}

function updateOverlay() {
  const enabled = compare.checked && overlayToggle.checked;
  overlayControl.hidden = !compare.checked;
  overlayPanel.hidden = !enabled;
  const a = datasets[left.select.value];
  const b = datasets[right.select.value];
  const lo = Math.min(a.geometryIndex, b.geometryIndex);
  const hi = Math.max(a.geometryIndex, b.geometryIndex);
  const alignment = alignments[`${lo}:${hi}`];
  const identical = lo === hi;
  const canOverlay = enabled && (identical || alignment);
  overlayKey.hidden = overlayContainer.hidden = !canOverlay;
  overlayReset.disabled = !canOverlay;
  for (const section of panels.querySelectorAll('[data-role="structure-3d"]')) {
    section.hidden = Boolean(canOverlay);
  }
  if (!enabled) return;
  if (!canOverlay) {
    overlayStatus.textContent =
      "Superposition requires matching sequences and chain lengths, with at least three non-collinear nucleotide anchors.";
    return;
  }
  overlayFit = identical ? undefined : { movingIndex: hi, alignment };
  overlayKey.querySelector('[data-structure="a"]').textContent =
    `A · ${a.title}`;
  overlayKey.querySelector('[data-structure="b"]').textContent =
    `B · ${b.title}`;
  overlayStatus.textContent = identical
    ? "Both results use the same structure."
    : `RMSD after fitting ${alignment.count} N1/N9 anchors: ${alignment.rmsd.toFixed(2)} Å`;
  try {
    overlayViewer ??= $3Dmol.createViewer(overlayContainer, {
      backgroundColor: "white",
    });
    const pairKey = `${a.geometryIndex}:${b.geometryIndex}`;
    if (renderedPair !== pairKey) {
      if (overlayHomeView) overlayViewer.setView([...overlayHomeView]);
      overlayViewer.removeAllModels();
      for (const [data, color] of [
        [a, "#17637a"],
        [b, "#943b6c"],
      ]) {
        const model = overlayViewer.addModel(data.cif, "cif");
        if (!identical && data.geometryIndex === hi)
          transformModel(model, alignment);
        model.setStyle({}, { stick: { radius: 0.13, color } });
      }
      overlayViewer.resize();
      overlayViewer.zoomTo();
      overlayHomeView = [...overlayViewer.getView()];
      renderedPair = pairKey;
    } else {
      overlayViewer.resize();
    }
    updateOverlayHighlights();
  } catch (error) {
    overlayStatus.textContent =
      "The 3D overlay requires WebGL and access to 3Dmol.js.";
    overlayReset.disabled = true;
    overlayKey.hidden = overlayContainer.hidden = true;
    for (const section of panels.querySelectorAll('[data-role="structure-3d"]'))
      section.hidden = false;
    console.error(error);
  }
}
const displayMode = document.getElementById("display-mode");
const showSpheres = () => displayMode.value === "residues";
const palette = ["#a61b29", "#ed7350", "#f8dc65", "#80bf65", "#13703b"];
const sharedScale = document.getElementById("shared-scale");

function updateSharedControls() {
  const a = left.view;
  const b = right.view;
  const sameGradient =
    compare.checked &&
    a.mode === "continuous" &&
    b.mode === "continuous" &&
    a.metric === b.metric;
  sharedScale.hidden = !sameGradient;
  if (sameGradient) {
    const scale = a.scale.cloneNode(true);
    scale.hidden = false;
    sharedScale.replaceChildren(scale);
  }
  a.scale.hidden = sameGradient || a.mode !== "continuous";
  if (b) b.scale.hidden = sameGradient || b.mode !== "continuous";
}

function createPanel(label) {
  const panel = panelTemplate.content.firstElementChild.cloneNode(true);
  const controls = optionsTemplate.content.firstElementChild.cloneNode(true);
  controls.querySelector("span").textContent = `Result ${label}`;
  const select = controls.querySelector("select");
  const settings = controls.querySelector("div");
  const container = panel.querySelector("div");
  let current;
  let activeIndex;
  const resize = new ResizeObserver(() => {
    if (!current?.viewer || !current.mol.clientWidth) return;
    current.viewer.resize();
    current.viewer.render();
  });
  function show() {
    const index = Number(select.value);
    if (index !== activeIndex) {
      resize.disconnect();
      const previous = current && {
        viewer: current.viewer,
        mol: current.mol,
        homeView: current.homeView,
        preferences: current.preferences,
      };
      current = mountView(
        container,
        settings,
        label,
        datasets[index],
        previous,
      );
      if (current.viewer) resize.observe(current.mol);
      activeIndex = index;
    }
  }
  select.addEventListener("change", () => {
    show();
    updateOverlay();
  });
  controls.addEventListener("change", updateSharedControls);
  options.append(controls);
  panels.append(panel);
  return {
    panel,
    controls,
    select,
    show,
    get view() {
      return current;
    },
  };
}

const left = createPanel("A");
const right = createPanel("B");
function populate({ select }, index) {
  select.replaceChildren(
    ...datasets.map((data, i) => new Option(data.title, i)),
  );
  select.value = index;
}
populate(left, 0);
populate(right, Math.min(1, datasets.length - 1));
compare.checked = datasets.length > 1;
function updateComparison() {
  right.panel.hidden = !compare.checked;
  right.controls.hidden = !compare.checked;
  left.show();
  if (compare.checked) right.show();
  updateSharedControls();
  updateOverlay();
}
compare.addEventListener("change", updateComparison);
directOnly.addEventListener("change", () => {
  left.view.updateFilters();
  right.view?.updateFilters();
});
overlayToggle.addEventListener("change", updateOverlay);
displayMode.addEventListener("change", () => {
  left.view.changeDisplay();
  right.view?.changeDisplay();
  updateSharedControls();
});
updateComparison();

function importResult(saved, filename) {
  const metadata = saved?.metadata ?? {};
  const geometry = bundled.find(
    (data) =>
      data.modelId === saved?.rna_model_id &&
      data.sequence === saved?.rna_sequence &&
      data.modelIndex === (metadata.model_id ?? 0),
  );
  if (!geometry)
    throw new Error(
      "No matching structure and model are included in this report.",
    );
  if (!Array.isArray(saved.contact_frustrations))
    throw new Error("Missing contact scores.");
  const index = new Map(
    geometry.nodes.map(({ id }, i) => [JSON.stringify(id), i]),
  );
  const annotations = new Map(
    geometry.contacts.map(({ i, j, interaction }) => [
      contactKey(i, j),
      interaction,
    ]),
  );
  const seen = new Set();
  const contacts = saved.contact_frustrations.map((row) => {
    const i = index.get(JSON.stringify(row?.residue_i));
    const j = index.get(JSON.stringify(row?.residue_j));
    if (i === undefined || j === undefined || i === j) {
      throw new Error("A contact has invalid residue identifiers.");
    }
    const pair = contactKey(i, j);
    if (seen.has(pair)) throw new Error("Duplicate contact.");
    seen.add(pair);
    const f = row.frustration ?? null;
    const g = row.energy_gap ?? null;
    if ([f, g].some((value) => value !== null && !Number.isFinite(value))) {
      throw new Error("A contact has an invalid score.");
    }
    if (row.interaction != null && typeof row.interaction !== "string") {
      throw new Error("A contact interaction must be a text label.");
    }
    return {
      i,
      j,
      f,
      g,
      interaction: row.interaction ?? annotations.get(pair),
    };
  });
  const thresholds = saved.classification_thresholds;
  const fields =
    typeof thresholds === "string"
      ? thresholds.split("---")
      : [thresholds?.low, thresholds?.high];
  const values = fields.map((value) =>
    typeof value === "number" || (typeof value === "string" && value.trim())
      ? Number(value)
      : NaN,
  );
  const [low, high] =
    values.length === 2 &&
    values.every(Number.isFinite) &&
    values[0] < values[1]
      ? values
      : [-1, 1];
  const cutoff = metadata.contact_cutoff_angstrom;
  if (cutoff != null && (!Number.isFinite(cutoff) || cutoff < 0))
    throw new Error("Invalid N1/N9 cutoff.");
  return {
    ...geometry,
    title: `${geometry.modelId} · ${metadata.engine ?? "F_total"} · ${filename}`,
    contacts,
    low,
    high,
    scoringCutoff: cutoff ?? null,
  };
}

document
  .getElementById("result-files")
  .addEventListener("change", async (event) => {
    const input = event.currentTarget;
    const files = [...input.files];
    if (!files.length) return;
    input.disabled = true;
    const messages = [];
    const first = datasets.length;
    for (const file of files) {
      try {
        const saved = JSON.parse((await file.text()).replace(/^\uFEFF/, ""));
        datasets.push(importResult(saved, file.name));
        messages.push(`Added ${file.name}.`);
      } catch (error) {
        messages.push(`${file.name} — ${error.message}`);
      }
    }
    if (datasets.length > first) {
      for (const metric of ["f", "g"]) {
        if (!gradientAnchors[metric].length) {
          gradientAnchors[metric] = scoreAnchors(
            datasets
              .slice(first)
              .flatMap(({ contacts }) =>
                contacts.map((contact) => contact[metric]),
              ),
          );
        }
      }
      populate(left, left.select.value);
      populate(right, first);
      compare.checked = true;
      updateComparison();
    }
    const status = document.getElementById("file-status");
    status.hidden = false;
    status.textContent = messages.join(" ");
    input.value = "";
    input.disabled = false;
  });
