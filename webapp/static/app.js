let jobId = null;
let viewer = null;
let poses = [];

const $ = (id) => document.getElementById(id);

function setStatus(el, message, type) {
  el.textContent = message;
  el.className = "status" + (type ? " " + type : "");
}

async function ensureJob() {
  if (jobId) return jobId;
  const res = await fetch("/api/new_job", { method: "POST" });
  const data = await res.json();
  jobId = data.job_id;
  return jobId;
}

async function uploadReceptor() {
  const fileInput = $("receptorFile");
  const statusEl = $("receptorStatus");
  if (!fileInput.files.length) {
    setStatus(statusEl, "Wybierz plik receptora.", "error");
    return;
  }
  await ensureJob();

  const fd = new FormData();
  fd.append("job_id", jobId);
  fd.append("file", fileInput.files[0]);
  fd.append("remove_waters", $("optRemoveWaters").checked ? "1" : "0");
  fd.append("keep_hetatms", $("optKeepHetatms").checked ? "1" : "0");
  fd.append("ph", $("optPh").value || "7.4");
  fd.append("chains", $("optChains").value || "");

  setStatus(statusEl, "Przygotowywanie receptora (czyszczenie + protonacja)...", "");
  $("receptorReport").classList.add("hidden");
  const res = await fetch("/api/upload_receptor", { method: "POST", body: fd });
  const data = await res.json();

  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    return;
  }

  setStatus(statusEl, "Receptor gotowy ✓ (siatka dokowania obliczona automatycznie)", "ok");
  renderReceptorReport(data.report);

  $("center_x").value = data.box.center_x;
  $("center_y").value = data.box.center_y;
  $("center_z").value = data.box.center_z;
  $("size_x").value = data.box.size_x;
  $("size_y").value = data.box.size_y;
  $("size_z").value = data.box.size_z;
}

function renderReceptorReport(r) {
  const el = $("receptorReport");
  if (!r) {
    el.classList.add("hidden");
    return;
  }
  let html = "<h4>Raport przygotowania receptora</h4>";
  if (r.source === "pdbqt") {
    html += `<p>Plik PDBQT przyjęty bez zmian strukturalnych.</p>`;
    if (r.carbonyl_hydrogens_removed) {
      html += `<p>Naprawiono błędne wodory karbonylowe: <b>${r.carbonyl_hydrogens_removed}</b>.</p>`;
    }
  } else {
    html += "<ul>";
    html += `<li>Reszty / łańcuchy: <b>${r.input_residues}</b> / <b>${(r.chains || []).join(", ") || "—"}</b></li>`;
    html += `<li>Usunięto cząsteczek wody: <b>${r.removed_waters}</b></li>`;
    html += `<li>Usunięto HETATM (ligandy/PEG itp.): <b>${r.removed_hetatms}</b></li>`;
    html += `<li>Usunięto alternatywnych konformacji: <b>${r.removed_altloc}</b></li>`;
    html += `<li>Dodano wodorów polarnych (pH ${r.ph}): <b>${r.polar_hydrogens_added}</b></li>`;
    html += `<li>Naprawiono wodorów karbonylowych: <b>${r.carbonyl_hydrogens_removed}</b></li>`;
    html += `<li>Mostki disiarczkowe: <b>${r.disulfides}</b></li>`;
    html += `<li>Atomów w gotowym receptorze: <b>${r.output_atoms}</b></li>`;
    html += "</ul>";
  }
  (r.warnings || []).forEach((w) => {
    html += `<p class="warn">⚠ ${w}</p>`;
  });
  el.innerHTML = html;
  el.classList.remove("hidden");
}

async function uploadLigand() {
  const fileInput = $("ligandFile");
  const statusEl = $("ligandStatus");
  if (!fileInput.files.length) {
    setStatus(statusEl, "Wybierz plik liganda.", "error");
    return;
  }
  await ensureJob();

  const fd = new FormData();
  fd.append("job_id", jobId);
  fd.append("file", fileInput.files[0]);

  setStatus(statusEl, "Przygotowywanie liganda...", "");
  const res = await fetch("/api/upload_ligand", { method: "POST", body: fd });
  const data = await res.json();

  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    return;
  }
  setStatus(statusEl, "Ligand gotowy ✓", "ok");
}

async function ligandFromSmiles() {
  const smiles = $("smilesInput").value.trim();
  const statusEl = $("ligandStatus");
  if (!smiles) {
    setStatus(statusEl, "Wpisz SMILES.", "error");
    return;
  }
  await ensureJob();

  setStatus(statusEl, "Generowanie struktury 3D z SMILES...", "");
  const res = await fetch("/api/ligand_from_smiles", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ job_id: jobId, smiles }),
  });
  const data = await res.json();

  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    return;
  }
  setStatus(statusEl, "Ligand gotowy ✓", "ok");
}

async function detectPockets() {
  const statusEl = $("pocketStatus");
  const listEl = $("pocketList");
  if (!jobId) {
    setStatus(statusEl, "Najpierw wgraj receptor.", "error");
    return;
  }
  setStatus(statusEl, "Wykrywanie kieszeni...", "");
  const res = await fetch(`/api/detect_pockets/${jobId}`);
  const data = await res.json();
  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    return;
  }

  const ligand = data.ligand_pockets || [];
  const geom = data.pockets || [];
  if (!ligand.length && !geom.length) {
    setStatus(statusEl, "Nie znaleziono wyraźnych kieszeni (płaska powierzchnia?).", "error");
    listEl.classList.add("hidden");
    return;
  }
  setStatus(statusEl, `Znaleziono ${ligand.length + geom.length} miejsc — kliknij, by ustawić siatkę.`, "ok");

  let html = "";
  if (ligand.length) {
    html += `<div class="pocket-group">Miejsca związanego liganda (najlepszy wybór)</div>`;
    ligand.forEach((p, i) => {
      html += pocketRow("lig" + i, p.label, `${p.n_atoms} atomów`, "ligand", p.center, p.size);
    });
  }
  if (geom.length) {
    html += `<div class="pocket-group">Kieszenie geometryczne (wg objętości)</div>`;
    geom.forEach((p) => {
      html += pocketRow("geo" + p.rank, `Kieszeń #${p.rank}`, `${p.score} Å³, ${p.residues.length} reszt`, "geom", p.center, p.size);
    });
  }
  listEl.innerHTML = html;
  listEl.classList.remove("hidden");

  listEl.querySelectorAll(".pocket-item").forEach((row) => {
    row.addEventListener("click", () => {
      const c = JSON.parse(row.dataset.center);
      const s = JSON.parse(row.dataset.size);
      $("center_x").value = c.x; $("center_y").value = c.y; $("center_z").value = c.z;
      $("size_x").value = s.x; $("size_y").value = s.y; $("size_z").value = s.z;
      listEl.querySelectorAll(".pocket-item").forEach((r) => r.classList.remove("selected"));
      row.classList.add("selected");
    });
  });
}

function pocketRow(id, title, meta, kind, center, size) {
  const dot = kind === "ligand" ? "dot-orange" : "dot-cyan";
  return `<div class="pocket-item" data-center='${JSON.stringify(center)}' data-size='${JSON.stringify(size)}'>
    <span class="dot ${dot}"></span>
    <span class="pocket-title">${title}</span>
    <span class="pocket-meta">${meta}</span>
  </div>`;
}

async function uploadLibrary() {
  const fileInput = $("libraryFile");
  const statusEl = $("libraryStatus");
  if (!fileInput.files.length) {
    setStatus(statusEl, "Wybierz plik biblioteki.", "error");
    return;
  }
  if (!jobId) {
    setStatus(statusEl, "Najpierw wgraj receptor.", "error");
    return;
  }
  const fd = new FormData();
  fd.append("job_id", jobId);
  fd.append("file", fileInput.files[0]);
  setStatus(statusEl, "Wczytywanie biblioteki...", "");
  const res = await fetch("/api/upload_library", { method: "POST", body: fd });
  const data = await res.json();
  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    return;
  }
  let msg = `Wczytano ${data.count} związków ✓`;
  if (data.truncated) msg += ` (ograniczono do ${data.max})`;
  setStatus(statusEl, msg, "ok");
}

async function fetchChembl() {
  const statusEl = $("libraryStatus");
  if (!jobId) {
    setStatus(statusEl, "Najpierw wgraj receptor.", "error");
    return;
  }
  const payload = {
    job_id: jobId,
    source: "chembl",
    limit: $("chemblLimit").value || "100",
    max_mw: $("chemblMw").value || "600",
    name_contains: $("chemblName").value || "",
  };
  setStatus(statusEl, "Pobieranie z ChEMBL...", "");
  const res = await fetch("/api/fetch_library", {
    method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(payload),
  });
  const data = await res.json();
  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    return;
  }
  const avail = data.meta && data.meta.available ? ` z ${data.meta.available} dostępnych` : "";
  setStatus(statusEl, `Pobrano ${data.count} związków z ChEMBL${avail} ✓`, "ok");
}

async function runScreen() {
  const statusEl = $("screenStatus");
  if (!jobId) {
    setStatus(statusEl, "Najpierw wgraj receptor i bibliotekę.", "error");
    return;
  }
  const payload = {
    job_id: jobId,
    center_x: $("center_x").value, center_y: $("center_y").value, center_z: $("center_z").value,
    size_x: $("size_x").value, size_y: $("size_y").value, size_z: $("size_z").value,
    exhaustiveness: $("screenExhaust").value || "4",
  };
  setStatus(statusEl, "Uruchamianie przesiewu...", "");
  const res = await fetch("/api/screen", {
    method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(payload),
  });
  const data = await res.json();
  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    return;
  }
  $("btnScreen").disabled = true;
  $("btnScreenCancel").classList.remove("hidden");
  $("screenProgress").classList.remove("hidden");
  pollScreen();
}

async function pollScreen() {
  const res = await fetch(`/api/screen_status/${jobId}`);
  const s = await res.json();
  const pct = s.total ? Math.round((s.done / s.total) * 100) : 0;
  $("screenBar").style.width = pct + "%";
  setStatus($("screenStatus"), `Dokowanie: ${s.done}/${s.total} (${pct}%)`, "");

  await loadScreenResults(); // live update of the table

  if (s.status === "running") {
    setTimeout(pollScreen, 2000);
  } else {
    $("btnScreen").disabled = false;
    $("btnScreenCancel").classList.add("hidden");
    const label = s.status === "cancelled" ? "Przerwano" : "Przesiew zakończony ✓";
    setStatus($("screenStatus"), `${label} — ${s.done}/${s.total}`, "ok");
  }
}

async function cancelScreen() {
  await fetch(`/api/screen_cancel/${jobId}`, { method: "POST" });
  setStatus($("screenStatus"), "Przerywanie po bieżącym związku...", "");
}

async function loadScreenResults() {
  const res = await fetch(`/api/screen_results/${jobId}`);
  const data = await res.json();
  if (data.error) return;
  const ranked = data.ranked || [];
  if (!ranked.length) return;

  $("screenResults").classList.remove("hidden");
  const tbody = document.querySelector("#screenTable tbody");
  tbody.innerHTML = "";
  ranked.forEach((r) => {
    const tr = document.createElement("tr");
    tr.innerHTML = `<td>${r.rank}</td><td title="${r.smiles || ""}">${r.name}</td>` +
      `<td>${r.affinity.toFixed(2)}</td><td>${r.n_hbond ?? "-"}</td>` +
      `<td>${r.n_salt ?? "-"}</td><td>${r.n_pi ?? "-"}</td><td>${r.n_hydrophobic ?? "-"}</td>` +
      `<td class="novelty-cell" data-index="${r.index}">—</td>`;
    tr.addEventListener("click", () => selectScreenHit(r.index, tr));
    tbody.appendChild(tr);
  });
}

async function runRedock() {
  const statusEl = $("redockStatus");
  if (!jobId) return;
  const payload = {
    job_id: jobId,
    center_x: $("center_x").value, center_y: $("center_y").value, center_z: $("center_z").value,
    size_x: $("size_x").value, size_y: $("size_y").value, size_z: $("size_z").value,
    top_n: $("redockTopN").value || "5",
    exhaustiveness: $("redockExhaust").value || "16",
    n_seeds: $("redockSeeds").value || "3",
  };
  setStatus(statusEl, "Re-docking...", "");
  $("btnRedock").disabled = true;
  const res = await fetch(`/api/redock/${jobId}`, {
    method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(payload),
  });
  const data = await res.json();
  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    $("btnRedock").disabled = false;
    return;
  }
  pollRedock();
}

async function pollRedock() {
  const res = await fetch(`/api/redock_status/${jobId}`);
  const data = await res.json();
  renderRedock(data.results || []);
  if (data.status === "running") {
    setStatus($("redockStatus"), `Re-docking: ${data.done}/${data.total}...`, "");
    setTimeout(pollRedock, 2500);
  } else {
    $("btnRedock").disabled = false;
    setStatus($("redockStatus"), `Gotowe ✓ (${data.done}/${data.total}, exhaustiveness ${data.params.exhaustiveness} × ${data.params.n_seeds} ziaren)`, "ok");
  }
}

function renderRedock(results) {
  if (!results.length) return;
  $("redockResults").classList.remove("hidden");
  const tbody = document.querySelector("#redockTable tbody");
  tbody.innerHTML = "";
  const verdictClass = { stabilny: "nov-new", umiarkowany: "nov-na", zmienny: "nov-known" };
  results.forEach((r) => {
    const tr = document.createElement("tr");
    if (r.error) {
      tr.innerHTML = `<td>${r.name}</td><td>${r.screen_affinity}</td><td colspan="3">${r.error}</td>`;
    } else {
      const vc = verdictClass[r.verdict] || "";
      tr.innerHTML = `<td>${r.name}</td><td>${r.screen_affinity}</td>` +
        `<td>${r.mean.toFixed(2)} ± ${r.sd.toFixed(2)}</td><td>${r.min.toFixed(2)}</td>` +
        `<td class="${vc}">${r.verdict}</td>`;
      tr.style.cursor = "pointer";
      tr.addEventListener("click", () => selectScreenHit(r.index, null));
    }
    tbody.appendChild(tr);
  });
}

async function runNovelty() {
  const statusEl = $("noveltyStatus");
  if (!jobId) return;
  setStatus(statusEl, "Sprawdzanie nowości w PubMed...", "");
  $("btnNovelty").disabled = true;
  const res = await fetch(`/api/novelty/${jobId}`, { method: "POST" });
  const data = await res.json();
  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    $("btnNovelty").disabled = false;
    return;
  }
  pollNovelty();
}

async function pollNovelty() {
  const res = await fetch(`/api/novelty_status/${jobId}`);
  const data = await res.json();
  applyNovelty(data.results || {});
  if (data.status === "running") {
    setStatus($("noveltyStatus"), `PubMed: ${data.done}/${data.total}...`, "");
    setTimeout(pollNovelty, 1500);
  } else {
    $("btnNovelty").disabled = false;
    setStatus($("noveltyStatus"), "Gotowe ✓ — „nowy” = 0 publikacji łączących związek z GDF11.", "ok");
  }
}

function applyNovelty(results) {
  document.querySelectorAll(".novelty-cell").forEach((cell) => {
    const r = results[cell.dataset.index];
    if (!r) return;
    if (r.count === null || r.count === undefined) {
      cell.innerHTML = `<span class="nov-na" title="${r.error || ""}">n/d</span>`;
    } else if (r.count === 0) {
      cell.innerHTML = `<span class="nov-new">✓ nowy</span>`;
    } else {
      cell.innerHTML = `<a class="nov-known" href="${r.url}" target="_blank" rel="noopener">⚠ ${r.count} publ.</a>`;
      cell.querySelector("a").addEventListener("click", (e) => e.stopPropagation());
    }
  });
}

async function selectScreenHit(index, rowEl) {
  document.querySelectorAll("#screenTable tbody tr").forEach((r) => r.classList.remove("selected"));
  if (rowEl) rowEl.classList.add("selected");
  const res = await fetch(`/api/screen_select/${jobId}/${index}`, { method: "POST" });
  const data = await res.json();
  if (data.error) return;
  await loadResults(); // reuse the 3D viewer + interaction analysis for this hit
  document.getElementById("resultsArea").scrollIntoView({ behavior: "smooth", block: "start" });
}

async function runDocking() {
  const statusEl = $("dockStatus");
  const logEl = $("dockLog");
  const btn = $("btnDock");

  if (!jobId) {
    setStatus(statusEl, "Najpierw wgraj receptor i ligand.", "error");
    return;
  }

  const payload = {
    job_id: jobId,
    center_x: $("center_x").value,
    center_y: $("center_y").value,
    center_z: $("center_z").value,
    size_x: $("size_x").value,
    size_y: $("size_y").value,
    size_z: $("size_z").value,
    exhaustiveness: $("exhaustiveness").value,
    num_modes: $("num_modes").value,
    energy_range: $("energy_range").value,
  };

  btn.disabled = true;
  logEl.classList.remove("hidden");
  logEl.textContent = "";
  setStatus(statusEl, "Uruchamianie AutoDock Vina...", "");

  const res = await fetch("/api/dock", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(payload),
  });
  const data = await res.json();

  if (data.error) {
    setStatus(statusEl, "Błąd: " + data.error, "error");
    btn.disabled = false;
    return;
  }

  pollStatus(statusEl, logEl, btn);
}

async function pollStatus(statusEl, logEl, btn) {
  const res = await fetch(`/api/status/${jobId}`);
  const data = await res.json();
  logEl.textContent = data.log || "";
  logEl.scrollTop = logEl.scrollHeight;

  if (data.status === "running") {
    setStatus(statusEl, "Dokowanie w toku...", "");
    setTimeout(() => pollStatus(statusEl, logEl, btn), 1500);
  } else if (data.status === "done") {
    setStatus(statusEl, "Dokowanie zakończone ✓", "ok");
    btn.disabled = false;
    loadResults();
  } else {
    setStatus(statusEl, "Błąd podczas dokowania — sprawdź log.", "error");
    btn.disabled = false;
  }
}

async function loadResults() {
  const res = await fetch(`/api/results/${jobId}`);
  const data = await res.json();
  if (data.error) return;

  poses = data.poses;
  $("resultsEmpty").classList.add("hidden");
  $("resultsArea").classList.remove("hidden");

  const tbody = document.querySelector("#resultsTable tbody");
  tbody.innerHTML = "";
  poses.forEach((p, idx) => {
    const tr = document.createElement("tr");
    tr.innerHTML = `<td>${p.mode}</td><td>${p.affinity.toFixed(2)}</td><td>${p.rmsd_lb.toFixed(2)}</td><td>${p.rmsd_ub.toFixed(2)}</td>`;
    tr.addEventListener("click", () => selectPose(idx, tr));
    tbody.appendChild(tr);
  });

  const downloadLink = $("downloadLink");
  downloadLink.href = `/api/file/${jobId}/out.pdbqt`;
  downloadLink.classList.remove("hidden");

  await initViewer();
  if (poses.length) selectPose(0, tbody.children[0]);
}

// 3Dmol's PDBQT reader can't build a cartoon and drops BRANCH atoms in
// multi-MODEL ligand files. The ATOM records of a PDBQT are column-compatible
// with PDB, so we load everything as "pdb" (after stripping the torsion tree)
// which gives proper secondary structure and the full ligand.
function pdbqtToPdb(text) {
  return text
    .split("\n")
    .filter((l) => /^(MODEL|ENDMDL|ATOM|HETATM)/.test(l))
    .join("\n");
}

async function initViewer() {
  const el = $("viewer");
  el.innerHTML = "";
  viewer = $3Dmol.createViewer(el, { backgroundColor: "0x0c1420" });

  const receptorText = await (await fetch(`/api/file/${jobId}/receptor.pdbqt`)).text();
  viewer.addModel(pdbqtToPdb(receptorText), "pdb");
  viewer.setStyle({ model: 0 }, { cartoon: { color: "spectrum" } });

  const outText = await (await fetch(`/api/file/${jobId}/out.pdbqt`)).text();
  viewer.addModelsAsFrames(pdbqtToPdb(outText), "pdb");
  viewer.setStyle({ model: 1 }, { stick: { colorscheme: "greenCarbon" } });

  viewer.setFrame(0);
  viewer.zoomTo({ model: 1 });
  viewer.render();
}

async function selectPose(idx, rowEl) {
  document.querySelectorAll("#resultsTable tbody tr").forEach((r) => r.classList.remove("selected"));
  if (rowEl) rowEl.classList.add("selected");
  if (!viewer) return;

  viewer.setFrame(idx);

  // reset previous highlights
  viewer.removeAllShapes();
  viewer.setStyle({ model: 0 }, { cartoon: { color: "spectrum" } });

  const res = await fetch(`/api/interactions/${jobId}/${idx}`);
  const data = await res.json();

  if (!data.error) {
    // highlight binding-pocket residues
    (data.pocket_residues || []).forEach((r) => {
      const sel = { model: 0, resi: r.resi, chain: r.chain || undefined };
      viewer.addStyle(sel, { stick: { colorscheme: "yellowCarbon", radius: 0.12 } });
    });

    // hydrogen bonds — solid cyan
    (data.hbonds || []).forEach((b) => {
      viewer.addLine({ start: b.a, end: b.b, color: "0x4fd6e6", dashed: false, linewidth: 4 });
    });

    // hydrophobic contacts — dashed grey
    (data.hydrophobic || []).forEach((c) => {
      viewer.addLine({ start: c.a, end: c.b, color: "0x9aa7b5", dashed: true, linewidth: 2 });
    });

    // pi-pi stacking — dashed magenta between ring centroids
    (data.pi_stacking || []).forEach((p) => {
      viewer.addLine({ start: p.a, end: p.b, color: "0xe066d6", dashed: true, linewidth: 4 });
    });

    // salt bridges — solid orange between charged centers
    (data.salt_bridges || []).forEach((s) => {
      viewer.addLine({ start: s.a, end: s.b, color: "0xf2a64f", dashed: false, linewidth: 5 });
    });

    renderInteractionsList(data);
  }

  viewer.render();
}

function renderInteractionsList(data) {
  const el = $("interactionsList");
  const hbonds = data.hbonds || [];
  const hydrophobic = data.hydrophobic || [];
  const pi = data.pi_stacking || [];
  const salt = data.salt_bridges || [];
  const pocket = data.pocket_residues || [];

  if (!hbonds.length && !hydrophobic.length && !pi.length && !salt.length && !pocket.length) {
    el.innerHTML = "";
    return;
  }

  let html = "";

  if (hbonds.length) {
    html += `<h3 class="hb">Wiązania wodorowe (${hbonds.length})</h3><ul>`;
    hbonds.forEach((b) => {
      html += `<li>${b.label} — ${b.distance.toFixed(2)} Å <span class="tag">donor: ${b.donor === "receptor" ? "receptor" : "ligand"}</span></li>`;
    });
    html += "</ul>";
  }

  if (salt.length) {
    html += `<h3 class="sb">Mostki solne (${salt.length})</h3><ul>`;
    salt.forEach((s) => {
      html += `<li>${s.label} — ${s.distance.toFixed(2)} Å</li>`;
    });
    html += "</ul>";
  }

  if (pi.length) {
    html += `<h3 class="pi">π–π stacking (${pi.length})</h3><ul>`;
    pi.forEach((p) => {
      const kind = p.kind === "parallel" ? "równoległe" : "T-kształtne";
      html += `<li>${p.label} — ${kind}, ${p.distance.toFixed(2)} Å, kąt ${p.angle.toFixed(0)}°</li>`;
    });
    html += "</ul>";
  }

  if (hydrophobic.length) {
    html += `<h3 class="hp">Kontakty hydrofobowe (${hydrophobic.length})</h3>`;
    html += `<p class="pocket-list">${hydrophobic.map((c) => `${c.label} (${c.distance.toFixed(1)} Å)`).join(", ")}</p>`;
  }

  html += `<h3>Reszty kieszeni wiążącej (${pocket.length})</h3>`;
  html += `<p class="pocket-list">${pocket.map((r) => `${r.resn}${r.resi}`).join(", ")}</p>`;

  el.innerHTML = html;
}

$("btnUploadReceptor").addEventListener("click", uploadReceptor);
$("btnUploadLigand").addEventListener("click", uploadLigand);
$("btnSmiles").addEventListener("click", ligandFromSmiles);
$("btnDetectPockets").addEventListener("click", detectPockets);
$("btnUploadLibrary").addEventListener("click", uploadLibrary);
$("btnFetchChembl").addEventListener("click", fetchChembl);
document.querySelectorAll(".src-tab").forEach((tab) => {
  tab.addEventListener("click", () => {
    document.querySelectorAll(".src-tab").forEach((t) => t.classList.remove("active"));
    tab.classList.add("active");
    const src = tab.dataset.src;
    $("srcFile").classList.toggle("hidden", src !== "file");
    $("srcChembl").classList.toggle("hidden", src !== "chembl");
  });
});
$("btnScreen").addEventListener("click", runScreen);
$("btnScreenCancel").addEventListener("click", cancelScreen);
$("btnNovelty").addEventListener("click", runNovelty);
$("btnRedock").addEventListener("click", runRedock);
$("btnDock").addEventListener("click", runDocking);
