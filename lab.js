'use strict';

const $ = id => document.getElementById(id);
const { energy, gap, revival, maxDelay, populations, alignmentModel, peakPumpIntensity, interaction } = LabPhysics;
const { orbitals, levels, createViewer, fitCanvas } = Molecule;
const viewer = createViewer($('molecule-canvas'), $('axes-canvas'));
let family = 'mo';
const selectedOrbitals = { mo: '3sg', ao: '2px' };
let chart = 'ladder';
let transition = 2;
let selectedJ = 1;
let temperature = 12;
let strength = 3;
let delay = 4;
let thermal = populations(temperature);
let alignment = alignmentModel(thermal, strength);
let traceProjection;
let modelFrame = 0;
let playFrame = 0;
let playing = false;

function markPressed(selector, match) {
  document.querySelectorAll(selector).forEach(button => button.setAttribute('aria-pressed', String(match(button))));
}

function renderOrbitalChoices() {
  $('orbital-options').innerHTML = Object.entries(orbitals).filter(([, model]) => model.family === family).map(([key, model]) => (
    `<button type="button" data-orbital="${key}" aria-pressed="false" title="${model.text}">${model.label}</button>`
  )).join('');
  markPressed('[data-family]', button => button.dataset.family === family);
}

function showOrbital() {
  const key = selectedOrbitals[family];
  const model = orbitals[key];
  $('view-orbital').innerHTML = model.label;
  $('view-badge').textContent = model.badge || (family === 'ao' ? 'ATOMIC' : '');
  $('view-badge').hidden = !$('view-badge').textContent;
  $('orbital-description').textContent = model.text;
  $('occupancy').textContent = `${model.occupancy} e⁻`;
  $('occupancy').hidden = family === 'ao';
  markPressed('[data-orbital]', button => button.dataset.orbital === key);
  document.querySelectorAll('[data-mo]').forEach(button => button.classList.toggle('active', family === 'mo' && button.dataset.mo.split(' ').includes(key)));
  $('structure-label').textContent = family === 'ao' ? 'Nucleus' : 'Nuclei & bond';
  $('molecule-stage').querySelector('.phase-key').hidden = !$('show-orbital').checked;
  viewer.update(key, $('show-orbital').checked, $('show-bond').checked);
}

$('mo-diagram').innerHTML = '<p>Higher energy at the top. The right column shows the main parent atomic orbitals.</p>' + levels.map(keys => {
  const model = orbitals[keys[0]];
  const name = keys.length === 2 ? model.label.replace('(y)', '') : model.label;
  const slots = keys.map(() => `<i>${model.occupancy ? '↑↓' : '&nbsp;'}</i>`).join('');
  const parent = model.mixes2s ? '2s + 2p' : model.basis.slice(0, 2);
  return `<button class="mo-row" type="button" data-mo="${keys.join(' ')}"><span>${name}</span><span class="mo-lines" aria-hidden="true">${slots}</span><span>${keys.length * model.occupancy} e⁻${model.badge === 'HOMO' ? ' · HOMO' : ''}</span><span>${parent}</span></button>`;
}).join('');

document.querySelectorAll('[data-family]').forEach(button => button.addEventListener('click', () => {
  if (family === button.dataset.family) return;
  family = button.dataset.family;
  renderOrbitalChoices();
  showOrbital();
}));
$('orbital-options').addEventListener('click', event => {
  const button = event.target.closest('[data-orbital]');
  if (!button) return;
  selectedOrbitals[family] = button.dataset.orbital;
  showOrbital();
});
$('mo-diagram').addEventListener('click', event => {
  const row = event.target.closest('[data-mo]');
  if (!row) return;
  family = 'mo';
  const keys = row.dataset.mo.split(' ');
  if (!keys.includes(selectedOrbitals.mo)) selectedOrbitals.mo = keys[0];
  renderOrbitalChoices();
  showOrbital();
});
$('toggle-mo-diagram').addEventListener('click', () => {
  const open = $('mo-diagram').hidden;
  $('mo-diagram').hidden = !open;
  $('toggle-mo-diagram').setAttribute('aria-expanded', String(open));
  $('toggle-mo-diagram').querySelector('span').textContent = open ? '−' : '+';
});
$('show-orbital').addEventListener('change', showOrbital);
$('show-bond').addEventListener('change', showOrbital);
$('auto-rotate').addEventListener('change', event => viewer.spin(event.target.checked));
$('reset-view').addEventListener('click', () => {
  $('auto-rotate').checked = false;
  viewer.spin(false);
  viewer.reset();
});

function plotSize(element) {
  return [Math.max(260, element.clientWidth), Math.max(155, element.clientHeight)];
}

function ladderMarkup(width, height, max) {
  const start = width < 370 ? 64 : 88;
  const end = width - (width < 370 ? 77 : 98);
  const top = 44;
  const bottom = height - 22;
  const y = j => bottom - (bottom - top) * energy(j) / energy(max);
  const labelY = [];
  for (let j = 0; j <= max; j++) {
    labelY[j] = j === 0 ? y(j) : Math.min(y(j), labelY[j - 1] - 18);
  }
  const rows = labelY.map((label, j) => {
    const e = energy(j).toFixed(2);
    const align = Math.abs(y(j) - label) > 2 ? `<path class="plot-axis" fill="none" d="M${start - 15} ${label} L${start} ${y(j)} M${end} ${y(j)} L${end + 10} ${label}"/>` : '';
    return `<g class="rot-hit${j === selectedJ ? ' selected' : ''}" data-j="${j}" tabindex="0" role="button" aria-pressed="${j === selectedJ}" aria-label="J ${j}, energy ${e} inverse centimeters"><rect class="rot-select-bg" x="${start - 45}" y="${label - 8.5}" width="${end - start + 113}" height="17" rx="3" fill="transparent"/>${align}<line class="rot-line" x1="${start}" x2="${end}" y1="${y(j)}" y2="${y(j)}"/><text class="level-text" x="${start - 12}" y="${label}" text-anchor="end" dominant-baseline="middle">J${j}</text><text class="plot-text" x="${end + 13}" y="${label}" dominant-baseline="middle">${e}</text></g>`;
  }).join('');

  const gapMarker = (j, step, x, label) => {
    const upper = y(j + step) + 4;
    const lower = y(j) - 4;
    if (lower - upper < 4) return '';
    const marker = step === 2
      ? `<line class="gap-line" x1="${x}" x2="${x}" y1="${lower}" y2="${upper}" marker-end="url(#arrow-tip)"/>`
      : `<path class="gap-line" fill="none" d="M${x + 4} ${upper} H${x} V${lower} H${x + 4}"/>`;
    return `${marker}<text class="gap-text" x="${x + 9}" y="${(upper + lower) / 2}" dominant-baseline="middle">${label}</text>`;
  };
  const x = start + (end - start) * .28;
  let markers;
  if (transition === 1) {
    markers = Array.from({ length: max }, (_, j) => gapMarker(j, 1, x, `${2 * (j + 1)}B̃`)).join('');
  } else markers = selectedJ + 2 > max ? '' : gapMarker(selectedJ, 2, x, `${4 * selectedJ + 6}B̃`);

  return `<text class="plot-small" x="16" y="22">Energy / hc</text><text class="plot-small" x="${end + 13}" y="22">cm⁻¹</text><defs><marker id="arrow-tip" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="5" markerHeight="5" orient="auto"><path d="M0 0L8 4L0 8Z" fill="#a391ef"/></marker></defs><line class="plot-grid" x1="14" x2="${width - 14}" y1="30" y2="30"/>${rows}<g pointer-events="none">${markers}</g>`;
}

function populationMarkup(width, height, max) {
  const x0 = 45;
  const x1 = width - 14;
  const y0 = height - 30;
  const y1 = 40;
  const bin = (x1 - x0) / (max + 1);
  const barWidth = Math.min(48, bin * .59);
  const tickStep = Math.max(.05, Math.ceil(Math.max(...thermal.slice(0, max + 1)) / .2) * .05);
  const cap = 4 * tickStep;
  const guides = Array.from({ length: 5 }, (_, i) => {
    const yy = y0 - (y0 - y1) * i / 4;
    return `<line class="plot-grid" x1="${x0}" x2="${x1}" y1="${yy}" y2="${yy}"/><text class="plot-small" x="${x0 - 7}" y="${yy}" text-anchor="end" dominant-baseline="middle">${Math.round(100 * i * tickStep)}%</text>`;
  }).join('');
  const bars = thermal.slice(0, max + 1).map((population, j) => {
    const x = x0 + (j + .5) * bin;
    const bar = (y0 - y1) * population / cap;
    const percent = (100 * population).toFixed(1);
    return `<g class="rot-hit${j === selectedJ ? ' selected' : ''}" data-j="${j}" tabindex="0" role="button" aria-pressed="${j === selectedJ}" aria-label="J ${j}, population ${percent} percent"><rect class="rot-select-bg" x="${x - bin / 2 + 2}" y="${y1 - 4}" width="${bin - 4}" height="${y0 - y1 + 23}" rx="3" fill="transparent"/><rect class="population-bar" x="${x - barWidth / 2}" y="${y0 - bar}" width="${barWidth}" height="${Math.max(1, bar)}" rx="2"/>${bin > 43 || j === selectedJ ? `<text class="plot-small" text-anchor="middle" x="${x}" y="${y0 - bar - 6}">${percent}%</text>` : ''}<text class="level-text" x="${x}" y="${height - 10}" text-anchor="middle">J${j}</text></g>`;
  }).join('');
  return `<text class="plot-small" x="15" y="21">Pre-pump population at ${temperature} K</text>${guides}${bars}`;
}

function renderRotation() {
  const element = $('rotation-plot');
  const focused = element.contains(document.activeElement);
  const max = Number($('j-max').value);
  selectedJ = Math.min(max, selectedJ);
  const [width, height] = plotSize(element);
  const content = chart === 'ladder' ? ladderMarkup(width, height, max) : populationMarkup(width, height, max);
  const label = chart === 'ladder' ? 'Nitrogen rotational energy ladder' : 'Pre-pump rotational populations';
  element.innerHTML = `<svg viewBox="0 0 ${width} ${height}" role="group" aria-label="${label}">${content}</svg>`;
  if (focused) element.querySelector(`[data-j="${selectedJ}"]`).focus({ preventScroll: true });
  $('transition-label').hidden = chart !== 'ladder';
  $('transition-control').hidden = chart !== 'ladder';
  $('state-j').textContent = `J = ${selectedJ}`;
  $('state-energy').textContent = `${energy(selectedJ).toFixed(2)} cm⁻¹`;
  $('step-label').textContent = chart === 'ladder' ? `Gap to J = ${selectedJ + transition}` : 'Population';
  $('state-gap').textContent = chart === 'ladder' ? `${gap(selectedJ, transition).toFixed(2)} cm⁻¹` : `${(100 * thermal[selectedJ]).toFixed(1)}%`;
  if (chart === 'ladder') {
    $('rot-note').textContent = transition === 1
      ? 'Adjacent gaps are 2B̃(J + 1). N₂ has no permanent dipole, so pure rotational ΔJ = ±1 electric-dipole transitions are forbidden.'
      : 'The linearly polarized pump drives ΔJ = ±2 with ΔM = 0 along its polarization axis. The upward gap is B̃(4J + 6).';
    if (transition === 2 && selectedJ + 2 > max) $('rot-note').textContent += ' The selected transition ends above the displayed ladder.';
  } else {
    const higherPopulation = thermal.slice(max + 1).reduce((sum, value) => sum + value, 0);
    $('rot-note').textContent = `${(100 * higherPopulation).toFixed(1)}% in higher J. Jet cooling preserves ⅔ in even J and ⅓ in odd J.`;
  }
}

document.querySelectorAll('[data-rot-view]').forEach(button => button.addEventListener('click', () => {
  chart = button.dataset.rotView;
  markPressed('[data-rot-view]', item => item.dataset.rotView === chart);
  renderRotation();
}));
document.querySelectorAll('[data-transition]').forEach(button => button.addEventListener('click', () => {
  transition = Number(button.dataset.transition);
  markPressed('[data-transition]', item => Number(item.dataset.transition) === transition);
  renderRotation();
}));
$('j-max').addEventListener('change', renderRotation);
$('rotation-plot').addEventListener('click', event => selectLevel(event.target));
$('rotation-plot').addEventListener('keydown', event => {
  if (event.key !== ' ' && event.key !== 'Enter') return;
  event.preventDefault();
  selectLevel(event.target);
});
function selectLevel(target) {
  const level = target.closest('[data-j]');
  if (!level) return;
  selectedJ = Number(level.dataset.j);
  renderRotation();
}

function renderTrace() {
  const element = $('trace');
  const [width, height] = plotSize(element);
  const start = 43;
  const end = width - 25;
  const top = 31;
  const bottom = height - 27;
  const samples = Array.from({ length: 561 }, (_, i) => alignment(i * maxDelay / 560));
  const min = Math.min(.3, Math.floor(Math.min(...samples) * 10) / 10);
  const max = Math.max(.4, Math.ceil(Math.max(...samples) * 10) / 10);
  const x = t => start + t * (end - start) / maxDelay;
  const y = a => bottom - (a - min) * (bottom - top) / (max - min);
  const point = (a, i) => `${x(i * maxDelay / 560).toFixed(2)} ${y(a).toFixed(2)}`;
  const curve = samples.map(point).join(' L');
  const horizontal = Array.from({ length: 5 }, (_, i) => {
    const value = min + i * (max - min) / 4;
    const yy = y(value);
    return `<line class="plot-grid" x1="${start}" x2="${end}" y1="${yy}" y2="${yy}"/><text class="plot-small" x="${start - 6}" y="${yy}" text-anchor="end" dominant-baseline="middle">${value.toFixed(2)}</text>`;
  }).join('');
  const vertical = Array.from({ length: 5 }, (_, i) => {
    const t = i * revival / 2;
    const xx = x(t);
    return `<line class="trace-revival" x1="${xx}" x2="${xx}" y1="${top}" y2="${bottom}"/><text class="plot-small" x="${xx}" y="${height - 9}" text-anchor="middle">${i === 0 ? '0' : t.toFixed(2)}</text>`;
  }).join('');
  element.innerHTML = `<svg viewBox="0 0 ${width} ${height}" role="img" aria-label="Computed field-free alignment versus probe delay"><defs><linearGradient id="trace-fill" x2="0" y2="1"><stop stop-color="#5bd9c6" stop-opacity=".26"/><stop offset="1" stop-color="#5bd9c6" stop-opacity=".02"/></linearGradient></defs><text class="plot-small" x="${start}" y="19">⟨cos²θ⟩</text><text class="plot-small" x="${end}" y="19" text-anchor="end">Delay (ps)</text>${horizontal}${vertical}<path d="M${curve} L${end} ${bottom} L${start} ${bottom}Z" fill="url(#trace-fill)"/><line class="trace-baseline" x1="${start}" x2="${end}" y1="${y(1 / 3)}" y2="${y(1 / 3)}"/><path class="trace-path" d="M${curve}"/><line class="trace-probe" id="trace-probe" y1="${top}" y2="${bottom}"/><circle id="trace-point" r="4.5" fill="#c8b7ff" stroke="#101827" stroke-width="1.6"/></svg>`;
  traceProjection = { x, y, start, end, width };
  updateDelay();
}

function updateDelay() {
  const value = alignment(delay);
  $('delay-value').textContent = `${delay.toFixed(2)} ps`;
  $('alignment-value').textContent = value.toFixed(3);
  if (!traceProjection) return;
  const { x, y } = traceProjection;
  const pixel = x(delay);
  $('trace-probe').setAttribute('x1', pixel);
  $('trace-probe').setAttribute('x2', pixel);
  $('trace-point').setAttribute('cx', pixel);
  $('trace-point').setAttribute('cy', y(value));
}

function setDelay(value) {
  delay = Math.max(0, Math.min(maxDelay, value));
  $('delay').value = delay.toFixed(2);
  updateDelay();
}

function setPlaying(value) {
  playing = value;
  cancelAnimationFrame(playFrame);
  $('play-delay').textContent = playing ? 'Ⅱ' : '▶';
  $('play-delay').setAttribute('aria-label', playing ? 'Pause probe delay' : 'Play probe delay');
  $('play-delay').title = $('play-delay').getAttribute('aria-label');
  if (!playing) return;
  if (delay >= maxDelay - .01) setDelay(0);
  let last;
  function advance(now) {
    if (last !== undefined) setDelay(delay + Math.min(now - last, 60) * .003);
    last = now;
    if (delay < maxDelay) playFrame = requestAnimationFrame(advance);
    else setPlaying(false);
  }
  playFrame = requestAnimationFrame(advance);
}

$('play-delay').addEventListener('click', () => setPlaying(!playing));
$('delay').addEventListener('input', event => { setPlaying(false); setDelay(Number(event.target.value)); });
$('trace').addEventListener('click', event => {
  const { start, end, width } = traceProjection;
  const rect = $('trace').getBoundingClientRect();
  const x = (event.clientX - rect.left) * width / rect.width;
  setPlaying(false);
  setDelay((x - start) * maxDelay / (end - start));
});
document.querySelectorAll('[data-delay]').forEach(button => button.addEventListener('click', () => {
  setPlaying(false);
  setDelay(Number(button.dataset.delay) * revival);
}));

function renderPumpStrength(value) {
  $('kick-value').textContent = `P = ${value.toFixed(1)}`;
  const intensity = peakPumpIntensity(value);
  const [mantissa, exponent] = intensity.toExponential(1).split('e');
  $('intensity-value').innerHTML = intensity === 0 ? '0 W/cm²' : `≈ ${mantissa} × 10<sup>${Number(exponent)}</sup> W/cm²`;
  if (typeof renderInteraction === 'function' && $('u-plot')) renderInteraction();
}

function niceStep(raw) {
  const power = 10 ** Math.floor(Math.log10(raw));
  const m = raw / power;
  return (m < 1.5 ? 1 : m < 3 ? 2 : m < 7 ? 5 : 10) * power;
}

function renderInteraction() {
  const element = $('u-plot');
  const [width, height] = plotSize(element);
  const intensity = peakPumpIntensity(Number($('kick').value));
  const u = interaction(intensity);
  const depth = u.depth;
  const span = depth || 1;
  const lo = depth ? u.parallel - .24 * span : -1;
  const hi = depth ? u.perpendicular + .3 * span : 1;
  const start = width < 400 ? 52 : 62;
  const end = width - 18;
  const top = 32;
  const bottom = height - 32;
  const x = deg => start + (end - start) * deg / 180;
  const y = value => bottom - (value - lo) * (bottom - top) / (hi - lo);
  const step = niceStep((hi - lo) / 4);
  const ticks = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) ticks.push(v);
  const fmt = v => (Math.abs(v) < 1e-9 ? 0 : v).toLocaleString('en-GB', { maximumFractionDigits: step < 1 ? 2 : 0 }).replace('-', '−');
  const horizontal = ticks.map(v => `<line class="plot-grid" x1="${start}" x2="${end}" y1="${y(v)}" y2="${y(v)}"/><text class="plot-small" x="${start - 7}" y="${y(v)}" text-anchor="end" dominant-baseline="middle">${fmt(v)}</text>`).join('');
  const vertical = [0, 45, 90, 135, 180].map(d => `<line class="plot-grid" x1="${x(d)}" x2="${x(d)}" y1="${top}" y2="${bottom}"/><text class="plot-small" x="${x(d)}" y="${height - 12}" text-anchor="middle">${d}°</text>`).join('');
  const points = Array.from({ length: 181 }, (_, d) => `${x(d).toFixed(2)} ${y(u.at(d * Math.PI / 180)).toFixed(2)}`);
  const curve = `M${points.join(' L')}`;
  const narrow = width < 480;
  let marks = '';
  if (depth) {
    const minY = y(u.parallel);
    const maxY = y(u.perpendicular);
    const ax = x(90);
    const labelX = ax + 10;
    const depthText = narrow
      ? `<text class="u-depth-label" x="${labelX}" y="${minY - 14}">ΔU = ${fmt(Math.round(depth))} cm⁻¹</text>`
      : `<text class="u-depth-label" x="${labelX}" y="${(minY + maxY) / 2 - 8}">ΔU = ¼ΔαE₀²</text><text class="u-depth-label" x="${labelX}" y="${(minY + maxY) / 2 + 9}">${fmt(Math.round(depth))} cm⁻¹</text>`;
    marks = `<line class="u-guide" x1="${x(0)}" x2="${x(180)}" y1="${minY}" y2="${minY}"/>`
      + `<line class="u-guide" x1="${x(56)}" x2="${x(124)}" y1="${maxY}" y2="${maxY}"/>`
      + `<line class="u-arrow" x1="${ax}" x2="${ax}" y1="${maxY + 7}" y2="${minY - 7}"/>`
      + `<path class="u-arrow-tip" d="M${ax - 4} ${maxY + 9}L${ax} ${maxY + 2}L${ax + 4} ${maxY + 9}Z"/><path class="u-arrow-tip" d="M${ax - 4} ${minY - 9}L${ax} ${minY - 2}L${ax + 4} ${minY - 9}Z"/>`
      + depthText
      + `<circle class="u-point" cx="${x(0)}" cy="${minY}" r="5"/><circle class="u-point" cx="${x(180)}" cy="${minY}" r="5"/><circle class="u-max" cx="${ax}" cy="${maxY}" r="4.5"/>`
      + `<text class="u-label" x="${x(0) + 4}" y="${minY + 19}">${narrow ? '' : 'minimum · '}θ = 0°</text><text class="u-label" x="${x(180) - 4}" y="${minY + 19}" text-anchor="end">θ = 180°${narrow ? '' : ' · minimum'}</text>`
      + `<text class="u-label" x="${ax}" y="${maxY - 11}" text-anchor="middle">${narrow ? '' : 'maximum · '}θ = 90°</text>`;
  }
  element.innerHTML = `<svg viewBox="0 0 ${width} ${height}" role="img" aria-label="Interaction energy of N2 versus angle between molecular axis and laser polarisation, with minima at 0 and 180 degrees"><text class="plot-small" x="${start - 40 > 4 ? start - 40 : 4}" y="19">U(θ) / hc  (cm⁻¹)</text><text class="plot-small" x="${end}" y="19" text-anchor="end">${narrow ? 'θ' : 'Angle θ between axis and E'}</text>${horizontal}${vertical}<path class="u-fill" d="${curve} L${x(180)} ${bottom} L${x(0)} ${bottom}Z"/><path class="u-curve" d="${curve}"/>${marks}</svg>`;
  $('u-depth').textContent = `ΔU = ${fmt(Math.round(depth))} cm⁻¹`;
  const [mantissa, exponent] = intensity.toExponential(1).split('e');
  const kT = .6950348 * temperature;
  $('u-note').innerHTML = depth
    ? `Peak intensity ≈ ${mantissa} × 10<sup>${Number(exponent)}</sup> W/cm². The aligning well depth is ΔU ≈ ${fmt(Math.round(depth))} cm⁻¹, about ${Math.round(depth / kT).toLocaleString('en-GB')} k<sub>B</sub>T at ${temperature} K. The constant α<sub>⊥</sub> term (${fmt(Math.round(u.perpendicular))} cm⁻¹) shifts all orientations equally.`
    : 'With no pump field there is no interaction, and all orientations have the same energy.';
}

function updateModel() {
  const newTemperature = Number($('temperature').value);
  const newStrength = Number($('kick').value);
  $('temperature-value').textContent = `${newTemperature} K`;
  renderPumpStrength(newStrength);
  markPressed('[data-temp]', button => Number(button.dataset.temp) === newTemperature);
  cancelAnimationFrame(modelFrame);
  modelFrame = requestAnimationFrame(() => {
    if (newTemperature !== temperature) {
      temperature = newTemperature;
      thermal = populations(temperature);
      if (chart === 'population') renderRotation();
      renderInteraction();
    }
    strength = newStrength;
    alignment = alignmentModel(thermal, strength);
    renderTrace();
  });
}

$('temperature').addEventListener('input', updateModel);
$('kick').addEventListener('input', updateModel);
document.querySelectorAll('[data-temp]').forEach(button => button.addEventListener('click', () => {
  $('temperature').value = button.dataset.temp;
  updateModel();
}));

function renderJet() {
  const canvas = $('jet-canvas');
  fitCanvas(canvas);
  const ctx = canvas.getContext('2d');
  const w = canvas.width;
  const h = canvas.height;
  ctx.clearRect(0, 0, w, h);
  ctx.save();
  ctx.scale(w / 420, h / 133);
  const plume = ctx.createLinearGradient(44, 60, 307, 60);
  plume.addColorStop(0, '#69b3e34b');
  plume.addColorStop(.62, '#4288c72e');
  plume.addColorStop(1, '#3272a400');
  ctx.fillStyle = plume;
  ctx.beginPath(); ctx.moveTo(44, 61); ctx.lineTo(307, 18); ctx.lineTo(307, 115); ctx.lineTo(44, 72); ctx.closePath(); ctx.fill();
  ctx.fillStyle = '#2e4a65';
  ctx.strokeStyle = '#81a0bb';
  ctx.beginPath(); ctx.moveTo(13, 50); ctx.lineTo(34, 50); ctx.lineTo(45, 60); ctx.lineTo(45, 73); ctx.lineTo(34, 83); ctx.lineTo(13, 83); ctx.closePath(); ctx.fill(); ctx.stroke();
  ctx.fillStyle = '#aec2d6';
  ctx.fillRect(41, 60, 4, 13);
  let seed = 533;
  const random = () => { seed = (Math.imul(1664525, seed) + 1013904223) >>> 0; return seed / 4294967296; };
  for (let i = 0; i < 90; i++) {
    const x = 48 + random() * 243;
    const y = 66 + (random() - .5) * (.34 * (x - 44) + 9);
    const angle = random() * Math.PI;
    ctx.strokeStyle = `rgba(135,201,243,${.34 + .52 * (1 - (x - 48) / 243)})`;
    ctx.lineWidth = i % 5 === 0 ? 2 : 1.25;
    ctx.lineCap = 'round';
    ctx.beginPath(); ctx.moveTo(x - 1.7 * Math.cos(angle), y - 1.7 * Math.sin(angle)); ctx.lineTo(x + 1.7 * Math.cos(angle), y + 1.7 * Math.sin(angle)); ctx.stroke();
  }
  function beam(a, b, color, glow) {
    ctx.strokeStyle = color;
    ctx.shadowColor = glow;
    ctx.shadowBlur = 8;
    ctx.lineWidth = 1.5;
    ctx.beginPath(); ctx.moveTo(...a); ctx.lineTo(...b); ctx.stroke();
    ctx.shadowBlur = 0;
  }
  beam([168, 122], [296, 23], '#6cedd3', '#36e5c4');
  beam([138, 45], [394, 118], '#c0a8ff', '#9e7bf4');
  const focus = [233, 72];
  const halo = ctx.createRadialGradient(...focus, 0, ...focus, 14);
  halo.addColorStop(0, '#f2f4ffcc'); halo.addColorStop(1, '#e5d5ff00');
  ctx.fillStyle = halo;
  ctx.fillRect(focus[0] - 14, focus[1] - 14, 28, 28);
  if ($('bias').checked) {
    beam([233, 69], [394, 115], '#ffd78c', '#ffca72');
    ctx.strokeStyle = '#cfaf7b';
    ctx.lineWidth = 2;
    for (const y of [55, 89]) { ctx.beginPath(); ctx.moveTo(221, y); ctx.lineTo(244, y); ctx.stroke(); }
  }
  ctx.restore();
}

$('figure-light').addEventListener('change', event => $('interaction').classList.toggle('figure-light', event.target.checked));

$('bias').addEventListener('change', event => {
  const enabled = event.target.checked;
  $('sh-label').hidden = !enabled;
  $('shg-status').classList.toggle('enabled', enabled);
  $('shg-status').textContent = enabled ? '2ω allowed · electric-field-induced SHG' : '2ω absent · bulk electric-dipole model';
  $('shg-note').textContent = enabled ? 'A DC field breaks inversion symmetry and permits a χ⁽³⁾-mediated 2ω signal from the probe.' : 'Aligned N₂ retains inversion symmetry, so bulk electric-dipole SHG is forbidden (χ⁽²⁾ = 0).';
  renderJet();
});

const navLinks = [...document.querySelectorAll('nav a')];
function markSection() {
  const current = navLinks.find(link => link.hash === location.hash) ?? navLinks[0];
  navLinks.forEach(link => {
    if (link === current) link.setAttribute('aria-current', 'location');
    else link.removeAttribute('aria-current');
  });
}
window.addEventListener('hashchange', markSection);
markSection();
renderOrbitalChoices();
showOrbital();
renderRotation();
renderPumpStrength(strength);
renderTrace();
renderJet();
const redraw = new ResizeObserver(entries => {
  for (const { target } of entries) {
    if (target.id === 'rotation-plot') renderRotation();
    if (target.id === 'trace') renderTrace();
    if (target.id === 'jet-canvas') renderJet();
    if (target.id === 'u-plot') renderInteraction();
  }
});
['rotation-plot', 'trace', 'jet-canvas', 'u-plot'].forEach(id => redraw.observe($(id)));
