// Shared by every lesson page: the circle figure and the questions.
const $ = id => document.getElementById(id);
const DEG = Math.PI / 180;
const fmt = v => (v < -0.0005 ? "−" : "") + Math.abs(v).toFixed(3);
const colour = v => v < 0 ? "var(--minus)" : "var(--plus)";

// ---- Figure: one angle drives everything ------------------------------------
// Runs the figure inside `root`. Returns { amps, turn }: its two amplitudes, and
// a function that points it at an angle in degrees, with optional extra SVG to
// draw on the circle. `changed` gets that SVG, "" when the reader moved the arrow.
function makeFigure(root, angle, changed = () => {}) {
  const dial = root.querySelector(".dial"), coin = root.querySelector(".coin"), readout = root.querySelector("tbody");
  const amps = () => [Math.cos(angle * DEG), Math.sin(angle * DEG)].map(v => Math.abs(v) < 1e-6 ? 0 : v);

  function draw(extra = "") {
    const [a, b] = amps(), R = 92, x = a * R, y = -b * R;
    const ghosts = [[a, -b], [-a, b], [-a, -b]].map(([p, q]) => `<circle class="ghost" cx="${p * R}" cy="${-q * R}" r="5" fill="#a3acbb"/>`).join("");
    dial.innerHTML = `
      <circle r="124" fill="transparent"/>
      <path d="M-108 0H108M0 -108V108" stroke="#d6dbe3"/>
      <circle r="${R}" fill="none" stroke="#16213b" stroke-width="1.5"/>
      ${ghosts}${extra}
      <path d="M${x} 0V${y}M0 ${y}H${x}" stroke="#a3acbb" stroke-dasharray="3 4"/>
      <path d="M0 0H${x}" stroke="${colour(a)}" stroke-width="5"/><path d="M0 0V${y}" stroke="${colour(b)}" stroke-width="5"/>
      <path d="M0 0L${x} ${y}" stroke="#3a3fd8" stroke-width="3"/>
      <text x="103" y="-7" font-size="17">|0⟩</text><text x="7" y="-104" font-size="17">|1⟩</text>
      <g class="handle"><circle cx="${x}" cy="${y}" r="24" fill="transparent"/><circle cx="${x}" cy="${y}" r="10" fill="#3a3fd8" stroke="#fbfcfd" stroke-width="3"/></g>`;
    dial.setAttribute("aria-valuenow", Math.round(angle));
    dial.setAttribute("aria-valuetext", `amplitudes ${fmt(a)} and ${fmt(b)}, probabilities ${fmt(a * a)} and ${fmt(b * b)}`);
    const L = 100;
    coin.innerHTML = `
      <path d="M0 -112V0H112" fill="none" stroke="#d6dbe3"/>
      <path d="M0 ${-L}L${L} 0" stroke="#16213b" stroke-width="1.5"/>
      <path d="M${a * a * L} 0V${-b * b * L}H0" fill="none" stroke="#a3acbb" stroke-dasharray="3 4"/>
      <circle cx="${a * a * L}" cy="${-b * b * L}" r="7" fill="#16213b"/>
      <text x="84" y="20" font-size="17">P(0)</text><text x="-20" y="-118" font-size="17">P(1)</text>`;
    readout.innerHTML = [a, b].map((v, i) => `<tr><td>|${i}⟩</td><td style="color:${colour(v)}">${fmt(v)}</td><td>${fmt(v * v)}</td>
      <td><span class="bar" style="width:${v * v * 100}%;background:${colour(v)}"></span></td></tr>`).join("");
  }

  function turn(deg, extra = "") { angle = (deg % 360 + 360) % 360; draw(extra); changed(extra); }

  function follow(e) {
    const box = dial.getBoundingClientRect();
    const deg = Math.atan2(box.top + box.height / 2 - e.clientY, e.clientX - box.left - box.width / 2) / DEG;
    const snaps = [30, 45].map(s => Math.round(deg / s) * s);  // easy to hit the useful angles
    turn(snaps.find(s => Math.abs(s - deg) < 2.5) ?? Math.round(deg));
  }
  dial.onpointerdown = e => {
    dial.setPointerCapture(e.pointerId);
    follow(e);
    dial.onpointermove = follow;
  };
  dial.onpointerup = dial.onpointercancel = () => dial.onpointermove = null;
  dial.onkeydown = e => {
    const way = { ArrowUp: 1, ArrowRight: 1, ArrowDown: -1, ArrowLeft: -1 }[e.key];
    if (!way) return;
    e.preventDefault();
    turn(Math.round(angle) + way * (e.shiftKey ? 15 : 1));
  };

  draw();
  return { amps, turn };
}

// ---- Questions --------------------------------------------------------------
// "0.75", "3/4", "sqrt(3)/2", "-√3/2", "75%"; NaN if it's something else
function number(text) {
  const part = s => {
    const m = s.match(/^(-?)(\d*\.?\d*)(?:(?:sqrt|√)\(?(\d+\.?\d*)\)?)?$/);
    if (!m || (!m[2] && !m[3])) return NaN;
    return (m[1] ? -1 : 1) * (m[2] ? +m[2] : 1) * (m[3] ? Math.sqrt(m[3]) : 1);
  };
  let s = text.toLowerCase().replace(/[\s*°]/g, "").replace(/−/g, "-"), scale = 1;
  if (s.endsWith("%")) s = s.slice(0, -1), scale = 0.01;
  const [top, bottom, extra] = s.split("/");
  return extra !== undefined ? NaN : part(top) / (bottom === undefined ? 1 : part(bottom)) * scale;
}
const close = (x, y) => Math.abs(x - y) < 0.006;

// Returns "" if right, else a hint. `custom` has a function like this for each form
// (by id) that needs its own check.
function mistake(form, custom) {
  if (custom[form.id]) return custom[form.id]();
  if (form.dataset.answer) {
    const x = number(form.querySelector("input").value);
    if (Number.isNaN(x)) return "Type a number, like 0.25, 1/4 or sqrt(3)/2.";
    if (close(x, +form.dataset.answer)) return "";
    const near = form.dataset.near.split(";").map(s => s.split(/:(.*)/s)).find(([v]) => close(x, +v));
    return near ? near[1] : form.dataset.hint ?? "Not quite. Remember that a² + b² = 1, and the squares are the probabilities.";
  }
  const picked = form.querySelector("input:checked");
  return !picked ? "Pick an answer first." : picked.value === "yes" ? "" : picked.dataset.why;
}

function runQuestions(custom) {
  const forms = [...document.querySelectorAll("#questions form")];
  forms.forEach(form => form.onsubmit = e => {
    e.preventDefault();
    const hint = mistake(form, custom), out = form.querySelector(".feedback");
    out.className = "feedback " + (hint ? "wrong" : "right");
    out.textContent = hint || form.dataset.right;
    if (!hint) form.dataset.solved = "yes";
    const solved = forms.filter(f => f.dataset.solved).length;
    $("score").textContent = solved < forms.length ? `${solved} of ${forms.length} solved`
      : `All ${forms.length} solved.`;
  });
}
