import { loadSimulator, type Sample, type Settings, type Vec3 } from './sim';

const COLORS = { truth: '#7db7ff', estimate: '#f2a65a', reference: '#6b7a89', wind: '#7fd1ae', grid: '#2a333d', text: '#8494a3' };

const $ = <T extends HTMLElement>(id: string) => document.getElementById(id) as T;
const form = $<HTMLFormElement>('controls');
const scene = $<HTMLCanvasElement>('scene');
const plots = $<HTMLCanvasElement>('plots');
const slider = $<HTMLInputElement>('time');
const playButton = $<HTMLButtonElement>('play');

let samples: Sample[] = [];
let frame = 0;
let playing = true;
let yaw = -0.6;
let pitch = 0.45;

function settings(): Settings {
  const data = new FormData(form);
  const n = (k: string) => Number(data.get(k));
  return { vehicle: n('vehicle'), controller: n('controller'), gust: n('gust'), noise: n('noise'), dropout: n('dropout'), seed: n('seed') || 1 };
}

function context(canvas: HTMLCanvasElement) {
  const scale = window.devicePixelRatio || 1;
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  if (canvas.width !== Math.round(width * scale) || canvas.height !== Math.round(height * scale)) {
    canvas.width = Math.round(width * scale);
    canvas.height = Math.round(height * scale);
  }
  const ctx = canvas.getContext('2d')!;
  ctx.setTransform(scale, 0, 0, scale, 0, 0);
  ctx.clearRect(0, 0, width, height);
  ctx.font = '12px ui-monospace, Menlo, monospace';
  return { ctx, width, height };
}

// Rz(yaw) Ry(pitch) Rx(roll) applied to a body-frame point.
function rotate([x, y, z]: Vec3, [roll, pit, yw]: Vec3): Vec3 {
  const [sr, cr, sp, cp, sy, cy] = [Math.sin(roll), Math.cos(roll), Math.sin(pit), Math.cos(pit), Math.sin(yw), Math.cos(yw)];
  const y1 = y * cr - z * sr;
  const z1 = y * sr + z * cr;
  const x2 = x * cp + z1 * sp;
  return [x2 * cy - y1 * sy, x2 * sy + y1 * cy, -x * sp + z1 * cp];
}

function drawScene(rocket: boolean) {
  const { ctx, width, height } = context(scene);
  const s = samples[frame];
  const extent = rocket ? 520 : 4;
  const center: Vec3 = rocket ? [40, 0, 250] : [0, 0, 2];
  const unit = (Math.min(width, height * 1.5) / extent) * (rocket ? 0.62 : 0.42);
  const [a, b] = rocket ? [0, 0] : [yaw, pitch];

  const project = (p: Vec3): [number, number] => {
    const x = p[0] - center[0];
    const y = p[1] - center[1];
    const z = p[2] - center[2];
    const right = x * Math.cos(a) - y * Math.sin(a);
    const depth = x * Math.sin(a) + y * Math.cos(a);
    return [width / 2 + unit * right, height / 2 - unit * (z * Math.cos(b) + depth * Math.sin(b))];
  };
  const line = (points: Vec3[], color: string, w: number, dash: number[] = []) => {
    ctx.beginPath();
    ctx.strokeStyle = color;
    ctx.lineWidth = w;
    ctx.setLineDash(dash);
    points.forEach((p, i) => (i ? ctx.lineTo(...project(p)) : ctx.moveTo(...project(p))));
    ctx.stroke();
    ctx.setLineDash([]);
  };

  if (rocket) {
    line([[-300, 0, 0], [400, 0, 0]], COLORS.grid, 1);
    line([[-15, 0, 0], [15, 0, 0]], COLORS.wind, 4);
  } else {
    for (let i = -4; i <= 4; i++) {
      line([[i, -4, 0], [i, 4, 0]], COLORS.grid, 1);
      line([[-4, i, 0], [4, i, 0]], COLORS.grid, 1);
    }
  }
  line(samples.map((r) => r.reference), COLORS.reference, 1, [5, 5]);
  line(samples.slice(0, frame + 1).map((r) => r.estimate), COLORS.estimate, 1);
  line(samples.slice(0, frame + 1).map((r) => r.truth), COLORS.truth, 2);

  const at = (p: Vec3): Vec3 => {
    const q = rotate(p, s.attitude);
    return [s.truth[0] + q[0], s.truth[1] + q[1], s.truth[2] + q[2]];
  };
  if (rocket) {
    line([at([0, 0, 0]), at([0, 0, 34])], '#ffffff', 6);
    line([at([0, 0, -2]), at([0, 0, -2 - 32 * s.thrust])], COLORS.estimate, 4);
  } else {
    const r = 0.28;
    line([at([r, r, 0]), at([-r, -r, 0])], '#ffffff', 3);
    line([at([r, -r, 0]), at([-r, r, 0])], '#ffffff', 3);
    line([at([0, 0, 0]), at([0, 0, 1.2 * s.thrust])], COLORS.wind, 2);
  }

  const legend: [string, string][] = [['truth', COLORS.truth], ['EKF estimate', COLORS.estimate], ['reference', COLORS.reference]];
  legend.forEach(([name, color], i) => {
    ctx.fillStyle = color;
    ctx.fillRect(4, 8 + i * 18, 14, 3);
    ctx.fillStyle = COLORS.text;
    ctx.fillText(name, 26, 14 + i * 18);
  });
}

function drawPlots() {
  const { ctx, width, height } = context(plots);
  const left = 46;
  const panel = height / 3;
  const end = samples[samples.length - 1].t;
  const x = (t: number) => left + ((width - left - 6) * t) / end;

  const draw = (row: number, title: string, series: [string, (s: Sample) => number][], floor: number) => {
    const top = row * panel + 20;
    const bottom = (row + 1) * panel - 8;
    const max = Math.max(floor, ...series.map(([, f]) => samples.reduce((m, s) => Math.max(m, f(s)), 0)));
    ctx.strokeStyle = COLORS.grid;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(left, top);
    ctx.lineTo(left, bottom);
    ctx.lineTo(width - 6, bottom);
    ctx.stroke();
    ctx.fillStyle = COLORS.text;
    ctx.textAlign = 'right';
    ctx.fillText(max >= 100 ? max.toFixed(0) : max.toFixed(1), left - 6, top + 8);
    ctx.fillText('0', left - 6, bottom);
    ctx.textAlign = 'left';
    ctx.fillText(title, left, top - 7);
    for (const [color, f] of series) {
      ctx.strokeStyle = color;
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      for (let i = 0; i <= frame; i++) {
        const y = bottom - ((bottom - top) * f(samples[i])) / max;
        if (i) ctx.lineTo(x(samples[i].t), y);
        else ctx.moveTo(x(samples[i].t), y);
      }
      ctx.stroke();
    }
  };
  draw(0, 'tracking error [m]', [[COLORS.truth, (s) => s.trackingError]], 0.5);
  draw(1, 'EKF position error [m]', [[COLORS.estimate, (s) => s.estimationError]], 0.2);
  draw(2, 'wind speed [m/s]', [[COLORS.wind, (s) => Math.hypot(...s.wind)]], 1);

  ctx.fillStyle = COLORS.reference;
  for (let i = 0; i <= frame; i++) if (samples[i].fix) ctx.fillRect(x(samples[i].t), 2 * panel - 7, 1, 4);
}

function render() {
  if (!samples.length) return;
  drawScene(settings().vehicle === 1);
  drawPlots();
  const s = samples[frame];
  slider.value = String(frame);
  $('stats').textContent = `t ${s.t.toFixed(2)} s   tracking ${s.trackingError.toFixed(3)} m   estimation ${s.estimationError.toFixed(3)} m   thrust ${(100 * s.thrust).toFixed(0)}%`;
}

const simulate = await loadSimulator();

function rerun() {
  for (const input of form.querySelectorAll<HTMLInputElement>('input[type=range]'))
    input.parentElement!.querySelector('output')!.textContent = input.value + input.dataset.unit;
  samples = simulate(settings());
  slider.max = String(samples.length - 1);
  frame = 0;
  render();
}

form.addEventListener('change', rerun);
form.addEventListener('submit', (e) => e.preventDefault());
playButton.addEventListener('click', () => {
  playing = !playing;
  playButton.textContent = playing ? 'Pause' : 'Play';
});
slider.addEventListener('input', () => {
  playing = false;
  playButton.textContent = 'Play';
  frame = Number(slider.value);
  render();
});
scene.addEventListener('pointerdown', (e) => scene.setPointerCapture(e.pointerId));
scene.addEventListener('pointermove', (e) => {
  if (!scene.hasPointerCapture(e.pointerId)) return;
  yaw += e.movementX * 0.01;
  pitch = Math.min(1.5, Math.max(0, pitch + e.movementY * 0.01));
  render();
});
window.addEventListener('resize', render);

let last = performance.now();
let elapsed = 0;
function tick(now: number) {
  elapsed += now - last;
  last = now;
  const steps = Math.floor(elapsed / 10);
  elapsed -= steps * 10;
  if (playing && steps > 0 && frame < samples.length - 1) {
    frame = Math.min(samples.length - 1, frame + steps);
    render();
  }
  requestAnimationFrame(tick);
}
rerun();
requestAnimationFrame(tick);
