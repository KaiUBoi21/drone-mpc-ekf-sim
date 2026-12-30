export type Vec3 = [number, number, number];

export interface Sample {
  t: number;
  truth: Vec3;
  estimate: Vec3;
  reference: Vec3;
  attitude: Vec3;
  wind: Vec3;
  trackingError: number;
  estimationError: number;
  thrust: number;
  fix: boolean;
}

export interface Settings {
  vehicle: number;
  controller: number;
  gust: number;
  noise: number;
  dropout: number;
  seed: number;
}

interface Module {
  HEAPF64: Float64Array;
  _sim_stride(): number;
  _sim_run(vehicle: number, controller: number, gust: number, noise: number, dropout: number, seed: number): number;
}

export async function loadSimulator(): Promise<(s: Settings) => Sample[]> {
  const url = new URL('sim.js', document.baseURI).href;
  const factory = (await import(/* @vite-ignore */ url)) as { default: () => Promise<Module> };
  const module = await factory.default();
  const stride = module._sim_stride();

  return (s) => {
    const base = module._sim_run(s.vehicle, s.controller, s.gust, s.noise, s.dropout, s.seed) / 8;
    const heap = module.HEAPF64;
    return Array.from({ length: heap[base] }, (_, i) => {
      const o = base + 2 + i * stride;
      const vec = (k: number): Vec3 => [heap[o + k], heap[o + k + 1], heap[o + k + 2]];
      return {
        t: heap[o],
        truth: vec(1),
        estimate: vec(4),
        reference: vec(7),
        attitude: vec(10),
        wind: vec(13),
        trackingError: heap[o + 16],
        estimationError: heap[o + 17],
        thrust: heap[o + 18],
        fix: heap[o + 19] > 0,
      };
    });
  };
}
