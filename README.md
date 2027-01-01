# drone-mpc-ekf-sim

[![ci](https://github.com/KaiUBoi21/drone-mpc-ekf-sim/actions/workflows/ci.yml/badge.svg)](https://github.com/KaiUBoi21/drone-mpc-ekf-sim/actions/workflows/ci.yml)

![Quadcopter figure-eight and rocket landing under a 12 m/s gust](docs/demo.gif)

Closed-loop simulator for a 3D quadcopter and a 2D rocket landing, with box-constrained MPC or LQR driven only by Extended Kalman Filter estimates. The solver is dependency-free C++17 and compiles to WebAssembly for the interactive front end.

The run above uses a 12 m/s gust. EKF error grows during the one-second position outage and collapses when fixes return.

## Architecture

```
reference --> MPC / LQR --> nonlinear plant (RK4, 100 Hz) <-- gust + turbulence
                 ^                     |
                 |                     v
                EKF <--- attitude + rate, 100 Hz; position, 10 Hz with dropouts
```

- **Plant.** 12-state rigid-body quadcopter with linear drag. 7-state rocket with gimbaled thrust and propellant depletion.
- **EKF.** Propagates the nonlinear model with central-difference Jacobians and Joseph-form updates. Wind acceleration is an extra state, fed forward to the controller to remove steady-state error.
- **MPC.** 25 steps at 50 Hz, solved by accelerated projected gradient with an adjoint sweep. The terminal cost is the Riccati solution, so it reduces to LQR when no input limit is active. The rocket model is relinearized every step.
- **Wind.** 1-cosine gust plus first-order Gauss-Markov turbulence.

## Build and run

```sh
cmake -S . -B build && cmake --build build -j
ctest --test-dir build --output-on-failure
./build/simulate --vehicle quad --controller mpc --gust 12 --csv run.csv
```

Web front end, with Emscripten on the path:

```sh
emcmake cmake -S . -B build-wasm && cmake --build build-wasm
cd web && npm ci && npm run dev
```

## Validation

`./build/validate` compares the integrator, Riccati solver, and filter with closed-form solutions. The unit tests assert the same cases.

| Case | Computed | Closed form | Relative error |
|---|---|---|---|
| Free fall with linear drag, vz at 3 s [m/s] | -20.697266182 | -20.697266182 | 2.2e-13 |
| Torque-free precession, roll rate at 1 s [rad/s] | -0.014599761 | -0.014599761 | 3.0e-08 |
| Vertical burn against Tsiolkovsky, vz at 10 s [m/s] | 74.181902407 | 74.181902407 | 1.4e-14 |
| Scalar discrete Riccati solution | 3.041169966 | 3.041169966 | 3.3e-12 |
| Steady-state Kalman variance | 0.122828569 | 0.122828569 | 1.1e-16 |

Precession has the largest error because it is the only oscillatory case: RK4 truncation at a 10 ms step dominates, and the exact value is close to a zero crossing, which inflates the relative figure.

Closed-loop results with seed 1, a 6 m/s gust, 10% dropout, and a one-second outage:

| Metric | Quadcopter | Rocket |
|---|---|---|
| Position estimate RMSE | 0.132 m | 0.162 m |
| Mean position NIS (ideal) | 2.65 (3) | 2.05 (2) |
| Touchdown | | 0.34 m off target, 0.46 m/s vertical |

NIS near the measurement dimension means the filter's reported covariance matches its actual error.

MPC and LQR only separate when inputs saturate. Quadcopter tracking RMSE against initial position error:

| Initial error | MPC | LQR, clipped |
|---|---|---|
| 1.3 m | 0.334 m | 0.334 m |
| 2.6 m | 0.546 m | 0.541 m |
| 3.9 m | 0.758 m | diverges |
| 5.3 m | diverges | diverges |

Rotors take time to change speed. `--motor-lag` adds a first-order lag to the quadcopter plant, and `--assumed-lag` tells the controller and filter about it. The controller then overdrives its command so the rotors reach the requested input within one control period. Runs out of five seeds that stay within 1 m tracking RMSE, MPC:

| Rotor lag | Not compensated | Compensated |
|---|---|---|
| 20 ms | 5 | 5 |
| 40 ms | 3 | 5 |
| 60 ms | 0 | 5 |
| 80 ms | 0 | 1 |

Compensation mostly fails at 80 ms. It is applied after MPC, which plans neither for the lag nor for the overdriven command hitting its limits.

Position sensors sometimes report a fix that is far off, as GPS does near buildings. `--outlier P` gives a fraction of fixes 100 times the normal noise, and `--gate NIS` makes the filter reject any fix whose NIS is above the limit. With 10% outliers, seed 1:

| Metric | No gate | Gate at 16 |
|---|---|---|
| Quadcopter position estimate RMSE | 2.43 m | 0.11 m |
| Quadcopter tracking RMSE | diverges | 0.30 m |
| Rocket touchdown, distance off target | 95.7 m | 0.30 m |
| Rocket touchdown, vertical speed | 98.3 m/s | 0.48 m/s |

A correct filter exceeds 16 in about 0.1% of quadcopter fixes and 0.03% of rocket fixes, so few good fixes are lost.

## Limitations

- The quadcopter MPC linearizes about hover, so errors that demand large tilt angles leave its valid region. That is why it also fails at 5.3 m.
- Attitude is measured directly rather than estimated from raw accelerometer and magnetometer data.
- Rotor lag is the only actuator model, and the rocket has none. Ground effect and pure delay are not modeled.
- Rocket aerodynamics are reduced to lateral linear drag.
