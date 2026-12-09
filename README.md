[![AI-DECLARATION: assist](https://img.shields.io/badge/䷼%20AI--DECLARATION-assist-fef9c3?labelColor=fef9c3)](https://ai-declaration.md)
# 6-DOF Robot Arm Kinematics (C++ / Eigen)

A self-contained C++17 library for **6-DOF serial manipulator kinematics**, built on top of Eigen.
Given a standard (modified) DH table, it provides forward kinematics, Jacobians, inverse kinematics
(both numerical and closed-form), and a jerk-limited S-curve trajectory generator — plus a benchmark
harness that measures IK accuracy and speed over thousands of random targets.

No ROS dependencies. The only requirement is Eigen 3.3+ and a C++17 compiler.

---

## Features

| Area | What you get |
| --- | --- |
| **Forward kinematics** | DH-based transform chain, and a Product-of-Exponentials (PoE) form derived automatically from the same DH table |
| **Jacobians** | Space Jacobian and body Jacobian, computed from cached prefix frames |
| **Numerical IK** | Damped Least Squares (Levenberg–Marquardt style) with adaptive damping, joint-limit clamping, per-step joint increment limiting and a two-stage position-then-orientation convergence schedule |
| **Analytic IK** | Closed-form 6R decoupling (wrist centre → first three joints → spherical wrist), enumerating shoulder / elbow / wrist branches, then selecting the branch closest to the seed; falls back to numerical IK if no valid closed-form branch exists |
| **Trajectory generation** | 7-phase jerk-limited S-curve (`J1-A1-J2-V-J3-D1-J4`) with non-zero start/end velocity, and CSV export |
| **Diagnostics** | Random-target and continuous-trajectory IK benchmarks, Jacobian condition-number analysis, pose error statistics |

---

## Repository layout

```
.
├── CMakeLists.txt              # Builds KinematicsLib (static) + KinematicsApp
├── main.cpp                    # Entry point: calls main_test()
├── include/
│   ├── RobotKinematicsPOE.h    # Main API: FK / Jacobians / numerical + analytic IK
│   ├── RobotKinematics.h       # Compact DH class with a DLS IK solver
│   ├── RobotKinematics_1.h     # Alternative DH class (velocity-level, Jacobian, adjoint transforms)
│   ├── Transform.h             # Pose struct (x,y,z + ZYX euler) ⇄ 4×4 homogeneous matrix
│   ├── SCurveInterpret.h       # Jerk-limited S-curve profile generator
│   ├── scurve_export.h         # Header-only CSV writer for S-curve profiles
│   └── test.h                  # main_test() declaration
├── src/                        # Implementations of the above
│   ├── test.cpp                # Benchmark harness and demo configuration
│   └── ...
├── 3rd_lib/Eigen/              # Vendored Eigen (optional; system Eigen is used if installed)
└── lib/                        # Reserved for prebuilt artifacts
```

---

## Requirements

- CMake ≥ 3.10
- A C++17 compiler (tested with GCC 11.4)
- Eigen 3.3 or newer

Eigen is found through `find_package(Eigen3 3.3 REQUIRED NO_MODULE)`. On Debian/Ubuntu:

```bash
sudo apt install build-essential cmake libeigen3-dev
```

A copy of Eigen is also vendored under `3rd_lib/Eigen/`. It is not wired into `CMakeLists.txt`
(config mode needs `Eigen3Config.cmake`, which the vendored tree does not ship), so either install
the system package or adjust the `find_package` call to point at the vendored headers.

---

## Build and run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/KinematicsApp
```

Release mode matters: the benchmark runs tens of thousands of IK solves, and a debug build is
noticeably slower.

The project also opens directly in CLion via the generated `cmake-build-*` directories.

---

## Quick start

### 1. Build the model from a DH table

```cpp
#include "RobotKinematicsPOE.h"

using Vec6 = RobotKinematicsPOE::Vec6;

// Each row: [alpha(deg), a(m), theta_offset(deg), d(m)]
Eigen::Matrix<double, 6, 4> mdh;
mdh <<  0,     0,      0,   0.176,
      -90,     0,    -90,   0.0,
        0,   0.30,     0,   0.0,
       90,     0,    180,   0.3,
      -90,     0,    -90,   0.0,
      -90,     0,     90,   0.1925;

RobotKinematicsPOE robot(mdh);   // derives M and the screw axes from the DH table

Vec6 q_min = Vec6::Constant(-2.0 * M_PI);
Vec6 q_max = Vec6::Constant( 2.0 * M_PI);
robot.setJointLimits(q_min, q_max);
```

**Units:** `alpha` and `theta_offset` are in **degrees**; `a` and `d` are in **metres**.
All joint angles handled by the API (`setJointRad`, `getJointRad`, IK results) are in **radians**.

### 2. Forward kinematics and Jacobians

```cpp
Vec6 q = Vec6::Zero();
robot.setJointRad(q);

Eigen::Matrix4d T  = robot.forward_POE();      // uses the internal q_rad_
Eigen::Matrix4d T2 = robot.forward_POE(q);     // explicit argument overload

RobotKinematicsPOE::Mat6 Js = robot.computeSpaceJacobian(q);
RobotKinematicsPOE::Mat6 Jb = robot.computeBodyJacobian(q);

Eigen::Vector3d p     = robot.getPosition();
Eigen::Vector3d euler = robot.getEulerZYX();   // yaw, pitch, roll
Eigen::Quaterniond quat = robot.getQuaternion();
```

### 3. Inverse kinematics

```cpp
RobotKinematicsPOE::IKOptions opt;          // sensible defaults in the constructor
opt.mode              = RobotKinematicsPOE::IKMode::Continuous;  // or GlobalSearch
opt.max_iter          = 200;
opt.pos_tol           = 1e-7;
opt.ang_tol           = 1e-6;
opt.enable_joint_limit = true;
opt.print_every       = 0;

Vec6 q_seed = Vec6::Zero();
Vec6 q_out;
int  iters = 0;

// Numerical DLS
bool ok = robot.solveIK(T_target, q_seed, q_out, opt, iters);

// Closed-form solver: returns all branches through the optional 4th argument
std::vector<RobotKinematicsPOE::AnalyticIKSolution> all;
bool ok_analytic = robot.solveIKAnalytic(T_target, q_seed, q_out, &all);
```

`AnalyticIKSolution` carries the joint vector plus per-branch metadata: `pos_err`, `ang_err`,
`within_limits`, `wrist_singular`, and the chosen `shoulder_branch` / `elbow_branch` /
`wrist_branch` indices — useful when you want to keep an arm configuration across a motion instead
of jumping between redundant solutions.

`IKMode::GlobalSearch` seeds from a spread of initial guesses for reachability checks;
`IKMode::Continuous` keeps the joint values continuous for trajectory tracking and should be fed the
previous solution as the seed.

### 4. S-curve trajectory

```cpp
#include "SCurveInterpret.h"
#include "scurve_export.h"

SCurveInterpret s;
s.x0 = 0.0;  s.xe = 0.5;     // start / end position
s.v0 = 0.0;  s.ve = 0.0;     // start / end velocity
s.vm = 1.0;                  // velocity limit
s.am = 5.0;  s.dm = 5.0;     // acceleration / deceleration limits
s.jm = 50.0;                 // jerk limit

s.interpolate();             // plans the phase times; returns < 0 on failure

double T = s.TotalTime();
double x = s.x(0.1), v = s.v(0.1), a = s.a(0.1), j = s.j(0.1);

export_scurve_csv(s, "profile.csv", 1e-3);   // columns: t,x,v,a,j
```

---

## Demo and benchmark

`main.cpp` calls `main_test()` in `src/test.cpp`, which configures the 6-axis arm shown above
(all joints limited to ±2π, sampled uniformly over the same range) and runs two suites:

1. **Analytic global IK** — 1000 random reachable poses, each solved from a zero seed.
2. **Analytic continuous trajectory IK** — 50 trajectories × 200 points, each point seeded from the previous solution.

Tolerances for a case to count as successful: `1e-6 m` position and `1e-4 rad` orientation.

Example output on a recent run (GCC 11.4, Release):

```
================ Analytic Global IK Test Summary ================
total cases                : 1000
success cases              : 1000 (100.000000%)
average time               : 0.005580 ms
max time                   : 0.032290 ms
average iterations         : 8
average position error(ok) : 0.000000 m
average angular error(ok)  : 0.000000 rad
```

The numerical-IK comparison suites (`runGlobalIKTest`, `runContinuousTrajectoryIKTest`) are already
written but wrapped in `#if 0` at the end of `main_test()`; flip that to `#if 1` to benchmark the DLS
solver on the same data sets.

---

## API overview (`RobotKinematicsPOE`)

| Group | Methods |
| --- | --- |
| Construction | `RobotKinematicsPOE(dh_matrix)`, `buildPOEFromDH()` |
| State | `setJointRad()`, `getJointRad()`, `setJointLimits()`, `getJointMin/Max()` |
| Forward | `forward_POE()`, `forward_POE(q)`, `forward_DH_Zero()` |
| Jacobian | `computeSpaceJacobian()`, `computeBodyJacobian()`, both with and without an explicit `q` |
| Numerical IK | `inverseIK(T, seed, q_out, opt, iters)`, `solveIK(...)` |
| Analytic IK | `solveIKAnalytic()`, `solvePosition123()`, `solveWrist456()`, `computeWristCenter()`, `pickBestSolution()` |
| Pose queries | `getPosition()`, `getEulerZYX()`, `getQuaternion()`, `getFlange()` |
| Utilities | `MatrixLog6()`, `MatrixExp6()`, `Adjoint()`, `jointDistance()` |

Two smaller legacy classes are kept alongside it: `RobotKinematics` (DH forward kinematics plus a
compact DLS IK with a configurable `IKOptions`) and `RobotKinematics_1` (velocity-level interface
with Jacobian assembly, diagonal rotation transforms and wrench adjoint transforms).

---

## Notes and limitations

- The analytic solver is written for a **spherical-wrist 6R** arm with the geometry implied by the
  demo DH table. Other kinematic families will be routed to the numerical fallback rather than
  producing wrong answers.
- When no closed-form branch passes validation, `solveIKAnalytic()` prints a notice and delegates to
  the numerical solver, so a `true` return does not guarantee the analytic path was used. Pass
  `all_solutions` if you need to know which branches were actually found.
- Continuous-trajectory tracking can still lose accuracy when a solution crosses a branch boundary;
  keeping the previous solution as the seed (as the benchmark does) is the intended mitigation.
- `print_every = 0` disables per-iteration logging. The iteration trace is useful when debugging a
  specific pose but dominates runtime in benchmarks.

---

## References

- K. M. Lynch, F. C. Park, *Modern Robotics: Mechanics, Planning, and Control* — product of
  exponentials, space/body Jacobians, `MatrixLog6`.
- J. J. Craig, *Introduction to Robotics: Mechanics and Control* — modified DH convention.
- Standard 7-phase jerk-limited motion profile (Biagiotti & Melchiorri, *Trajectory Planning for
  Automatic Machines*).

---

## License

No license file is currently included in this repository. Add one before distributing or reusing the
code outside its original context.
