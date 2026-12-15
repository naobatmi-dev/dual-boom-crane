# Dual Boom Crane

**Two cranes. One suspended beam. Reproducible MATLAB–MuJoCo comparisons.**

This research prototype separates two questions: can a pair of booms find a geometrically feasible path, and how do independent simulation implementations compare when the suspended beam and cables move? The MATLAB planner searches six independent coordinates with A*, refines intermediate configurations with CHOMP, and rechecks the resulting path. The MuJoCo scenes and separate dynamics benchmarks expose cable-length, tension and solver-step effects.

| Benchmark | Configuration | Checks passed |
| --- | --- | ---: |
| Fixed-length | Baseline | 305 / 385 |
| Fixed-length | Matched model | 385 / 385 |
| Variable-length | 1 ms step | 466 / 480 |
| Variable-length | 0.5 ms step | 475 / 480 |
| Variable-length | 0.25 ms step | 480 / 480 |

Counts are from the included `metrics.csv` files against configured tolerances, not success rates for real lifts. A geometry check does not certify dynamic feasibility. This repository is for research simulation, not lift planning or operational use.

![MATLAB and MuJoCo comparison for a seeded trajectory](benchmark_variable/output/plots/seed_1981.png)

## Quick start

From the repository root in MATLAB R2025a:

```matlab
[path, info] = run_case(3, false);
results = verify_astar_chomp();
```

To open a MuJoCo scene, use Python with NumPy, GLFW and MuJoCo installed:

```sh
python mujoco/view_dual_crane.py mujoco/dual_crane_case_1.xml
```

To regenerate benchmarks on Windows, put `matlab.exe` and `python.exe` on PATH. The benchmark used MuJoCo 4.0.1. Python also needs Matplotlib and ReportLab. Run the fixed-length suite first; the variable-length report uses baseline data from it.

```powershell
.\benchmark_amc\run.ps1
.\benchmark_variable\run.ps1
```

## Repository guide

- `+planner/`, `+kinematics/`, `+validation/`: search, geometry and collision checks.
- `mujoco/`: three MJCF scenes and an interactive viewer.
- `benchmark_amc/`: fixed-length comparison, including baseline and matched models.
- `benchmark_variable/`: variable-length simulation, seeded trajectories and cable slack/retension cases.
- Each benchmark's `output/` contains recorded machine-readable results and plots.

Coordinates: `[theta1, phi1, l1, theta2, phi2, l2]`. In the MATLAB planner, theta is slew and phi is boom elevation (radians); cable lengths are metres. See the simulation scripts for interface conversions.

Reference: Liu et al., [IEEE Access, DOI 10.1109/ACCESS.2024.3366900](https://doi.org/10.1109/ACCESS.2024.3366900). The paper itself is not included.

