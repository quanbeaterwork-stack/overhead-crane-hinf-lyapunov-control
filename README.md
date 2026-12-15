# Online H-Infinity Optimal & Bounded Anti-Swing Control for Overhead Cranes

Nonlinear and optimal control research for 2D/3D underactuated overhead crane systems (**HCMUT Project 1 — Grade 9.0/10 A** & **Project 2**).

## Key Contributions
- **Online Synchronous 3-NN $\mathcal{H}_\infty$ Optimal Control (8-State 3D Crane):**
  - Implemented simultaneous Critic–Actor–Disturbance neural network learning (25 basis functions) under unmatched wind disturbances (`k(e)d`).
  - Verified $\mathcal{L}_2$-gain attenuation ($\gamma_{\mathrm{eff}} = 3.71\text{--}4.51 \le \gamma = 12.0$) across 3 wind scenarios, keeping peak payload sway below `8.7°` with `0.149%` Nash saddle-point consistency error.
  - Coupled with a **SolidWorks** 3D CAD model and MATLAB visualization GUI.
- **Bounded Energy-Based Anti-Swing Control with Input Saturation (2D Crane):**
  - Constructed a bounded Lyapunov candidate function guaranteeing asymptotic stability under strict force constraints ($|F| \le F_{\max}$) with smooth saturation functions and PSO tuning.
