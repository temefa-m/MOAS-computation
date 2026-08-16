# MOAS Computation in MATLAB

A clean MATLAB script comparing two classic ways to compute the Maximal Output Admissible Set for discrete-time linear systems under constraints:

1. Vertex Approach (V-rep): Tracks and updates polygon vertices at each time step.
2. Half-Space Approach (H-rep / LP): Uses Linear Programming (`linprog`) to detect when new boundary planes become redundant.

Both methods run in a single script and plot side-by-side results so you can easily compare their convergence ts.

---

### Quick Start

1. Clone or download this repo:
   ```bash
   git clone https://github.com/temefa-m/MOAS-Computation-MATLAB.git
   ```
2. Open MATLAB and run:
   ```matlab
   MOASwithTwoRep.m
   ```

> **Note:** Requires MATLAB with the **Optimization Toolbox** (for `linprog`).