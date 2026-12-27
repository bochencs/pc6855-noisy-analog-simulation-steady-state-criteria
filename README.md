# PC-6855: Fixed-Time Obstructions and Sharp Geometric Criteria for Noisy Analog Simulation of Many-Body Steady States

- **Problem**: PC-6855 (*Certified analog simulation of steady states without a size-independent relaxation bound*)
- **Author**: Bo Chen (University of Hong Kong, `bochencs`)
- **AI Assistance**: GPT-6 series (`trace/session_trace.jsonl`, `AI_TRAJECTORY.md`)

## Main Results

1. **Exact fixed-time obstruction (`PROOF.md`, `HEISENBERG.md`, `paper.pdf`)**:
   For geometrically local qubit exchange-and-reset Lindbladians on any finite connected subgraph of $\mathbb{Z}^d$ with a unique faithful product stationary state and bulk rates independent of system size, a single static local coherent perturbation keeps the measured spin unbiased at every physical readout time from a maximally mixed system and vacuum ancillas. In `HEISENBERG.md`, a primitive homogeneous isotropic Heisenberg chain with a single boundary reset realizes the obstruction from any computational-basis product input (including $|0\cdots 0\rangle$) using errors confined strictly to system bonds.
2. **Necessary and sufficient geometric criterion in $d = 1, 2$ (`PROOF.md`)**:
   Characterizes exactly when uniform noisy readout succeeds versus fails for the local exchange-and-reset class in dimensions $d = 1$ and $d = 2$.
3. **All-dimensional sharp criterion via discounted survival lifetime (`SHARP.md`, `STATIC.md`)**:
   In every fixed spatial dimension $d$ and for arbitrary reset sets and bounded positive rates, establishes matching quantitative bounds controlled by the discounted survival lifetime $h_o(\eta) = \eta \int_0^\infty e^{-\eta t} (e^{tQ}\mathbf{1})_o\,dt$, including static-error worst-case bias lower bounds $\ge c\eta$ in the bounded-lifetime regime (`STATIC.md`).

## Verification

```bash
uv run --with numpy,scipy python3 -B scripts/check.py
shasum -a 256 -c SHA256SUMS
```
