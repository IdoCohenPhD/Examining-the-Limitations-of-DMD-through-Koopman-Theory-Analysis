# Examining the Limitations of DMD through Koopman Theory Analysis

Code repository for the toy example in **["Latent Modes of Nonlinear Flows: A Koopman Theory Analysis"](https://doi.org/10.1017/9781009323826)**
by [Ido Cohen](https://idoc.webgr.technion.ac.il/) and [Guy Gilboa](https://guygilboa.net.technion.ac.il/),
Technion – Israel Institute of Technology. Published by *Cambridge University Press*, 2023.
[Download](https://github.com/IdoCohenPhD/Examining-the-Limitations-of-DMD-through-Koopman-Theory-Analysis/archive/refs/heads/main.zip)

This work binds the existence of Koopman eigenfunctions (KEFs), the geometry of the dynamics, and the validity of
Dynamic Mode Decomposition (DMD) into one coherent theory. Viewing the dynamics as a curve in the state space allows us to
formulate an existence condition for KEFs and their multiplicities. These conditions lay the foundations for system
reconstruction, global controllability, and observability for nonlinear dynamics.

DMD can be interpreted as a finite-dimensional approximation of the Koopman Mode Decomposition (KMD). However, this method
is limited to the case where the KEFs are linear combinations of the observations. We examine the limitations of DMD through
the analysis of Koopman theory, and propose a new mode decomposition technique based on the typical time profile of the
dynamics. An overcomplete dictionary of decay profiles is used to sparsely represent the dynamics. This analysis is also
valid in the full continuous setting of Koopman theory, which is based on variational calculus.

We demonstrate applications of this analysis, such as finding KEFs and their multiplicities, calculating the KMD,
dynamics reconstruction, global linearization, and controllability.

---

## The toy example

**Dynamics.** Two spatial modes $`v_1, v_2`$ (box functions on 100 grid points) decay **linearly** in time,
each until it vanishes:

```math
u(x,t) = v_1(x)\,\bigl(1 - \lambda_1 t\bigr)_+ + v_2(x)\,\bigl(1 - \lambda_2 t\bigr)_+ ,
\qquad \lambda_1 = \tfrac{1}{30},\ \lambda_2 = \tfrac{1}{10},\ t \in [0, 50] .
```

Linear decay with finite extinction times is typical of nonlinear flows such as the total-variation flow.

<p align="center"><img src="images/dynamics.png" width="900" /></p>
<p align="center"><em>The two reference modes and the dynamics u(x,t).</em></p>

### 1. DMD fails

With snapshot matrices $`X = [u_0, \dots, u_{M-1}]`$ and $`Y = [u_1, \dots, u_M]`$, rank-2 DMD projects onto the leading
left singular vectors $`U_r`$ of $`X`$, fits a linear operator, and reconstructs with exponential time profiles:

```math
C_x = U_r^{\top} X, \quad C_y = U_r^{\top} Y, \quad
F = C_y C_x^{\top} \bigl(C_x C_x^{\top}\bigr)^{-1} = W \mathrm{diag}(\mu) W^{-1},
```

```math
\phi = U_r W, \qquad \hat u(t_k) = \sum_{i=1}^{2} \alpha_i\, \phi_i\, \mu_i^{\,k} .
```

Exponential profiles $`\mu_i^{\,k}`$ cannot represent linear decay to zero. The DMD modes are complex and mix the two boxes,
and the reconstruction has errors of about $`0.2`$:

<p align="center"><img src="images/dmd_failure.png" width="900" /></p>
<p align="center"><em>Top: real and imaginary parts of the two DMD modes (blue) against the reference modes (dashed). Bottom: DMD reconstruction and its error.</em></p>

### 2. Sparse decomposition with a dictionary of decay profiles

Instead of exponentials, the dynamics are represented with an **overcomplete dictionary of linear-decay profiles**

```math
a_j(t) = \Bigl(1 - \frac{t}{j}\Bigr)_+ , \qquad j = 1, \dots, 40 ,
```

stacked as the rows of $`A`$. The spatial modes $`V`$ are found by the Lasso problem

```math
\min_{V}\ \tfrac{1}{2} \lVert U - V A \rVert_F^2 + \lambda \lVert V \rVert_1 , \qquad \lambda = 0.15 ,
```

where $`U`$ is the matrix of all snapshots. Atoms are then pruned one at a time, removing the atom whose mode has the
smallest norm and refitting $`V = U A^{\top} (A A^{\top})^{-1}`$, until the smallest set of atoms with the lowest error remains.
The figures produced by the script show that the two correct modes are recovered, with decay profiles that vanish at
$`t = 10`$ and $`t = 30`$, and that the reconstruction error is at machine precision, about $`10^{-15}`$:

<p align="center"><img src="images/sparse_decomposition.png" width="750" /></p>
<p align="center"><em>Top: recovered modes (blue) against the reference modes (dashed). Bottom: reconstruction and its error (scale 10<sup>-16</sup>).</em></p>

### 3. Koopman eigenfunctions

From the recovered modes, the time profile of each mode is $`c(t) = (V^{\top} V)^{-1} V^{\top} u(t)`$, and the script forms

```math
\phi_i\bigl(u(t)\bigr) = \exp\bigl(1 - c_i(t)\bigr) .
```

While mode $`i`$ is alive, $`c_i(t) = 1 - \lambda_i t`$, so $`\ln \phi_i = \lambda_i t`$ grows linearly and
$`\phi_i(u(t)) = e^{\lambda_i t}`$ evolves like a Koopman eigenfunction with eigenvalue $`\lambda_i`$.
It stays constant after the mode's extinction time $`1/\lambda_i`$:

<p align="center"><img src="images/koopman_eigenfunctions.png" width="800" /></p>

---

## Requirements

- MATLAB. The code was implemented with MATLAB R2018b.
- `mexLasso`, a Lasso solver from the SPAMS toolbox. The included `mexLasso.mexw64` is compiled for 64-bit Windows.
  On Linux or macOS, install SPAMS and make sure its `mexLasso` is on the MATLAB path.

## Directory tree

```
Examining-the-Limitations-of-DMD-through-Koopman-Theory-Analysis
├── LinearDecay_EigenFunctional.m   # full toy experiment: dynamics, DMD, sparse decomposition, Koopman eigenfunctions
├── mexLasso.mexw64                 # Lasso solver (64-bit Windows binary)
├── write_pdf_New_Image.m           # helper that saves figures as PDF
├── *.pdf                           # figures produced by the script
└── images/                         # figures used in this README (made from the PDFs)
```

## Run algorithm

```matlab
LinearDecay_EigenFunctional
```

The script saves its figures as PDF files in the current folder via `write_pdf_New_Image`, which builds the path with a
Windows separator (`\`). On Linux or macOS, comment out those calls or change the separator to `filesep`.

## Runtime

Not enough to make a coffee.

## Citation

If you find our work useful, please cite:

```bibtex
@book{cohen2023latent,
  title     = {Latent Modes of Nonlinear Flows: A Koopman Theory Analysis},
  author    = {Cohen, Ido and Gilboa, Guy},
  publisher = {Cambridge University Press},
  year      = {2023},
  doi       = {10.1017/9781009323826}
}
```

For background on sparse representations, see M. Elad, *Sparse and Redundant Representations: From Theory to Applications
in Signal and Image Processing*, Springer, 2010.

Feel free to open issues here or contact us via the e-mail on my personal page.
