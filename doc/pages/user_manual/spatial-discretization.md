title: Spatial Discretization
---

`HORSES3D` uses a high-order discontinuous Galerkin Spectral Element (DGSEM) method. As part of the numerical method, several options of volume and surface discretization options can be selected. Some options are only available in certain solvers.

| Keyword | Description | Default value |
|---------|-------------|---------------|
| Discretization nodes | *CHARACTER*: Node type to use in the solution. Options are: <br> - Gauss <br> - Gauss-Lobatto | 'Gauss' |
| Inviscid discretization | *CHARACTER*: DG discretization of inviscid fluxes. Options are: <br> - Standard <br> - Split-Form | 'Standard' |
| Averaging | *CHARACTER*: Type of averaging function to use in numerical fluxes and split-forms (if in use). Options are: <br> - Standard <br> - Morinishi <br> - Ducros <br> - Kennedy-Gruber <br> - Pirozzoli <br> - Entropy conserving <br> - Chandrasekar <br> - Ranocha (only for compressible Navier–Stokes, not including RANS) <br> - Shima (only for compressible Navier–Stokes, not including RANS) <br> - De Michele-Coppola (only for compressible Navier–Stokes, not including RANS) <br> - De Michele-Coppola harmonic (only for compressible Navier–Stokes, not including RANS) <br> - De Michele-Coppola geometric (only for compressible Navier–Stokes, not including RANS) <br> - Pirozzoli harmonic (only for compressible Navier–Stokes, not including RANS) <br> - Skew-symmetric 1 (only for Incompressible Navier–Stokes) <br> - Skew-symmetric 2 (only for Incompressible Navier–Stokes) | -- |
| Averaging series order | *INTEGER*: Truncation order \(N\) of the series in the averagings De Michele-Coppola and De Michele-Coppola harmonic, from 0 to 20. It has no effect with the others. | 2 |
| Viscous discretization | *CHARACTER*: Method for viscous fluxes. Options are: <br> - BR1 <br> - BR2 <br> - IP | 'BR2' |
| Riemann solver | *CHARACTER*: Riemann solver for inviscid fluxes. Options are: <br> - Central <br> - Roe (Only for compressible Navier–Stokes) <br> - Standard Roe (Only for compressible Navier–Stokes) <br> - Roe-Pike (Only for compressible Navier–Stokes) <br> - Low dissipation Roe (Only for compressible Navier–Stokes) <br> - Lax-Friedrichs (Only for compressible and Incompressible Navier–Stokes) <br> - ES Lax-Friedrichs (Only for compressible Navier–Stokes, not including RANS) <br> - u-diss (Only for compressible Navier–Stokes, not including RANS) <br> - Rusanov (Only for compressible Navier–Stokes) <br> - Matrix dissipation (Only for compressible Navier–Stokes) <br> - Viscous NS (Only for compressible Navier–Stokes, not including RANS) <br> - Exact (Only for Incompressible Navier-Stokes, and Multiphase) | **Mandatory keyword** |

### Kinetic energy and pressure equilibrium preserving averagings

In the compressible Navier-Stokes solver, the averaging defines the two-point flux of the volume terms of the split-form, and the central part of all the Riemann solvers except Roe and Rusanov, which do not use it.

The averagings Ranocha, Shima, De Michele-Coppola (three variants) and Pirozzoli harmonic preserve the kinetic energy and the pressure equilibrium: where the velocity and the pressure are constant, they remain constant while the density is transported. With \(\{a\}=(a_L+a_R)/2\), the flux in the direction \(\boldsymbol{n}\) is:

\[
\begin{aligned}
f_{\rho} &= \bar{\rho}\,\{v_n\}, \\[6pt]
f_{\rho \boldsymbol{v}} &= f_{\rho}\,\{\boldsymbol{v}\} + \{p\}\,\boldsymbol{n}, \\[6pt]
f_{\rho E} &= f_{\rho}\left(\bar{e} + \tfrac{1}{2}\,\boldsymbol{v}_L\cdot\boldsymbol{v}_R\right) + \tfrac{1}{2}\left(p_L\,v_{n,R} + p_R\,v_{n,L}\right),
\end{aligned}
\]

where \(v_n=\boldsymbol{v}\cdot\boldsymbol{n}\), and the means of the density, \(\bar{\rho}\), and of the internal energy \(e=p/((\gamma-1)\rho)\), \(\bar{e}\), depend on the averaging:

| Averaging | \(\bar{\rho}\) | \(\bar{e}\) | Conserves entropy |
|-----------|----------------|-------------|-------------------|
| Ranocha [1] | \(\rho^{log}\) | \(1/(1/e)^{log}\) | Yes |
| Shima [1] | \(\{\rho\}\) | \(\{p\}/((\gamma-1)\{\rho\})\) | No |
| De Michele-Coppola [2] | \(\{\rho\}/S_N(\hat{\rho})\) | \(e^{H}\,S_N(\hat{e})\) | As \(N\) increases |
| De Michele-Coppola harmonic [3] | \(\rho^{H}\,G_N(\hat{\rho})/S_N(\hat{\rho})\) | \(\{e\}\,S_N(\hat{e})/G_N(\hat{e})\) | As \(N\) increases |
| De Michele-Coppola geometric [2] | \(\sqrt{\rho_L\rho_R}\) | \(\sqrt{e_L e_R}\) | No |
| Pirozzoli harmonic [3] | \(\rho^{H}\) | \(f_{\rho E}=f_{\rho}\,\{E+p/\rho\}\) is used instead | No |

Here, \(a^{log}=(a_R-a_L)/(\ln a_R-\ln a_L)\) is the logarithmic mean, \(a^{H}=2a_La_R/(a_L+a_R)\) the harmonic mean, \(\hat{a}=(a_R-a_L)/(a_R+a_L)\), \(S_N(x)=\sum_{n=0}^{N}x^{2n}/(2n+1)\) and \(G_N(x)=\sum_{n=0}^{N}x^{2n}\). The order \(N\) is set with `averaging series order`.

With these averagings, except Ranocha, the Riemann solvers Standard Roe, Roe-Pike, Low dissipation Roe and Matrix dissipation use the same eigenvalue for the dissipation of both acoustic waves, \(|v_n|+c\), where \(c\) is the speed of sound [4].

References:

1. H. Ranocha and G.J. Gassner, *Preventing pressure oscillations does not fix local linear stability issues of entropy-based split-form high-order schemes*, Communications on Applied Mathematics and Computation, 2021. [arXiv:2009.13139](https://arxiv.org/abs/2009.13139)
2. C. De Michele and G. Coppola, *Asymptotically entropy-conservative and kinetic-energy preserving numerical fluxes for compressible Euler equations*, Journal of Computational Physics, 2023. [arXiv:2307.10918](https://arxiv.org/abs/2307.10918)
3. C. De Michele and G. Coppola, *Novel pressure-equilibrium and kinetic-energy preserving fluxes for compressible flows based on the harmonic mean*, Journal of Computational Physics, 2024. [arXiv:2407.03299](https://arxiv.org/abs/2407.03299)
4. P. Chandrashekar, *Kinetic energy preserving and entropy stable finite volume schemes for compressible Euler and Navier-Stokes equations*, Communications in Computational Physics, 2013. [arXiv:1209.4994](https://arxiv.org/abs/1209.4994)



