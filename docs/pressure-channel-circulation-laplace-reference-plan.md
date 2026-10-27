# Continuous linear transmission-line reference follow-up

Freeze before evaluation. Both the original 64/128-cell and separately planned
512/1024-cell references failed their unchanged instantaneous 1D port-flow
convergence gates. Preserve those failures and their audits. Evaluate the same
linear continuum vessel using the exact Laplace-domain transmission-line
admittance for its linearized pressure/flow equations and resistive endpoints,
combined with the same modal Stokes channel, direct 0D resistance and reservoir
compliances. Zero initial 1D perturbation and zero channel flow are required.
Derive the two-port admittance independently of either spatial discretization.
Obtain time samples by the Fourier-series inverse Laplace algorithm with Euler
summation, following [Abate and Whitt](https://www.columbia.edu/~ww2040/FourierSeries1992.pdf).
This is another linear approximation, not a nonlinear or clinical reference.

Before comparison to any new lattice case: test the inversion against constant,
exponential, sinusoidal and delayed-step functions at the specified phase times,
including times before and after the vessel's round-trip wave arrival. Require
absolute error <=1e-5 in each dimensionless function. Compare inverse settings
(A=18.4, n=64, m=48), (A=22, n=128, m=64) and (A=22, n=192, m=96); require
normal-to-fine maximum normalized pressure/channel-flow/vessel-flow difference
<=0.002 and fine-to-finer difference <=1e-5 and <=normal-to-fine. Compare 32
and 64 channel modes at the finer inversion with the original <=0.002 limit.
Check linearized reservoir-plus-vessel volume drift <=1e-12 m³. With vessel
and 0D resistor disabled, independently compare the resulting 64-mode channel
and reservoir pressures and midpoint flow to the prior converged isolated-
reservoir reference within 1e-6 normalized. Record both failed finite-volume
references and compare their 1024-cell samples as diagnostics only; they do not
become accepted by agreement.

Freeze and independently audit the transform algebra and saved values before
running the originally planned 12³/24³ lattice study. Only a reference meeting
all gates and a separate audit permits that study; preserve and report any
failure without changing tolerances. Use <=120 s and <=2 GiB per process,
1800 s overall and 1 GiB output. This does not establish nonlinear, anatomical,
clinical or general coupling validity.
