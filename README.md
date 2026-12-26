# Static and Dynamic Aeroelastic Analysis of a Strut-Braced Wing

MATLAB model that computes how the chordwise attachment of a strut changes the divergence, aileron reversal, flutter and gust response of a cantilever wing, using the Ritz-Galerkin method.

![Flutter and divergence speed against strut position](docs/flutter_vs_strut_position.png)

*Flutter speed (blue) and divergence speed (red, dashed) against the strut attachment $`x_B`$, measured from the elastic axis and positive towards the trailing edge. The shaded area is the stable range. Flutter drops from 70 m/s with the strut at the leading edge to 39.6 m/s at $`x_B`$ of about 0.08 m. The blue curve jumps near $`x_B`$ = 0.27 m: beyond it the first flutter found is at about 111 m/s, above the divergence speed, so divergence occurs first.*

## Problem

A rectangular wing (span 14 m, chord 1 m) is clamped at the root and braced by a strut that reaches it at midspan, at 15° to the span axis. The elastic axis is at mid-chord, and an aileron covers the outer 2.5 m. The dynamic study adds the distributed wing mass, with the centre of gravity 0.15 m behind the elastic axis, and a 100 kg tank modelled as a point mass, 2.69 m from the root and 1.25 m below the elastic axis.

Assumptions: linear beam in bending and torsion, strip aerodynamics (steady in the static study, quasi-steady in the dynamic one), massless strut.

Requirements set by the assignment:
- relative change below $10^{-3}$ on the first bending and torsion frequencies as shape functions are added;
- a structural change that raises the divergence pressure by at least 40 % and adds as little mass as possible, with the aerodynamic design unchanged.

## Approach

1. Bending and twist are expanded in polynomial shape functions that satisfy the clamped root.
2. The strut becomes a vertical spring of 924 kN/m acting on the displacement of the attachment point, $w - x_B\theta$. This term couples bending and torsion.
3. Divergence and reversal pressures come from the static equations: in closed form or as eigenvalues.
4. Flutter and divergence speeds come from the eigenvalues of

$$M\ddot{q} - C_a(U)\dot{q} + \left[K - K_a(U)\right]q = 0$$

where $q$ collects the bending and torsion coordinates, $M$ and $K$ are the structural mass and stiffness matrices (strut and tank included), $C_a$ and $K_a$ are the aerodynamic damping and stiffness matrices, and $U$ is the airspeed. The airspeed is swept in 0.1 m/s steps for 100 strut positions.

5. The gust analyses use the same equations in state-space form: time response to a step gust, and a Lyapunov equation for the variance under white noise.

## Results

$N$ is the number of shape functions per degree of freedom. The dynamic results use 6 for bending and 4 for torsion.

| Quantity | Value | Conditions and requirement |
|---|---|---|
| Flutter speed, strut at the leading edge | 70.0 m/s | $x_B$ = -0.5 m |
| Minimum flutter speed | 39.6 m/s | $x_B$ about 0.08 m |
| First bending frequency | 2.89 Hz | change 1.4e-4 at $N$ = 6, required < 1e-3 |
| First torsion frequency | 7.06 Hz | change 8.6e-4 at $N$ = 4, required < 1e-3; see Limitations |
| Divergence pressure | 15.6 kPa | $x_B$ = -0.1 m, strut at 15°, $N$ = 5 |
| Divergence pressure, strut at 26° | 22.2 kPa (+42 %) | required ≥ +40 %; strut mass from 28.8 to 17.0 kg, assuming aluminium |
| Root bending moment, 1 m/s step gust | peak 3947 Nm, steady 1206 Nm | 52.5 m/s, strut at the leading edge; not converged, see Limitations |

The 26° angle is the first whole degree that meets the +40 % target. The wall-side strut joint stays fixed, so the attachment on the wing moves inboard from 7.0 to about 3.9 m. It is not a minimum-mass design: steeper angles up to 40° also meet the target with a shorter strut.

With the strut at 15° and $x_B$ = -0.1 m, the dynamic model reaches flutter at about 46 m/s, well before divergence at about 160 m/s. The effect of the 26° angle on flutter was not computed.

![Wing deflection and twist with and without the strut](docs/wing_deflection.png)

*Deflection (top) and twist (bottom) along the span for 10° of aileron at 3898 Pa, $`N`$ = 1, strut at $`x_B`$ = -0.1 m. The strut reduces tip deflection from 0.451 to 0.068 m and tip twist from 1.42° to 0.35°. With $`N`$ = 1 these values are underestimated.*

![Root bending moment after a step gust](docs/gust_step_response.png)

*Root bending moment after a 1 m/s step gust at 52.5 m/s. The values are not converged (see Limitations).*

## How to run

Tested with MATLAB R2025b on macOS. The static study needs base MATLAB only; the dynamic study needs the Control System Toolbox. From the repository folder, in the MATLAB command window:

```matlab
cd static
static_aeroelasticity    % about 36 s, 8 figures
cd ../dynamic
main                     % about 27 s, 5 figures
```

The times include MATLAB start-up. Both scripts clear the workspace, close open figures and print a summary of the results in the command window.

## Repository structure

```
static/static_aeroelasticity.m   divergence, aileron effectiveness and reversal, strut angle
dynamic/main.m                   input data and sequence of the dynamic analyses
dynamic/StrutBracedWing.m        class with the matrices and the analysis methods
dynamic/plot_*.m                 one plotting function per analysis
docs/                            figures used in this page and submitted reports
```

## Limitations

- **Torsion is not converged.** Its frequency change is 8.6e-4 at $N$ = 4 but rises to 1.3e-2 at $N$ = 5 and is 4.5e-3 at $N$ = 6. The bending change is not monotonic either. The assignment asks for the smallest $N$ below the tolerance, so the dynamic results carry this error.
- **Several static results are indicative.** Divergence against $x_B$, aileron effectiveness, reversal and the deformed shapes use $N$ = 1. At $x_B$ = -0.1 m this overestimates the divergence pressure by 21 % compared with $N$ = 10. That figure applies to divergence only: the reversal pressure is not converged and its error is much larger.
- **The root bending moment is not converged.** It is recovered from the root curvature, changes with the number of shape functions and, even with the functions used here, does not satisfy global equilibrium accurately. The gust moments are therefore indicative. This also affects the white-noise variance.
- **Aerodynamics are quasi-steady**, as set by the assignment, without wake or apparent-mass effects. The incidence due to wing motion is evaluated at the aerodynamic centre instead of the three-quarter chord point, and the flutter speeds depend on this choice.
- **Structure:** there is no structural damping, and strut buckling and strut loads are not checked.

## Context

Individual coursework for Structural Dynamics and Aeroelasticity, academic year 2025/2026. The course provided the problem statement and the parameter values; the model and all the code are by Edoardo De Marchi.

The submitted reports are available for the [static](docs/report_static.pdf) and [dynamic](docs/report_dynamic.pdf) studies. Where they differ from this page, this page is correct. In particular:

- the 26° strut angle is the first whole degree that meets the target, not an optimum;
- torsion, the reversal pressure and the root bending moment are not converged;
- divergence does not always precede aileron reversal: with the strut at the leading edge, the $N$ = 1 model gives no divergence, so reversal comes first;
- the power spectral density plot does not validate the variance from the Lyapunov equation.

Released under the [MIT License](LICENSE).
