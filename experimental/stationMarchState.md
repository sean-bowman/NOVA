# Station marching: state of play

A record of the plume solver that prescribes its data line, written to be picked up cold. It marches, it is verified against an exact solution, and it has passed the first of four staged references. This document is what works, what does not, and what remains before anything in the package reads it.

The goal it serves: extend the nozzle interior solution past the lip to give the jet boundary and the interior field, on a method that can be held against measurement.

## Why a second solver

`solvePlumeMarch` in `experimental/plumeMarch.py` marches the characteristics themselves and the mesh goes where they take it. It is validated where it survives and it does not survive far. On a uniform parallel exit at Mach 3 it ends at 3.3 lip radii at a jet static pressure ratio of 1.2 on a failed boundary point, and reaches 8.6 at 1.5 carrying 38 per cent mass drift. Both are well inside the envelope where an isentropic net is defensible. A divergent exit, which is every bell contour, stops it after about one shock cell.

Diagnosing why produced a measurement rather than a suspicion. At the point the front-advancing variant stalls on a mildly underexpanded jet, the data line lies within **0.00 degrees** of the first-family characteristic direction over part of its length, the point spacing along it spans **114 to 1**, and the boundary has run to two lip radii while the center line has reached a tenth of one. A data line lying on a characteristic carries no information across itself, so the unit process returns points already on the line and the march ends.

That is what happens when the mesh is allowed to choose the data line.

## What this solver does instead

Stations are planes normal to the axis. The points on each sit at fixed fractions of the local jet radius, and the flow at those prescribed positions is solved by tracing each point's two characteristics back to the previous station and interpolating the state at their feet. The line can never rotate into a characteristic, and resolution is held as the plume opens out.

The compatibility relations and the velocity formulation are imported from `NOVA.plume` rather than transcribed, so the two solvers cannot drift apart on the physics. Only which quantities are known changes: the characteristic march knows the parents and solves for the position, this knows the position and solves for the parents.

Three things follow that the characteristic march does not give:

- the jet boundary is one point per station, so it is an output rather than a reconstruction from scattered nodes
- the interior is a structured grid, station by radial fraction, which contours directly
- a divergent exit stops being a special case, because a station is normal to the axis whatever angle the flow leaves the lip at

The cost is an interpolation at every station, which the characteristic march does not pay.

## Verification against an exact solution

`stationMarchVerification.py` holds the scheme against a spherical source flow, which is an exact solution of the steady isentropic axisymmetric equations. It is the one case where a unit process can be handed known data and its own error measured, rather than inferred from a conservation residual that says a solve is wrong without saying where.

| Process | Observed order |
|---|---|
| interior point, Mach number | 1.98 to 2.00 |
| interior point, flow angle | 1.94 to 1.99 |
| center-line point | 1.98 to 2.00 |
| interior point with its first-family foot reflected through the axis | 1.96 to 1.99 |
| accumulated mass drift over a marched length | 1.00 |

Second order per step over a step count rising as its inverse gives first order in the accumulated error, which is what the last row is. Both fixes recorded below were found with this, not guessed at.

It is a verification and not a validation: it establishes that the discretization solves the equations it claims to, and says nothing about whether those equations describe a real plume.

## Stage 1: uniform parallel exit

Mach 3, gamma 1.2, 81 points across the jet, marched 26 lip radii. The period is measured crest to crest, because lip to first crest is not the wavelength.

| Pe/Pa | crests [lip radii] | period | Prandtl | error | worst mass drift |
|---|---|---|---|---|---|
| 1.05 | 4.150, 11.559, 18.440 | 7.409 | 7.595 | -2.45% | -0.169% |
| 1.20 | 4.492, 12.501, 19.900 | 8.009 | 8.191 | -2.22% | -0.335% |
| 1.50 | 5.097, 14.109, 23.133 | 9.012 | 9.282 | -2.91% | +0.778% |
| 2.00 | 5.901, 16.421 | 10.520 | 10.888 | -3.38% | -0.973% |

Prandtl's length is `NOVA.plume.shockCellLength` on the fully expanded jet diameter and Mach number, which is the reference the characteristic march was held to. Its own docstring records that it runs long against experiment, so a measured period a few per cent under it is the expected sign.

**The characteristic march agrees where it survives.** At Pe/Pa 1.05 over 26 lip radii the two solvers put the first three crests at 4.182, 11.590, 18.473 and at 4.150, 11.559, 18.440, giving periods of 7.408 and 7.409. They differ by 0.01 per cent on the period and by three hundredths of a lip radius on crest position, having been run on different meshes with different unit processes. That is the strongest statement available here, because neither solver informs the other.

**Conservation grid converges at Pe/Pa 1.05 and stalls above it.**

| Points | 1.05 | 1.20 | 1.50 | 2.00 |
|---|---|---|---|---|
| 41 | -0.292% | -0.819% | -1.200% | -1.932% |
| 81 | -0.169% | -0.335% | +0.778% | -0.973% |
| 161 | -0.095% | +0.151% | +0.976% | +1.831% |

At 1.05 the drift falls by a factor near 1.75 per doubling, holding one sign, which is the first order the verification predicts. From 1.2 upward it crosses zero between 81 and 161 points and grows again.

**What stops it converging is a discontinuity forming in the solution.** The steepest radial Mach gradient on each station, taken in units of the local jet radius so the measure does not scale with the grid, sits at x 5.22 to 5.24 lip radii at Pe/Pa 1.5, which is the first boundary crest. Its magnitude at that one location runs 15.7, 44.3 and 102.4 at 41, 81 and 161 points: growth exponents of 1.52 and 1.22 against resolution, trending toward the 1/h of a gradient that has no converged value. At Pe/Pa 1.05 nothing downstream exceeds 1.7 and the largest gradient in the field moves to the lip, where a centered fan is genuinely singular and the station scheme smears it.

So the reflected compression is coalescing, and refining the grid resolves the coalescence more sharply rather than removing it. No isentropic net carries a discontinuity, so no step size or point count recovers conservation there. That is the same ceiling Prandtl's cell length and TR R-6 both put at a pressure ratio of about 2, arrived at a third way, from the solver's own gradients.

**Stage 1 passes at the weak end, and above it the scheme is not the limit.** Grid-converged conservation below a tenth of a per cent, a period within 2.5 per cent of Prandtl, and independent agreement with the characteristic march to 0.01 per cent all hold at Pe/Pa 1.05. At 1.2 to 2.0 the period holds to 3.4 per cent, conservation stalls near one per cent, and the cause is the formulation's assumption rather than its discretization.

## Stage 2: TN D-2327, and why it closes without testing much

The report offers one exact check on this solver and nothing else. It was inherited from the characteristic march's reference list, where TN D-2327 is the transcription source, and the station marcher solves a different problem.

**What it does check, and passes.** The tabulated boundary Mach numbers, 19.70 for the Mj 5.00 nozzle at a jet static pressure ratio of 8143 and 16.38 for Mj 4.79 at 2926, come back as 19.700 and 16.380. Those follow in closed form from the pressure ratio, so what is tested is the pressure ratio convention, which is the most dangerous input error available here: reading `pj/pa` as a stagnation ratio gives 7.78 instead of 19.70 and a plume scale wrong by fifty. Both cases march the full 26 lip radii, with conservation at 4.3 and 5.4 per cent, which does not validate the field.

**What it cannot check.** The tabulated lip turning angles are a closed-form consequence of the Prandtl-Meyer function, and this solver never computes a lip turn: it fixes the boundary Mach number from ambient pressure and solves the boundary angle station by station, which is the reverse. The report's worked leading characteristic, Mach 12.02 at a Prandtl-Meyer angle of 106.92 degrees, belongs to the single-characteristic trace `freeJetLeadingCharacteristic` rather than to any marched field, so comparing against it is a cross-check between two NOVA implementations and not a validation.

**The leading wave arrives slightly early.** At a parallel exit the leading characteristic carries no disturbance and lands on the center line at `1 / tan(mu)`, 2.828 lip radii at Mach 3. The march first moves the center line at 2.773, 2.674, 2.623 and 2.566 lip radii for pressure ratios 1.05, 1.2, 1.5 and 2. The measure records the first station whose axis Mach number has moved by 1e-6, so a stronger jet trips it earlier through the same numerical smearing rather than through a different wave speed: it bounds the scheme's upstream precursor at 2 to 9 per cent of the distance and is not a wave speed error.

**Closed, not passed.** One input check holds and nothing in the report tests the marched field.

## Stage 3: the divergent exit

The test TR R-6 makes falsifiable. Conclusion 1 reads that divergence angle over 0 to 20 degrees has a small effect on the primary wavelength, with a mild decrease attributed to rising shock losses. The characteristic march contradicts it by -24.6 per cent at 5 degrees and -34.3 at 11.

The exit is a conical source flow, which is an exact solution and is what a conical nozzle delivers, run at Pe/Pa 1.05 with the lip held at Mach 3 so only the divergence changes. 81 points, 26 lip radii, period crest to crest.

| Divergence | first crest | period | on parallel | worst mass drift |
|---|---|---|---|---|
| 0 deg | 4.150 | 7.409 | | -0.17% |
| 5 deg | 1.994 | 7.856 | +6.04% | -0.42% |
| 11 deg | 2.003 | 7.723 | +4.24% | +8.47% |
| 14 deg | 2.060 | 7.698 | +3.90% | +11.57% |
| 20 deg | 2.137 | 7.770 | +4.87% | march failed at 15.8 lip radii |

**The period is insensitive to divergence, which is what the experiment says.** The spread over 0 to 20 degrees is +0 to +6 per cent, against -25 to -34 for the characteristic march. The 5 degree point is the one that carries weight on its own, because conservation there is 0.42 per cent: it reads +6.04 per cent where the characteristic march reads -24.6. From 11 degrees up the period still reads within +5 per cent, but a period measured in a solution losing 8 to 12 per cent of its mass is indicative rather than established.

**Most of the characteristic march's disagreement is the measure, not the physics.** Between a parallel exit and 5 degrees the first crest moves from 4.150 to 1.994 lip radii, which is -52 per cent on lip to first crest while the period moves +6. A divergent exit throws the boundary out early without changing the axial period of the wave structure, and the period is what the report measures.

**Conservation degrades with divergence because the compression coalesces earlier.** The steepest radial Mach gradient, in units of the local jet radius, runs 3.19 to 9.61 at 5 degrees and 29.2 to 69.1 at 11 over 41 and 81 points, at a fixed location each time. Both are gradients with no converged value, and the 11 degree one is where conservation stops converging: 5.08 per cent at 41 points against 8.47 at 81. TR R-6 records that increasing divergence sharply reduces the range of pressure ratios over which no Riemann wave forms, which is the same statement. So the solver reaches its ceiling sooner at a divergent exit, for the reason the report gives.

**A constant flow angle across the exit is not an initial condition.** The uniform Mach, uniform angle line the characteristic march was driven with sets a nonzero flow angle at the center line, which symmetry forbids. The station marcher rejects it at the first station for every angle tested, because it enforces the axis condition. The characteristic march accepted it because it never applies that condition to its initial line, so part of its divergent-exit behavior comes from a line that is not a solution of the equations.

**Stage 3 passes at 5 degrees and is open above it.** The insensitivity is reproduced where conservation holds. Extending it needs either a coalescence treatment or an acceptance that the isentropic ceiling falls with divergence, which is what the reference implies.

## Stage 4: TR R-6 table II, and the interior is wrong

**The solver fails its only interior reference, in the way the reference warned it would.** Stages 1 and 3 read the jet boundary and a conservation residual. Neither detects this: mass conservation on the same runs is 0.10 to 0.20 per cent while the center-line wave is over-predicted by 8 per cent of its own amplitude, rising to 11 at the downstream end of the tabulated range.

TR R-6 computed table II for exactly this question. Its stated purpose was to assess how much errors near the axis matter, and its conclusion is that appreciable errors in the characteristic net near the axis, and therefore in the velocity along the axis, may have negligibly small effects upon the boundary shape through the maximum value of `y/r` even for the critical condition of a sonic exit. A solver validated on its boundary is not validated.

The case is a near-sonic exit, Mach 1.0038, at a jet static pressure ratio of 2, solved on an exceptionally dense net carrying a second approximation at every axis point. Fifteen center-line stations are tabulated, from `x/r` 0.0874887 to 0.4325213.

Three checks fix the reading of the table before anything is compared, all from the table itself:

| Check | Tabulated | Recomputed |
|---|---|---|
| exit Mach angle, 1.483530 rad | 85 deg, Mach 1.0038 per the heading | 85.0000 deg, Mach 1.0038 |
| exit velocity ratio | 0.4095466 | 0.4095466, difference 2e-8 |
| first center-line station | 0.0874887 | `1/tan(85 deg)` is 0.0874885 |

The third is the geometric point where the leading characteristic from the lip reaches the axis, which confirms the column identification and the structure of the net at once.

| Points | mass drift | max error, scaled | rms, scaled | max error, V/Vt | rms, V/Vt |
|---|---|---|---|---|---|
| 81 | -0.199% | 11.02% | 7.92% | 1.210% | 0.915% |
| 161 | +0.153% | 10.90% | 7.81% | 1.197% | 0.903% |
| 321 | +0.098% | 10.86% | 7.77% | 1.192% | 0.898% |

Three measures exist and only one of them is honest. Against the velocity ratio the error is small by construction: the center line is undisturbed until the leading characteristic reaches it, and the ratio only moves from 0.4095 to 0.4601 across the whole range, so most of the denominator is a state the scheme never had to compute. Against the local disturbance it is large by construction at the upstream end, where the disturbance is a part in sixty of what it reaches downstream and any difference divided by it is enormous; that measure reaches 210 per cent and means nothing. Scaled on the largest disturbance in the range it is neither, and it answers the question actually being asked: what fraction of the wave's own amplitude the two solutions differ by.

**The error does not converge.** Four times the radial resolution moves it by one part in sixty, while mass drift halves twice over the same refinement. That is a modelling error, not a discretization error, and no grid will remove it.

**It grows with distance.** At the foot of the leading characteristic the march is exact, 0.004 per cent, so the arrival of the first disturbance is right. From there the error climbs steadily in the scaled measure, 3.6 per cent of the peak at 0.1113 lip radii to 10.9 at 0.4325, and it is one-signed: the march delivers more expansion to the center line than the reference does, everywhere. In the relative measure the same numbers read 210 per cent falling to 11, which is the small denominator upstream rather than a different result.

**The feature it belongs to is the axis focus, not the lip.** Held against the characteristic march on a Mach 3 exit at Pe/Pa 1.05, where both solvers survive, the disagreement concentrates where the expansion converges on the center line. At the first focus the station marcher reaches a disturbance of 0.0367 against the march's 0.0236, 55 per cent too strong, and puts the peak at 2.995 against 3.052.

It fires at every focus, not once near the lip. Scanning all 1695 of the march's axis points rather than sampling them, the disagreement is bimodal in one lip radius bands:

| Band | max | rms | |
|---|---|---|---|
| 2 to 3 | 61.9% | 29.4% | first focus, at 3.05 |
| 3 to 4 | 60.3% | 11.5% | |
| 4 to 8 | 0.5% | 0.3% | between foci |
| 8 to 9 | 58.0% | 18.1% | second focus, at 8.61 |
| 9 to 10 | 25.4% | 6.4% | |
| 10 to 12 | 0.5% | 0.4% | between foci |

The peak error is a consistent overshoot of about a quarter: 0.02949 against 0.02363 at the first focus and -0.01270 against -0.01005 at the second, which is a compression focus rather than an expansion one, so the sign of the disturbance does not matter to it. The 58 to 62 per cent maxima are not that overshoot but the phase error beside it, because the station marcher places its peak 0.057 lip radii upstream of the march's and the limb there is steep.

Between foci the two agree to a few tenths of a per cent, which is why a sparse sample of the center line reads as agreement and why no amount of spot-checking would have found this.

Table II reads the same feature. At a sonic exit the leading characteristic meets the axis at 0.0875 lip radii and the focus region runs to about 1.15, so the tabulated range, 0.0875 to 0.4325, lies entirely inside it on the rising limb. The monotonic growth is the same overshoot sampled before it recovers rather than an error that accumulates without bound.

The signature repeats at every exit Mach number the cross-check can reach, always within about a tenth of a lip radius of where the leading characteristic lands, and it grows with exit Mach rather than falling:

| Exit Mach | leading characteristic foot | worst disagreement | at x | rms |
|---|---|---|---|---|
| 1.5 | 1.1180 | 35.7% | 1.234 | 5.94% |
| 2.0 | 1.7321 | 50.3% | 1.856 | 6.96% |
| 3.0 | 2.8284 | 61.9% | 2.993 | 8.36% |

That trend matters, because the contours NOVA designs leave at Mach 4 or more. It cannot be read as the station marcher getting worse on its own, since the reference here is the characteristic march and its interior is unverified too; what it establishes is that the two disagree more as the focus sharpens, and one of them is wrong by at least that much.

That also explains why refinement does not help. The focus sharpens as the grid refines, measured at 1.65, 2.71 and 4.12 in steepest radial Mach gradient over 41, 81 and 161 points, so a finer grid resolves a stronger focus and preserves the overshoot. The defect is in the near-axis treatment at a converging wave, where the axisymmetric source carries `sin(theta) / r` and both go to zero together.

**Stage 4 fails.** The boundary and the conservation residual are both blind to it, and the failure attaches to a feature rather than to distance: between foci the two solvers track each other closely, at the foci they part by more than half the wave amplitude, and a plume is a train of foci.

## Two exit pressures on one contour

A truncated ideal contour does not leave one exit state, so "Pe/Pa" names two different numbers and the difference is not small. On the shipped nozzle the lip sits at Mach 3.797 and 24.6 kPa while the one-dimensional station reads Mach 4.223 and 14.0 kPa: a ratio of **1.760** between them.

The march's free boundary condition is applied at the lip, against the lip state, so the lip ratio is the one its physics answers to. `PlumeStructure.exitPressureRatio` reports the one-dimensional value, because that is what the correlations are written in. Both are correct for what they describe. Any pressure ratio quoted in this repository has to say which of the two it is.

**The envelope gate reads the wrong one.** `solvePlumeField` refuses above `plumeFieldMaxPressureRatio`, 2.0, measured on the one-dimensional ratio. On this nozzle that is a lip ratio of 3.52, so the gate admits lip ratios up to three and a half where the ceiling it is enforcing is two. Nothing gets through today only because the wall angle gate refuses this contour first, at 9.00 degrees against half a degree, and it would refuse every bell. A contour with a small exit divergence and a truncated core would pass the angle gate and then be admitted at a lip ratio well past the ceiling.

## The convergent window

Held at a lip ratio of 1.5, which is a one-dimensional ratio of 0.85, the shipped bell exit conserves mass over a short reach and stops doing so over a long one. Reach is axial distance downstream of the exit plane in lip radii, and the error is the station's axial mass flux against the exit plane's, in per cent of exit mass flow:

| x/rLip | 81 points | 161 points | 321 points | Under refinement |
|---|---|---|---|---|
| 0.5 | -0.100% | -0.072% | -0.048% | converging |
| 1.0 | -0.179% | -0.113% | -0.069% | converging |
| 2.0 | -0.334% | -0.199% | -0.117% | converging |
| 3.0 | -0.638% | -0.496% | -0.434% | converging, slowing |
| 4.0 | -1.594% | -1.615% | -1.701% | flat to growing |
| 6.0 | -0.149% | -0.044% | -0.003% | a zero crossing, not an accuracy |
| 8.0 | +7.445% | +7.469% | +7.961% | growing |

The drift is not monotone, so it has to be read at the station rather than as a running worst. It falls to a negative excursion, recovers through zero near six lip radii and then runs away positive. A running worst reports that one excursion in every row past it and hides where the error is.

The excursion is where the scheme breaks, and it does not move with the mesh: -1.799 per cent at x/rLip 4.40 on 81 points, -1.853 at 4.36 on 161, -1.947 at 4.40 on 321. A location fixed under refinement is a feature of the flow rather than a property of the grid, and the center line says which feature. Its Mach number holds 4.2033 to four figures out to four lip radii, so nothing has reached the axis before then; it then rises to 4.7584 at 5.54 radii and collapses to 3.3917 by 6. That is the lip fan arriving at the center line, and the stage 4 near-axis defect is what the scheme does with it.

So the march holds a real bell contour from the exit plane to the arrival of the lip fan, near four lip radii, and the error over that stretch converges under refinement: 0.117 per cent at two radii and 0.434 at three on 321 points. Base heating and plume impingement are near-field questions, so a window that reaches the first axis crossing is a usable window. Past the crossing the error is the near-axis defect and no refinement touches it.

The window is conditional on the operating point. At the shipped ambient of 5 kPa, a lip ratio of 4.93, the same march loses 15.1 per cent of the mass flow within six lip radii and there is no usable stretch at any reach.

## Where the error sits in the jet

`massDrift` is one number per station, so it locates the error in x and says nothing about where in the jet it comes from. The local form of the same quantity is the continuity residual, d(rho u r)/dx + d(rho v r)/dr, which is zero for an exact axisymmetric solution and whose integral over the region up to a station returns that station's change in mass flux. Integrated from the exit plane it tracks the reported drift to 0.049 percentage points at every station, 2.7 per cent of the excursion, so the field is a decomposition of the drift rather than a proxy for it.

Contoured over 36 lip radii the jet runs four shock cells, with axis foci at 5.5, 14.3, 23.7 and 33.3 lip radii and a boundary pinch between each pair, a cell every 9.3. The jet interior is clean. The entire residual sits on the two wave fronts leaving the lip and on the spot where they converge on the center line, and along each front it alternates in sign, which is dispersive error on an under-resolved discontinuity rather than diffusion. Between the fronts the scheme is doing what the verification against the exact source flow says it does.

That rules out a class of fixes. The error is not accumulating everywhere at a rate a smaller step or a better interpolant would reduce, which is consistent with the interpolant sweep finding pchip, linear, minmod and MC all within a factor on the same case. It is concentrated where the solution is steep, so what would move it is resolving the fronts: the front-tracking the march cannot seed from its own lines, or the shock capturing that is the standing long pole.

The error is made on a schedule set by that structure. It is spent on the outward leg of each cell, from the axis focus out to the boundary pinch, and partly recovered on the leg back in: -0.30 to +7.67 per cent over the first outward leg, back to +4.35 by the second focus, then +10.53, +9.85, +12.03, +11.85. The net across each cell is +4.65, +5.50 and +2.00 percentage points, weakening as the cells decay, and the march holds 36 lip radii without failing while accumulating 12.1 per cent.

The measured cell is 9.3 lip radii against 12.0 from Prandtl, 22 per cent short. That is a separate discrepancy from the mass loss and is measured on a solution the mass loss says is wrong, so it is not evidence either way about the correlation.

`stationMarchErrorField.py` draws it.

## Two defects, found and closed

**The axisymmetric source term was ill-conditioned.** The relation carries `sin(theta) sin(mu) / sin(theta +/- mu) * dr / r`, and the increment in radius along the characteristic is `tan(theta +/- mu) dx`. Both vanish together as the second-family characteristic turns axis-parallel, which happens wherever the flow angle reaches the Mach angle, and the product they form is then set by which state each factor was evaluated at rather than by the flow. Measured at Mach 4 with 14.4 degrees of turning, the coefficient reached -1.6e4 and the solve diverged within four iterations. Cancelling the two analytically gives `sin(theta) sin(mu) / cos(theta +/- mu) * dx / r`, the same quantity with nothing small in the denominator, and the only singular direction left is a characteristic normal to the axis, which the second family cannot reach.

**The step limit was reasoning backwards.** Holding the step to half the radial spacing put every characteristic foot inside its own grid cell, so each solve read the interpolant's slope instead of the station's data. A monotone cubic carries only second order in its first derivative, so the error per step stopped falling while the number of steps kept rising, and refining the step made the answer worse: 1.13 per cent drift at half a spacing against 0.78 at one, and 7.20 against 0.97 at a ratio of 2. The step now places the steepest foot one spacing out.

Lifting it needed the axis treated. A near-axis point's first-family foot crosses the center line, which capped the step at a fraction of the spacing for those points alone. The jet is symmetric, so that foot is read by reflection: the state at a negative radius is the state at its magnitude with the flow angle reversed, and the first-family characteristic reaching the point from below is the mirror of a second-family one in the lower half. The verification confirms it at second order.

## The staged references

Stages 1 to 3 need no data that is not already in hand. Stage 4 needs manual transcription from a scanned report.

1. **Uniform parallel exit, Pe/Pa 1.05 to 2.** Mass conservation, and the cell period against Prandtl. **Passed at 1.05, open above it**: the period holds to 3.4 per cent throughout, conservation stops converging near one per cent from 1.2 upward.
2. **NASA TN D-2327's worked cases.** Lip fan and leading characteristic to the center line, which the characteristic march reproduces to a tenth of a per cent. **Not started.**
3. **A divergent exit.** TR R-6 conclusion 1 measures divergence angle over 0 to 20 degrees as a small effect on the primary wavelength. **Passed at 5 degrees, open above it**: the period spread over 0 to 20 degrees is +0 to +6 per cent against the characteristic march's -25 to -34, and conservation carries the 5 degree point at 0.42 per cent. Beyond 11 degrees conservation runs 8 to 12 per cent and the march fails at 20.
4. **TR R-6's table II interior field.** A dense characteristic net for a near-sonic exit at a jet static pressure ratio of 2, transcribed in `stationMarchValidation.py`. **Failed**: the center-line wave is over-predicted by 7.8 per cent of its own amplitude rms, it does not converge with resolution, and neither the boundary nor mass conservation shows it.

Above a jet static pressure ratio of about 2, no isentropic net is defensible, by Prandtl's cell length and by TR R-6 independently, because the compression waves reflected from the boundary have coalesced into a shock the net does not carry. That ceiling belongs to the physics and applies here unchanged. TR R-6 adds that divergence brings it on earlier, so stage 3 runs at the weak end.

## Promotion

Nothing in the package imports this module, and stage 4 says keep it that way.

The original gate was stages 1 to 3, which stages 1 and 3 pass at the weak end of their ranges. That gate was wrong. Both read the jet boundary and a conservation residual, and stage 4 measures a center-line wave 8 per cent off in amplitude while conservation holds at two tenths of a per cent and the boundary is unaffected. Promotion on stages 1 to 3 would ship a solver whose boundary is right and whose interior is not, which is the failure TR R-6 computed table II to warn about.

What promotion needs is the axis focus fixed, and that is now a specific defect rather than a general doubt. The overshoot attaches to where a wave converges on the center line, it survives refinement because refinement sharpens the feature it sits on, and it recurs at every focus of the cell train rather than once near the lip.

Table II is the test to re-run afterward: it samples the rising limb of exactly that focus, so a treatment that fixes it shows up there directly, and no new reference is needed.

## Reproducing

Run from the NOVA root with `C:\Users\seanb\miniconda3\python.exe`.

```
python experimental/stationMarchVerification.py   # the exact solution and the observed orders
python experimental/stationMarchFigures.py        # the boundary, the field, the divergence sweep
python experimental/exitPressureConvention.py     # both exit pressures and the reach table
python experimental/stationMarchErrorField.py     # the error contoured as a field
python experimental/stationMarchLongField.py     # the Mach field over four cells
python experimental/plumeShockAnatomy.py         # the shock structure, labelled
```

A march is `solveStationMarch(flow, uniformStation(flow, 3.0, 1.0, 81), ambient)`, with `ambient` the exit static pressure divided by the jet static pressure ratio. `conicalStation(flow, 3.0, radians(5.0), 1.0, 81)` replaces the exit plane with a conical nozzle's. The result carries the stations, the boundary and the per-station mass drift.
