# How it works

This page explains the parts of Fairing that are worth explaining: the wall, the
adjoint, and what happens between a gradient and a better shape. The code is in
[`crates/core/src`](../crates/core/src), and each section names its file.

## The flow (`lattice.rs`, `flow.rs`)

The solver is a D2Q9 lattice Boltzmann method. Each cell holds nine populations
$h_i$, one per lattice velocity $e_i$, stored as deviations from the rest state. It
uses the incompressible equilibrium of He and Luo (1997), so with
$\rho=\sum h_i$ and $u=\sum e_i h_i$,

$$h_i^{eq} = w_i\left(\rho + 3\,e_i\!\cdot\!u + \tfrac92 (e_i\!\cdot\!u)^2 - \tfrac32 u^2\right).$$

The whole update is a quadratic polynomial. There is nothing to divide by, single
precision is enough, and the derivative is short.

Collision uses two relaxation rates. The symmetric part sets the viscosity. The
antisymmetric part is tied to it by
$(1/\omega_+-\tfrac12)(1/\omega_--\tfrac12)=\tfrac{3}{16}$, which puts a straight
wall exactly halfway between cells whatever the viscosity.

The tunnel's side walls move with the incoming flow, so it is a body towed down a
channel. The outlet holds the pressure.

## The wall (`cut.rs`)

The outline is a polygon that ignores the lattice. Every lattice link it crosses is
recorded with $q\in[0,1]$, the distance from the fluid cell to the wall as a fraction
of the link. The population that comes back from the wall is interpolated with the
single-formula rule of Yu, Mei, Luo and Shyy (2003):

$$h_{\bar\imath}(x_f,t{+}1)=\frac{q\left[\tilde h_i(x_f)+\tilde h_{\bar\imath}(x_f)\right]+(1-q)\,\tilde h_i(x_f-e_i)}{1+q}.$$

Interpolating like this loses or gains a little mass at every link. Each wall cell gets
the difference back in its rest population, which closes the leak. This matters most to
the optimiser. The drag of a body should not depend on where it sits within a cell, and
any dependence is noise that can stop the search early. Moving bodies 14 cells across
through one cell at a Reynolds number of 30 gives:

| Spread of the drag | Without | With |
| --- | ---: | ---: |
| Slender ellipse, 5:1 | 1.0% | 0.15% |
| Bar along the flow | 1.5% | 0.7% |
| Plate across the flow | 6.8% | 3.4% |
| Circle | 0.2% | 0.4% |

With it, the search at a Reynolds number of 90 ends 1% lower than it used to.

The rule has no case split at $q=\tfrac12$, so it is smooth in $q$. A link can be cut from
both sides, which is how a tail thinner than a cell still blocks the flow.

Along a link family with level sets $\varphi$ and coordinate $\psi$, an edge $ab$
crosses at parameter $s$, and

$$\mathrm dq = \pm\, m\cdot\big((1-s)\,\mathrm da + s\,\mathrm db\big),\qquad
m=\nabla\psi-\frac{\psi_b-\psi_a}{\varphi_b-\varphi_a}\nabla\varphi .$$

So the shape reaches the flow only through the numbers $q$, and their derivatives are
exact.

The one thing that is not smooth is a cell changing sides as the wall sweeps over it.
The drag then jumps a little: a few parts in ten thousand for a round body, more when a
flat side takes a whole row with it. The gradient is exact between such events, and the
line search copes with the jumps.

## The adjoint (`adjoint.rs`)

Write one step as $g'=C(S(g;q))$, with $S$ streaming and walls, and $C$ collision. The
force on the body is a sum over cut links of what goes in and what comes back, so
$J=a\cdot g+b\cdot S(g;q)$. At a steady state, the multiplier

$$\nu = C'^{\mathsf T}\!\left[S'^{\mathsf T}(\nu+b)+a\right]$$

gives every derivative at once:

$$\frac{\partial J}{\partial q_\ell}=(\nu+b)_\ell\,\frac{\partial S_\ell}{\partial q_\ell}.$$

This is a fixed point like the flow itself. The backward sweep is the forward sweep
with the lattice directions reversed, and runs at two thirds of its speed or better. It
is the transpose of the code that runs, not a discretisation of the continuous adjoint
equations. That is why it matches finite differences of the solver to many digits, and
why it is easy to test.

## Getting to the steady state (`accel.rs`)

Plain time stepping has to wait for slow modes to die out. Anderson acceleration
combines the last ten states, taken 100 steps apart. In trials at Reynolds numbers 5 to
40 it cut the work by between a third and two thirds.

It has a side effect. It looks for the fixed point and does not follow the flow in
time, so it can land on steady flows that are unstable. Past a Reynolds number of about
50 the real wake of a cylinder swings from side to side. The solver still finds the
steady wake underneath, and a test checks both that it does and that plain time
stepping then leaves it. Holding the flow symmetric makes this reliable.

A flow counts as settled when the recent spread of the drag, and the rate of change of
the velocity over a thousand steps, are both small. Trial steps are solved to a tenth
of the change they are expected to make.

## From gradient to shape (`optimise.rs`, `session.rs`)

**A smooth direction.** The raw gradient is a row of spikes, one per cut link. It is
turned into a motion of the outline by applying $(1-\ell^2\partial_s^2)^{-1}$ twice,
with $\ell$ an eighth of the body's diameter. This is still a descent direction,
because the operator is symmetric and positive. The whole displacement is smoothed,
not just its normal part, because moving a sharp corner along its normals folds it over
itself.

**Keeping the area.** The derivatives of the area and of its centre are projected out
in the same metric. What is left after a finite step is fixed by scaling and moving.

**Covering a shape.** The fairing starts as a loose wrapping with a point at each end.
Points resting on the body may only move outwards. There is no fixed area, so it grows
only where that pays.

**Fairing, in the shipbuilder's sense.** The optimiser would happily grow ripples a few
cells long that fool the solver. Each step therefore damps short waves with a
fourth-order filter, in proportion to the step length, so the damping vanishes as the
steps do.

**Steps.** A step is kept if the drag goes down. The next is then 1.3 times longer.
Otherwise it is tried again at 0.4 times the length. The search ends when steps get
shorter than a few hundredths of a cell, or when a whole-cell step promises less than
0.02%.

## References

- X. He and L.-S. Luo, *Lattice Boltzmann model for the incompressible Navier–Stokes equation*, J. Stat. Phys. 88 (1997).
- D. Yu, R. Mei, L.-S. Luo and W. Shyy, *Viscous flow computations with the method of lattice Boltzmann equation*, Prog. Aerosp. Sci. 39 (2003).
- H. Walker and P. Ni, *Anderson acceleration for fixed-point iterations*, SIAM J. Numer. Anal. 49 (2011).
- O. Pironneau, *On optimum design in fluid mechanics*, J. Fluid Mech. 64 (1974).
