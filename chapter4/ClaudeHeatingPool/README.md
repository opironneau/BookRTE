# Temperature in a swimming pool: wind + sunlight by Claude.ai

In reality the simulation of the temperature in a swimming pool is more complex than the simple model of chapter 4. Here is the modeling and solution proposed by Claude.code


`pool2d.edp` — FreeFEM 4.17, 2D vertical slice with a real pool floor.

```
FreeFem++ pool2d.edp -U 3 -t0 6 -hours 12 -dump 1.5 -tag p3
gnuplot plot_pool.gp
```

Options: `-U` wind [m/s], `-t0` start hour, `-hours`, `-dt` [s],
`-dump` field-dump interval [h], `-Hs`/`-Hd` shallow/deep depth, `-tag`.

## Model

Domain: `x` in (0,L), `z` from the free surface (rigid lid, z=0) down to a
sloping floor — `Hs = 1.0 m` for x < 3 m, a slope, then `Hd = 2.2 m` beyond
x = 7 m.  `L = 10 m`.  The mesh is a graded structured mesh mapped onto the
basin; ~7 mm cells at the surface to resolve the 35 cm absorption length.
Mesh geometry verified exact (area 16.000 m2, floor length 10.1761 m).

Boussinesq + advection–diffusion:

    du/dt + (u.grad)u - div(nu_t grad u) + grad p = g beta (T-Tref) e_z
    div u = 0
    rho cp [ dT/dt + u.grad T ] - div(rho cp kappa_t grad T) = Q_sol(z,t)

Advection by characteristics–Galerkin (`convect`), Taylor–Hood P2/P1 for
(u,p), P1 for T, implicit Euler, `dt = 60 s`.

The thermal diffusivity is **anisotropic**: the vertical component is the
Ri-damped closure below, the horizontal is `kapH = 1e-3 m^2/s` from Okubo's
4/3 law (`K_H ~ 1e-4 L^1.15` = 1.4e-3 at L = 10 m).  This is physical — a
2D slice cannot represent horizontal 3D dispersion — and it is also what
keeps the cell Peclet number at the thermocline near 1; with `kapH = kapV`
the Ri damping drives `kapV` to 1e-5, `Pe ~ 50`, and P1 Galerkin rings
visibly along the thermocline.

### Solar source (two-band Beer–Lambert, Paulson–Simpson / Jerlov I)

    F(zeta)/F(0) = 0.58 exp(-zeta/0.35) + 0.42 exp(-zeta/23)

refracted through the air/water interface: `mu_t = sqrt(1 - (1-mu_a^2)/n^2)`
with `n = 1.33`, so `mu_t >= sqrt(1-1/n^2) = 0.659` whatever the sun
elevation; surface loss is the unpolarised Fresnel `r_F(mu_a)` (2.1 % at
noon, 26 % at 07:00).

Light reaching the floor is partly reflected (albedo `alb_f = 0.30`); the
upwelling diffuse field is internally reflected at the surface with
`r_i = 0.48` (the escape cone is only 48.75 deg half-angle — total internal
reflection traps the rest). The resulting bounces are summed as a geometric
series, `g_k = 1/(1 - alb_f r_i t_k^2)`, giving three exponential trains:
direct down, floor-reflected up, surface-reflected down. Verified
energy-conserving to 6e-8 relative (`checksolar.edp`).

Of the flux entering the water at noon, 62 % is absorbed in the water
(two thirds of that in the top 35 cm), 32 % is absorbed by the floor and
6 % escapes back through the surface.

### Surface energy balance (where the wind enters as a flux)

    Q_loss(Ts) = eps sig Ts^4 - L_down
               + rho_a cp_a C_H U (Ts - Ta)
               + rho_a L_v  C_E U (q_sat(Ts) - q_a)

`L_down` from Brutsaert, `e_sat` from Alduchov–Eskridge. Imposed as a Robin
condition linearised about the previous step, `h_eff = dQ_loss/dT`
(~24 W/m^2/K at U = 3 m/s, so the condition is well behaved).

### Wind stress (where the wind enters as momentum)

`tau = rho_a C_D U^2` on the lid, `u* = sqrt(tau/rho_w)`. Mixing-length
closure with Munk–Anderson Richardson damping,

    l(zeta) = kappa_v zeta (1 - zeta/H)
    nu_t    = nu_bg + kappa_v u* l / sqrt(1 + 10 Ri)
    kappa_t = kappa_bg + kappa_v u* l / Pr_t / (1 + 3.33 Ri)^{3/2}
    Ri      = N^2 / |du/dz|^2,   N^2 = g beta dT/dz

plus convective adjustment (`kappa_t -> 5e-3 m^2/s`) wherever `N^2 < 0`.
`nu_bg = 1e-5 m^2/s` stands in for wave-induced mixing and keeps the
unresolved viscous sublayer from producing a spurious surface jet.

### Floor and slab

The liner is thin and in contact with water, and the water-side natural-
convection coefficient is O(100) W/m^2/K, so the liner sits essentially at
the temperature of the water touching it.  The solar flux it absorbs
therefore goes into the **water**, and the concrete only takes what its own
conduction allows:

    inward flux to the water  =  S_floor + h_s (T_slab - T)
    C_s dT_slab/dt            =  h_s (T - T_slab) - h_d (T_slab - T_g)

with `h_s = k_c/(d/2) = 9.3 W/m^2/K`, `C_s = 6e5 J/m^2/K` (0.30 m of
concrete, 17 h time constant), `h_d = 0.4 W/m^2/K` to deep soil at
`T_g = 18 C`.  `S_floor` carries a `cos(beta)` factor converting horizontal
to floor area on the slope.

Putting `S_floor` into the slab instead (an earlier version of this file)
drives the concrete 6 K above the water, which is wrong: `h_s` is the
slab-*internal* conduction, not the water-side coefficient.

## Verification

* Solar budget closes to 6e-8 relative (`checksolar.edp`).
* Mesh geometry exact: area and floor length to 5 digits (`checkgeom.edp`).
* Nighttime loss at U = 3: computed 229 W/m^2 against 227 W/m^2 by hand
  (87 longwave + 7 sensible + 98 latent + 35 ground).
* **Full energy budget closes to 0.15 % over 12 h**: the run prints the
  measured heat-content change against `Esol - Eloss`.  The residual is the
  O(dt) error from evaluating the surface loss at the linearisation point
  and lagging the slab coupling by one step.

## Known simplifications

* The diffuse-sky component is propagated at the direct beam's `mu_t`
  rather than its own 0.80 — a <2 % error on a 15 % component.
* Each water column is treated as locally plane-parallel for the radiation.
  The floor slope is 17 deg, so this is good but not exact.
* No filtration-return jets. In a real pool the inlets turn the volume over
  in 4–8 h and often dominate wind mixing entirely; adding them means an
  inflow/outflow boundary pair and is the first thing to do if the answer
  has to be quantitative for a specific pool.
* No wave field, no spray, no rain, no pool cover, no sidewall conduction.
* Clean water: scattering is neglected (`omega_0 ~ 1e-4`), so no RTE is
  solved. For turbid water (algae) this is where the VRTE machinery would
  be needed.
* 2D: the slice is per metre of pool width.
