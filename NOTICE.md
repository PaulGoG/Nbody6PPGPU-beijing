# Notice

This repository is a fork of [nbody6ppgpu/Nbody6PPGPU-beijing](https://github.com/nbody6ppgpu/Nbody6PPGPU-beijing),
the NBODY6++GPU code maintained by Rainer Spurzem's group at ARI Heidelberg and KIAA, Peking University.
The branch `main` carries the corrections I apply for the simulations driven by
[Nbody6Dynamics.jl](https://github.com/PaulGoG/Nbody6Dynamics.jl), one commit per correction on top of the
upstream release v2026.07 (commit 618d7a4). Releases are tagged `v2026.07.N` from N = 6 on; the earlier ones were tagged
`v2026.07-campaign.N` (N = 1–6) on the branch's former name `campaign`, and those tags remain because earlier package
releases pin them (`v2026.07-campaign.6` and `v2026.07.6` hold the same source). The other branches are upstream's as of the fork, unchanged
and not kept in sync. Pull requests upstream follow once the corrections have been validated in production.

## Corrections on this branch

Each is one commit on `main`; the tag that first contains it is given in brackets (`v2026.07-campaign.6` holds
the same source as `v2026.07.6`).

- `escape.F`: a step with more than 1000 escapers no longer ends the run with a format error [v2026.07-campaign.1].
- `energy.F`, `energy_mpi.F`: under a linearised external field (KZ(14) = 1, 2) the potential energy of the
  field enters the total energy and the energy check again [v2026.07-campaign.1].
- `extra_inc/cuda`: helper headers from cuda-samples v13.0, so GPU builds compile with CUDA 13 [v2026.07-campaign.1].
- `configure` outputs untracked, so a configured checkout of a tag is clean [v2026.07-campaign.2].
- `string_left.f`: the digit count of an output interval is bounded; intervals without a short exact binary
  expansion no longer hang the run, and a ten-decimal interval no longer builds an invalid format [v2026.07-campaign.3].
- `mydump.F`: unit-1 COMMON saves (end of run, STOP file, CPU limit, halt) are written whatever `NCOMM`
  [v2026.07-campaign.3]; dumps are written on a fixed unit instead of one numbered by the call counter
  [v2026.07-campaign.3].
- `intgrt.F`: the `COMMON SAVED` line prints each value under its label [v2026.07-campaign.3].
- `configure.ac`, `configure`: `nvcc` is found under `--with-cuda=PREFIX` when it is not on `PATH` [v2026.07-campaign.3].
- `reg.avx.cpp`, `reg.sse.cpp`, `gpunb.velocity.cu`: thread limits raised from 32 and 96 to 512 and 1024
  [v2026.07-campaign.3].
- `xtrnlv.F`: in the Milky-Way potential mode (KZ(14) = 5) an escaper or a mass change no longer carries
  the absolute Galactic potential into the energy bookkeeping; the mode no longer halts at the first
  energy check [v2026.07-campaign.4].
- `fnfw.f`, `fpowercut.f`: jerk of the NFW halo and of the cut-off power-law bulge of MWPotential2014
  [v2026.07-campaign.4].
- `ksint.f`, `unpert.f`, `kstide.f`, `impact.f`, `mdot.F` and the pair tables (`common6.h`, `mydump.F`,
  `ksinit.F`, `ksin2.f`, `remove.f`, `remove_ks.F`, `subint.F`): under KZ(27) > 2 the orbit-averaged
  gravitational-wave decay of a compact KS pair (Peters 1964, DOI 10.1103/PhysRev.136.B1224) is accumulated
  from a per-pair clock written to the dump, so decay below a relative change of 10⁻⁴ is no longer discarded and the KS slow-down is included;
  it is integrated over the accumulated interval in second-order steps and applied at any orbital phase by
  rescaling the KS pericentre and apocentre vectors, so an unperturbed pair no longer gains eccentricity at
  each application; the check is no longer skipped on the unperturbed path without perturbers, and
  unperturbed intervals resolve the decay time. The type −25 is set only while `KSTIDE` applies the decay,
  so a decaying pair is no longer treated as a chaotic binary; the hard-binary exception of `IMPACT` uses its
  intended 50 R☉; the BSE look-up no longer applies the same decay a second time; the per-pair interval is
  broadcast as a real in `mydump.F` (it was sent as an integer) and `mdot.F` guards the decay times against
  a vanishing rate [v2026.07-campaign.5].
- `units.f`, `chain.f`, `qpmod.f`, `rpmin.f`, `rpmax.f`: the speed of light is 299 792.458 km/s instead of
  3×10⁵ km/s [v2026.07-campaign.5].
- `impact.f`, `chterm.f`, `induce.f`, `mwpotinit.F`, `verify.f`: five FORMAT statements carry the comma
  between descriptors that gfortran's run-time format parser requires; with KZ(15) > 0 the first
  binary–binary chain ended every run [v2026.07.6].
- `adjust.F`, `chterm.f`: a run does not end while a triple, quad or chain is active, whose END RUN dump
  could not be restarted; the subsystem is terminated and the end criterion tested again at the next
  adjustment (`END RUN DEFERRED`). A dump skipped during a chain is written at its termination also
  under KZ(2) = 1 [v2026.07.6].
- `chain.f`: steps below 10⁻¹⁴ are counted per chain, and the limit of 10⁶ terminates the chain instead
  of stopping the run without a dump [v2026.07.6].
- `chmod_chain.f`: KZ(26) is restored after the absorption of an inert binary [v2026.07.6].
- `mix.f`: the `&INSSE` choice of `nsflag` is no longer overwritten with 4 (the delayed supernova
  prescription of Fryer et al. 2012, DOI 10.1088/0004-637X/749/1/91) [v2026.07.6].
- `search.f`, `intgrt.F`: a body inside a perturbed KS pair, close to its c.m., whose step has collapsed below
  10⁻⁴ of the c.m. step no longer stalls the block time: SEARCH requests the termination of that pair
  (`KS TERMINATION INSIDE PAIR`), which INTGRT performs at the end of the block [v2026.07.7].
- `mdot.F`: a mass change of a KS component below 10⁻⁸ N-body mass units is applied with the KS orbit and the
  c.m. mass corrected and its energy booked (`HCORR`), as larger ones were; before, the binding energy of a hard
  pair changed by H Δμ without a counterpart at each such step [v2026.07.7].
- `ksint.f`: under KZ(27) > 2 a hyperbolic KS pair of two neutron stars or black holes loses at each
  pericentre the quadrupole energy of one Keplerian passage (Hansen 1972, DOI 10.1103/PhysRevD.5.1021;
  Turner 1977, DOI 10.1086/155501), applied at the pericentre at fixed pericentre distance, and is captured
  when it exceeds the orbital energy (`GR CAPTURE`, `GR FLYBY` lines); before, these pairs received the
  orbit-averaged rate of a bound orbit at every step, and the capture branch used stellar radii, under which
  two black holes were never captured [v2026.07.8].
- `mdot.F`: a mass change below 10⁻⁸ N-body units of a component of a KS pair whose centre of mass is a
  merged hierarchy is applied with the KS orbit corrected and its energy booked, as in other KS pairs
  [v2026.07.8].
- `intgrt.F`: a merged hierarchy terminated by SEARCH (a stalled body inside it) is restored by `RESET`, as at
  the KSINT terminations of such pairs; before, `KSTERM` orphaned the merger entry and the inner ghost [v2026.07.9].
- `offset.f`, `ksint.f`, `unpert.f`: the time offset (KZ(35) > 0) also shifts the reference epochs of the KS
  gravitational-wave decay, which otherwise ran backwards over a negative interval after the first offset; the
  interval is clipped at zero [v2026.07.9].
- `ksint.f`: the KS slow-down factor is applied once in a step whose polynomials the GW decay re-initialised
  (it was applied twice) [v2026.07.9].
- `roche.f`: under KZ(27) > 2 a pair of compact components in mass transfer does not receive the GW decay of the
  look-up in addition to the one integrated in KSINT and UNPERT [v2026.07.9].
- `chain.f`: the tiny-step diagnostic format takes the ten reals of a ten-member chain [v2026.07.9].
- `hrplot.F`: the second component of a KS pair in `bev.82` is evolved with its own main-sequence time (it took
  the first component's) [v2026.07.9].
- `ksint.f`, `unpert.f`, `kstide.f`: under KZ(27) > 2 the Peters decay of a bound compact KS pair is accumulated at
  every check as the decrements of a and e over the interval since the previous check, integrated at the elements of
  that interval (`GWACCUM`), and applied once the sums exceed 10⁻⁴ of a or e; before, the whole sub-threshold
  interval was integrated at the elements of the application, so that an encounter raising e charged the interval
  before it at the new rate (up to 10³ times larger) and brought the merger forward by up to that interval. Three
  per-pair arrays (`GWDA`, `GWDE`, `TGWCHK`) join `COMMON/PAIRS/`, the restart dump and the MPI exchange: a dump
  written by an earlier tag cannot be restarted with this one [v2026.07.10].
- `rmesc_tlist.f`: at the removal of an escaper the last index of every step level is moved into the hole left in
  the block-step list unconditionally; the former guard compared the hole position with the level number and, when
  the two coincided (the escaper among the smallest-step particles, a freshly kicked remnant), left a stale copy of a
  moved index in the list. The duplicated particle was then corrected twice per regular block, once with a zero
  step, its force derivatives became infinite and the run spun in `CORE` without output. `regcor_gpu.F` now stops
  on a zero regular step and `core.f` after 64 cutoff expansions or a non-finite cutoff, so that a corrupted state
  ends the run at once [v2026.07.10].
- `imbhinit.F`, `start.F`, `lagr.f`, `bhplot.f`, `mydump.F`, `ksint.f`, `intgrt.F`, `nbody6.F`, `file_init.F`,
  `common6.h`: the flag route of the massive black holes, `KZ(24) = 3`. After `&INSCALE` (and `&INXTRNL0`) the
  engine reads `NIMBHS DTBH` and a line of up to 16 body names (`dat.10` indices); those bodies keep their `dat.10`
  mass, position and velocity, become stellar type 14, are excluded from the initial single-star mass and from the
  Lagrangian radii (the exclusion of the KS centre of mass of a pair holding one compared a name with an index and
  never acted; it acts now), and each gets its record in `mbh.45`, whose rows end with a new NAME column under both
  routes. The list lives in `COMMON/IMBHS/`, written as an extra record of the restart dump and read back when
  present: dumps of earlier tags restart with the list rebuilt from `NIMBH`, and a black hole missing after a restart
  is dropped with a warning instead of ending the run [v2026.07.11].
- `tstep2.f`, `stepk.f`: a body at exact rest (or with a speed below 10⁻² F/Ḟ in N-body units) gets its first step
  from the force criterion alone; before, its zero velocity time scale gave a zero step, `STEPK` returned a level
  beyond the step table and the run stopped in `SORT_TLIST` with a step of 2×10⁻³¹⁴ [v2026.07.12].
- `kspn.f` (new), `kspn.h` (new), `ksint.f`, `kscorr.f`, `input.F`: post-Newtonian terms of compact KS pairs,
  `KZ(43)`. Bits 1, 2 and 4 add the 1PN, 2PN and 2.5PN relative accelerations (Blanchet 2024, DOI
  10.1007/s41114-024-00050-z; harmonic coordinates, centre-of-mass frame) to the perturbation of every perturbed KS
  step of a bound pair of two neutron stars or black holes whose pericentre compactness m/(c²q) is at least 10⁻⁶;
  bit 8 admits any bound pair (a test mode) and bit 16 writes a `PN KSINT` line every 64 PN steps. The terms are
  added after the relative perturbation γ is formed, so termination, slow-down and perturber selection stay
  Newtonian; such a step has no slow-down, includes the PN strength in the step criterion, and skips the
  orbit-averaged Peters decay of `KZ(27) > 2`, whose osculating elements oscillate under 1PN; unperturbed pairs
  keep that decay and have no periastron advance. The work of the 1PN and 2PN terms is booked as the change of the
  conservative energy (Kidder 1995, DOI 10.1103/PhysRevD.52.821, Eq. 2.7), the 2.5PN work by quadrature, both into
  `ECOLL`, the 2.5PN part also into `EGRAV`. `KZ(43) = 7` with `KZ(27) = 3` is the intended setting (the input
  warns when 2.5PN is selected without `KZ(27) > 2`, which supplies the merger test) [v2026.07.12].
- `mbh.F` (new), `mbh.h` (new), `start.F`, `intgrt.F`, `nbint_cor.f`, `fpoly0.F`, `fpoly1.f`, `fpoly1_ks.f`,
  `kspert.f`, `kspoly.f`, `search.f`, `energy.F`, `energy_mpi.F`, `mydump.F`: a static massive black hole at the
  coordinate origin, `KZ(44) = 1`, read from the namelist `&INMBH MBH, EPSPC, RTMODE, RACCRPC, FACC, BETAF, IPART`
  after the IMBH input (M☉, pc; isolated clusters, `KZ(14) = 0`). Its Plummer-softened force enters the irregular
  force and the initial polynomials of every body and the perturbation of KS pairs as a tidal difference, also in
  the perturbation estimate of the KS candidate search (without it a pair formed deep in the black hole's field
  was integrated as unperturbed); its potential enters the external energy. After every block step a single star
  whose two-body orbit about the black hole has its pericentre within the step and inside r_t/β, or inside
  8 G M/c² (4 G M/c² before v2026.07.27), is removed at the passage: its energy in the cluster and black-hole potentials goes into `ECOLL`, its
  mass leaves the cluster, it becomes a ghost as in `coal.f`, and a stamped line `TDE` or `TDE PLUNGE` is written.
  r_t is `RACCRPC` (`RTMODE = 2`) or R★ (M/m★)^{1/3} with the stellar radius (`RTMODE = 1`, `KZ(19) ≥ 3`).
  `IPART = 1, 2` replaces the full-disruption threshold by the stripped fraction of Guillochon & Ramirez-Ruiz
  (2013, DOI 10.1088/0004-637X/767/1/25) for γ = 4/3 or 5/3: full disruption above β = 1.85 or 0.9, below that
  down to β = 0.6 or 0.5 the star loses that fraction of its mass with the matching energy and keeps its orbit
  (`TDE PARTIAL`, at most one per pericentre passage). The black-hole mass stays fixed in this tag (`FACC` is
  read and checked only; growth from v2026.07.17). Restart dumps carry the black hole as an optional record [v2026.07.13].
- `kspn.f`, `kspn.h`, `kscorr.f`, `resolv.f`, `energy.F`, `energy_mpi.F`, `remove.f`, `mydump.F`: the work of the
  PN terms of `KZ(43)` is booked as their part of the two-point Hermite rule by which `KSCORR` advances h (start values
  stored per pair, keyed on HDOT and HDOT2, moved with the pair, dumped), the PN part of a prediction that ends a step
  early is booked by `RESOLV`, and `ENERGY` leaves the PN part of the predicted h out of `EBIN`; the energy check then
  closes exactly. The booking of v2026.07.12 (the change of the conservative PN energy and a separate quadrature of
  the 2.5PN work) left about 4×10⁻⁴ of the radiated energy, which halted an embedded run whose binary radiated 10⁷
  times the energy of the cluster [v2026.07.14].
- `fpoly0.F`: the start-up neighbour radius is bisected once radii with too few and too many neighbours are known; a
  star far outside an untruncated Plummer sphere could alternate between the two for ever, and the run never started
  [v2026.07.14].
- `reg.avx.cpp`, `irr.avx.cpp`, `irr.sse.cpp`, `util_gpu.F`, `fpoly0.F`: the massless padding particle of the CPU
  force libraries sat at (255, 255, 255) N-body units with index NTOT + 1; an escaper kept in a long run that came
  within its neighbour radius of that point received it as a neighbour, the list comparison of `REGCOR_GPU` ran past
  its sentinel and beyond LMAX, and the run died of SIGSEGV. The dummy now sits at 10¹⁸ and list indices beyond NTOT
  are dropped [v2026.07.15].
- `mbh.F`, `fcorr.F`, `ficorr.F`, `expel.f`, `expel2.f`, `escape.F`: the energy of mass lost by stellar evolution and
  common envelopes and of escapers includes the potential of the static black hole of `KZ(44)` (as it did for the
  external potentials of `KZ(14)`); before, every wind or supernova near the black hole changed the total energy
  [v2026.07.16].
- `mbh.F`: with `FACC > 0` the black hole grows by `FACC` of every disrupted or stripped mass and by the whole of a
  plunging star; the energy change of all bodies in the deeper potential enters `ECOLL` and their force polynomials
  receive the change of the black hole's force. `FACC` now defaults to 0 (no growth) [v2026.07.17].
- `output.F`: the energy formed between adjustments includes `EPL`, as `ADJUST`'s does; an output between two
  adjustments made the next one report the external potential energy (linearised tide, static black hole) as an
  energy error [v2026.07.18].
- `remove_ks.F`: the PN state of a KS pair (v2026.07.14) moves with the pair when `KSTERM` renumbers it [v2026.07.18].
- `mbh.F`, `mbh.h`, `fpoly2.f`, `fpoly2_ks.f`, `fpoly2_mpi.f`, `unpert.f`, `kslist.f`: a full or partial disruption goes
  through `FCORR` (the pull of the removed mass leaves the force polynomials of all other bodies; its energy is booked
  as a mass loss, `EMDOT`, instead of `ECOLL`); chain c.m. and merged bodies are not tested; the once-per-passage
  guard of partial disruptions is kept by name and released beyond three times the pericentre of the last event;
  black-hole growth updates `FIDOT`; `FPOLY2` adds the black hole's second and third force derivatives; a KS pair
  within the black hole's tidal range keeps a nominal perturber (so `KSPERT` applies the tide) and `UNPERT` ends an
  unperturbed interval before the pair enters that range [v2026.07.18].
- `bhplot.f`: the velocity dispersion of a black hole that is a KS component used `BODY(I)` with `I` the index of
  the preceding neighbour loop, undefined with an empty neighbour list (SIGSEGV of a long IMBH run); `BODY(IBC)` now,
  and the separations of the companion and the neighbours are summed instead of the square of the last coordinate
  difference [v2026.07.19].
- `mbh.F`, `ksint.f`: a KS pair diving through the black hole's tidal range within one period was never terminated,
  since `KSINT` tests GAMMA > GMAX at apocentre passages only; its members crossed the tidal radius regularised and
  untested by `MBHCHECK`, and the pericentre passage under a perturbation of order unity left an energy error.
  `MBHTIDE(IPAIR)`, the tide at the pair's apocentre for its current distance, terminates the pair as soon as it
  exceeds GMAX [v2026.07.19].
- `chain.f`, `chterm.f`: a chain membership lives at most `CHLIFE = 200` crossing times, the unit being the longer
  of the crossing time from its mass and energy and the free-fall time of its size (the former alone is a hard
  binary's timescale and ended its encounter with an intruder after a few hundred steps). A chain holding an IMBH
  binary and the cusp stars bound to it never resolved (no escapes; `CHSTAB`/`CSTAB4` cover N ≤ 4, `CSTAB5` needs
  distance ratios outside 1/4–4, N > 5 continues) and degenerated, after which `INTGRT` re-entered it with a zero
  interval (stall) or an enforced termination mapped the broken state back (energy halt). At every return the energy
  of the coordinates is tested against the integrated energy (`CHETOL = 1e-2` relative; the slow-down bookkeeping
  keeps healthy chains within 1e-3): on a violation the state of the last consistent return is restored and the chain
  terminated from it, as it is at an enforced termination of a degenerate state. Diagnostics under KZ(30) ≥ 2: the
  integrated chain energy against the energy of the coordinates at every return, the chain energy against the
  restored members' internal energy and the c.m. body's state at every termination; an enforced termination prints
  its members and energies regardless [v2026.07.19].
- `chterm.f`: the six member names were kept in `JLIST(6:11)` while the members' indices filled `JLIST(1:NCH)` in the
  same loop, so with six members the sixth index overwrote the first name: the c.m. body (which carries that name)
  was never found and the first member's index was stale — the members were placed about the origin at rest and the
  first member's state written to another body at every six-body termination. The names live in their own array;
  when no member-named body holds a mass the chain's own index is the c.m. body [v2026.07.19].
- `nstab.f` (`NSTABX`), `assess.f`, `chstab.f`, `cstab2.f`, `higrow.f`, `hmdot.f`, `hmdot2.f`, `impact.f`, `reset2.f`:
  `NSTAB` (Mardling 2008) is valid for m2/m1 > 0.05 or m3/m1 > 0.05, or both above 0.01; an IMBH binary with stellar
  companions lies outside and was judged unstable at every call, so a hierarchy about the IMBH never reached the
  merger path and stayed in the chain. Below the validity limit the Mardling & Aarseth (2001) criterion through
  `STABILITY` decides; every caller goes through `NSTABX` [v2026.07.19].
- `chain.f`: the consistency guard saves and restores the chain ordering (`INAME`) and the slow-down state (`KSCH`,
  `TK2`, `EJUMP`, `KSLOW`) with the state vector, since `SWITCH` and `SLOW` may have changed them after the save;
  a restore of the vector alone was as inconsistent as the degenerate state it replaced [v2026.07.20].
- `delay.f`: a deferred chain request is verified by the names of its pair's components and of its intruder and by
  the pair count before it is carried out, and abandoned with a diagnostic line when the pairs were renumbered in
  between; `IMPACT` raises it again [v2026.07.20].
- `impact.f`: for a binary–binary chain with an inert second pair under KZ(27) ≤ 0, the second pair's c.m. index was
  reduced twice and equalled N for two pairs; `SETSYS` then chained body N with the second pair's components under the
  c.m. of the first pair and the run halted with an unbounded velocity [v2026.07.20].
- `switch.f` (`CHMASS`), `chain.f`: the position-indexed mass arrays of the chain (`MC`, `MASS`, `TK1`, `TKK`, `MKK`,
  `MIJ`) were set only by `SWITCH`, so a guard restore into an earlier ordering left them stale and `TRANSX`, which
  forms the velocities as momentum over `MC`, divided one member's momentum by another's mass: an IMBH restored into
  a star's former position left the chain at 128 times its speed (EKIN +300 NB, energy halt of the second fb01
  realisation of the I3 set at 3488.2 NB, on every restart from the 3485.0 dump). The mass block of `SWITCH` is the
  routine `CHMASS`, called by `SWITCH` and by both restores [v2026.07.21].
- `chain.f`: `CHETOL = 1e-3`. The restore books the inconsistency of the last accepted return, so the tolerance is
  the energy error of a guard termination. Over 742 000 returns of a healthy 8k IMBH run the relative inconsistency
  has its mode at 1e-7 and exceeds 1e-3 at 19 returns (weakly bound three-body chains, |E| < 0.05 NB; 1647 exceed
  1e-4), while the breakdown of a chain holding an IMBH binary of 3e-7 NB grew from 1e-6 to 1e-1 within ten returns;
  at 1e-3 the termination of that chain books DE 3e-4 against 1e-2 before [v2026.07.21].
- `ksint.f`: the generic large-perturbation branch (γ > 0.1, lowered from 0.25 by upstream) ran before the
  merger block, whose own apocentre criterion (GA > 0.25, R > a) never applied between 0.1 and 0.25; IMPACT
  accepts a merger up to an estimated 0.05 at apocentre, so a star bound inside the outer orbit of an IMBH
  triple ended the merger at every creation (378 cycles in 0.02 NB). A merged hierarchy keeps 0.25 in the
  generic branch [v2026.07.22].
- `regcor_gpu.F`: under KZ(14) = 3 and 5 the tidal work per regular step is formed from the regular force after the
  external force minus a copy taken before it; the lost-neighbour correction ran after that copy, so the force of
  every changed neighbour entered the tidal energy (a systematic residual of the energy check of the order of the
  tidal work itself, independent of the time steps; the tidal energy had the wrong sign on a Plummer sphere on
  the solar circle). The copy receives the same correction; the forces are unchanged [v2026.07.23].
- `chinert.f` (new), `impact.f`, `setsys.f`, `chmod_chain.f`, `chain.f`, `chterm.f`, `renew.f`: a bound KS pair
  with a semi-major axis below 10⁻³ RMIN that lies below 0.01 of the chain scale enters a chain as a dormant
  c.m. body under any KZ(26)/KZ(27) (the inert-binary path was restricted to KZ(26) < 2 and KZ(27) > 0, so under
  the chain slow-down such a pair was resolved by the chain integrator, whose consistency then grew geometrically
  until a lifetime cut); a registry keyed by the c.m. name restores up to two dormant pairs at termination (at
  every member position, I3–I6); the chain is terminated and the pair renewed when a member comes within 30
  semi-major axes of it or perturbs it above GMAX; a chain-inert pair with a single intruder whose pericentre
  exceeds 1.5 apocentres goes to the merger check instead of a chain [v2026.07.24].
- `coal.f`: the companion of a coalescing KS pair was replaced in the perturber list by body N − 1 when it stood
  at N; when every body is in a pair the primary itself stands at N − 1, so the potential correction evaluated the
  primary against itself and wrote NaN into ECOLL (every `ROCHE COAL` of an all-binary model halted the run). The
  stand-in is now N + 1, a c.m. body, as in `cmbody.f` [v2026.07.25].
- `exchange_tlist.f`, `replace_tlist.f`, `remove_tlist.f`: the search of a step level compared the first position
  past an absent or empty level, which belongs to the next level; an exchange of two c.m. bodies could find the
  index it had just written and undo itself, leaving a body filed under the wrong level, and the next removal read
  `NXTLST(0)` (SIGSEGV after a cascade of common-envelope coalescences in one block). Absent or empty levels go to
  the delay list or to the existing abort [v2026.07.25].
- `lagr.f`: the first Lagrangian radius of an empty set of singles or binaries was read from index 0; it is zero
  [v2026.07.25]. `kick.F`: the zero-kick diagnostic printed unset speeds (NaN or 10⁶ km/s); it prints the body's
  speed, which the kick does not change [v2026.07.25].
- `roche.f`: the coalescence check at the first iteration of a Roche episode (after the tidal shrinkage of an
  eccentric or unsynchronised pair) read `RAD(1)+RAD(2).LT.SEP` and coalesced every pair whose stars did not
  touch: 87–94 % of the Roche episodes of the massive-binary ladders ended there (IXXX = 8) and no accretion
  phase was ever reached. The test is the BSE contact condition at periastron, `RAD(1)+RAD(2).GT.SEP*(1-ECC)`
  (Hurley, Tout & Pols 2002, `evolv2.f`). Inherited from the 2013 update; NBODY7 carries the same line. On the
  ladders (300 stars in pairs, 50 Myr): 43 and 22 Roche episodes with 3 and 4 coalescences, one of them at the onset test
  (a contact pair), in place of 31 episodes with 27 coalescences and 16 with 16, all but one at the onset test [v2026.07.26].
- `adjust.F`: BODY1, the largest body mass, which scales the fast test of the KS perturber search, was rebuilt
  after the escaper test `RI2 > 4 RTIDE**2`, and the tidal radius is set later in the same routine, so at the
  first adjustment every body was skipped and BODY1 stayed zero until the second adjustment: every KS pair of
  the first interval was advanced without perturbers (a Kozai–Lidov cycle lagged by exactly DTADJ; the AZ of
  the first output was zero). The escaper test applies only once the tidal radius is set [v2026.07.26].
- `tstep2.f`, `steps2.f`: under KZ(40) = 0 a body at rest under a constant force (zero jerk) got the largest
  block step, the rest branch of v2026.07.12 returning infinity, and a cold system moved under its initial
  forces (a triple at rest: energy off by 19 % at t = 1.56). TSTEP2 keeps the velocity scale when the jerk
  vanishes, and STEPS2 bounds both start-up steps by the free-fall scale of the neighbour sphere, sqrt(ETA RS/F),
  inactive for bodies in motion; the triple at rest holds its energy to 1e-7 [v2026.07.26].
- `intgrt.F`: an output between adjustments (DELTAT < DTADJ) wrote the `conf.3` header and the `TIME[NB]` line
  with the block time that crossed TNEXT, up to one block step ahead of the state (predicted to TNEXT); TTOT is
  refreshed before OUTPUT [v2026.07.26].
- `input.F`: on MPI builds READSE read the `&INSSE`, `&INBSE` and `&INCOLL` namelists on rank 0 only and nothing
  broadcast the commons, so the other ranks integrated with the Level values while rank 0 echoed the requested
  set; the namelist members are broadcast after the read (compiled with OpenMPI 5.0, not run) [v2026.07.26].
- `mbh.F`: the capture radius of the static black hole is compared with the Newtonian pericentre of the star's
  orbit, so it is 8 G M/c², the Newtonian pericentre of the marginally captured parabolic orbit (angular momentum
  4 G M/c, Kesden 2012, DOI 10.1103/PhysRevD.85.024037), not its relativistic periapsis 4 G M/c². Compact
  remnants with a pericentre between 4 and 8 G M/c² were neither disrupted nor captured [v2026.07.27].
- `kickGW.f`, `mix.f`, `coal.f`: recoil, mass and spin of the remnant of a merger of two compact bodies
  [v2026.07.28]. The spins entered the recoil fit in the order of the bodies, so the spin of the heavier hole
  could stand in the place of the lighter one's; they now go with the masses (spin 1 of the heavier body,
  q ≤ 1). A spin of zero was reset to 0.5 at the merger; it stays zero, and a value outside [0, 1] goes to the
  nearer bound. The angle ξ = 145° was converted with π = 3 (`PARAMETER (M_PI=3.1415)` under the implicit rule
  for names in M), and three of the angles came from `RANDOM_NUMBER`, which is neither seeded from the input nor
  saved in a dump; the six numbers of a merger (two spin directions, isotropic; their relative azimuth; the phase
  of the term along the orbital angular momentum; the kick direction, isotropic, which it was not) are drawn
  from `RAN2`, whose state is part of the common dump, so a restart repeats them. The remnant spin was the
  aligned-spin fit of Jiménez-Forteza et al. 2017 (DOI 10.1103/PhysRevD.95.064024) with `1 − 4 η^(1/2)` in place
  of `(1 − 4η)^(1/2)`; it is the fit for generic spins of Hofmann, Barausse & Rezzolla 2016
  (DOI 10.3847/2041-8205/825/2/L19; n_M = 3, n_J = 4, with the angle correction 0.024 that the paper fits with
  its smaller coefficient set: a choice, worth at most the scatter of the fit). The remnant mass was computed from the spin magnitudes,
  with the same slip, and discarded; it is evaluated on the spin components along the orbital angular momentum
  and, for two black holes, returned to the calling routine as a mass loss, which `CMBODY` and `COAL` remove from
  the remnant with the corrections of any other mass loss (`FCORR`). Remnant mass and spin, and the six draws,
  no longer depend on `kicktype`; only the kick speed does, so a run with the recoil off differs from one with
  it on by the kick alone. The recoil fit itself is unchanged: Campanelli et al. 2007 (DOI 10.1086/516712) with
  the mass-asymmetry term of González et al. 2007 (DOI 10.1103/PhysRevLett.98.091101) and the term of Lousto et
  al. 2012 (DOI 10.1103/PhysRevD.85.084015). The pair quantities of the `GW recoil:` line (VESC, VDIS, R/SEMI,
  EB, R) were read from the KS arrays of a pair that had been terminated; they are formed from the two bodies.
  The spins of that line are the ones before the merger (they were the remnant spin, written twice). A second
  line, `GW remnant:`, gives the quantities of the fits with the heavier body first: masses, spins, the drawn
  angles, mass ratio, the three terms of the recoil, the remnant mass and spin, the radiated mass, the calling
  routine and the options `kicktype` and `bhspinfl`. In `mix.f` the call stands before the records of the new
  star, so that `coll.13` holds the remnant mass and the mass lost. `READSE` stops on a `kicktype` outside
  −2 to 1, which was read without a check and left the kick undefined. Not done: the kick direction is drawn
  isotropically and not placed in the frame of the orbit (the fit puts its mass and in-plane spin terms in the
  orbital plane), and the mass-loss route has been run for the merger of a pair, not for a merger inside a chain
  or through `COAL`.
- `gwhand.f` (new), with calls in `ksint.f` and `unpert.f`: a hand-off record of a pair of compact bodies
  [v2026.07.29]. The lines the engine prints at its coalescence test (`GR KSINT COLL`, `COLL DUE TO GW UNPERT`)
  hold neither names nor a time, so the state from which a merger starts was not on file. `GWHAND` writes one
  line to `gwhand.47` (unit 47, opened when KZ(27) > 2): the names, types and masses, the position and velocity
  of the first body with respect to the second from the regularized variables, a and e as KSINT forms them,
  position, velocity, acceleration and jerk of the centre of mass at its last force time, the number of
  perturbers, the relative perturbation, the slow-down index and the nearest perturber or neighbour. It is
  written at both coalescence tests, and by `GWLADD` at the first check of a bound pair at or above each of
  f = 10⁻⁴, 10⁻³, 10⁻², 0.1, 1 and 10 Hz, with f twice the orbital frequency. The rungs written for a pair are
  counted in an array that is zero for a new pair (`ksinit.F`, `ksin2.f`), moves with the pair (`remove.f`,
  `remove_ks.F`) and is not in the common dump, so dumps of v2026.07.28 can still be restarted; after a restart,
  and after a new regularization, the present rung of a pair is written again. No record is written from a
  KSINT step backwards in time, which `KSPERI` and `KSMOD` take (the merger routine moves a perturbed pair to
  its pericentre that way, and the coalescence test is met at each such step). The integration is unchanged: for
  a planted pair every output file but the new one is identical to v2026.07.28, and so are 2532 of the 2534
  files of a cluster run of 10⁴ bodies over 498 time units (the two others are energy diagnostics, in the last
  digits). Not covered: a pair inside a stable hierarchy, which is not integrated as a KS pair while it lasts;
  parallel KS integration over MPI ranks.
- `input.F`: `READSE` stops at start-up when Level is '0' and KZ(19) ≥ 3 [v2026.07.29]. Under Level '0' it sets
  and reads none of the options of the groups INSSE, INBSE and INCOLL; with stellar evolution on they were all
  zero, and a recoil option of zero is the recoil by the fit in q: a pair of black holes merged with a kick on
  such an input. The stop on a `kicktype` outside −2 to 1 calls `MPI_ABORT` in an MPI build, where a bare STOP
  on rank 0 left the other ranks waiting.
- `chdata.f`, `output.F`: the members of an active chain in `conf.3` [v2026.07.30]. While a chain is active its
  members are ghosts (zero mass, first coordinate 10⁶) except the reference body, which carries the chain's mass
  under NAME = 0; `OUTPUT` restores mass, position and velocity of every member from `CHDATA`. Three things were
  wrong in the file. The reference body kept NAME = 0, so one member was on file without its name (the first of the
  chain, or another after `REDUCE` switched the reference body). `CHDATA` took the address of a member as the last
  body that carried its name or the name 0, so a member whose ghost lies below the reference body in the arrays was
  written into the slot of the reference body, over the member that belongs there, and its own slot stayed a ghost.
  A dormant pair (the c.m. of a tight KS pair as a chain member, from v2026.07.24) was searched among the single
  bodies only: its data went to the reference slot as well, and its components and c.m. entry were written with zero
  mass. Now a member is found by its name among singles and c.m. bodies, the member whose name no body carries is
  the reference body, the reference body is written under the name saved in NAME0, and the components of a dormant
  pair are written with the masses of the registry about the pair's c.m., on the frozen KS orbit. The reference body
  is taken as the body of NAME = 0 and not from the stored index ICH, which `CHFIND` updates among the single bodies
  only (a reference body that is the c.m. of a dormant pair can be moved without it); `CHDATA` prints `WARNING!
  CHDATA   STALE ICH` when the two differ. Nothing but the snapshot file changes: for planted models with chains
  every file without an active chain is identical to v2026.07.29, and so is every other output but for the new
  warning line. Not covered: a third dormant pair, which the registry of two does not hold (the route of KZ(27) > 0
  with KZ(26) < 2), is written with massless components; `sev.83` and `bev.82` leave out the members of an active
  chain (`hrplot.F` skips NAME = 0 and massless bodies), and the output of KZ(46) writes a dormant pair as one body;
  position and velocity in `conf.3` are single precision, so the orbit of a pair far below 10⁻⁷ of its distance from
  the origin is not resolved there, dormant or not.
- `chterm.f`, `renew.f`, `reduce.f`, `chfind.f`, `reinit.f`, `setsys.f`: chain formation, absorption, reduction and
  termination [v2026.07.30]. Six faults, found with planted models of a heavy body and many tight pairs, three of
  which ended on v2026.07.29 with `rem Error: Index … not in NXTLST` and an abort. (1) `CHTERM` kept the names of
  two perturbers to find them again after `KSREG` has moved the bodies of the first single locations; a termination
  that forms a second pair moves two more, and a perturber left with the address of a KS component was handed to the
  step list, which aborted. All names are kept. (2) `RENEW` added to `ECOLL` the potential of a re-activated dormant
  pair's components minus that of its c.m. against "all chain members" in JLIST(1..NCH), which holds the members
  neither in `REDUCE` nor, after `FCLOSE`, in `CHTERM`. The term is also counted a second time: the pair is
  re-activated unperturbed, and `UNPERT` books the same difference over its perturbers when it becomes perturbed.
  `RENEW` books the binding energy only. (3) When the chain released a dormant pair together with another member as
  an escaping binary, `REDUCE` called `KSREG` with the c.m. of the pair as a component: the pair was never
  re-activated, its components stayed massless and the c.m. went on as a single body under its c.m. name. `KSREG` is
  called for two single bodies only; otherwise both are initialized as they are and the pair is re-activated; the
  two stay unregularized until the standard search takes them. (4) `CHFIND` followed the reference body of a chain
  among the single bodies only; it can be the c.m. of a dormant pair, which moves when a pair is removed or a single
  body escapes. The search covers the c.m. bodies. (5) `REINIT`, called after every absorption and reduction, formed
  the differential force of the perturbers on the chain members (`CHFIRR`) before it updated the members' global
  coordinates (`XCPRED`); the slot of a newly absorbed member still held the position of the last body that left it,
  and when that body had just escaped and was a perturber the c.m. received a force of 10⁹ (a chain of six left at
  54 velocity units, the energy of the run rose by 70 units). `XCPRED` comes first, as in `CHINIT`. (6) `SETSYS`
  kept the indices of the members in JPERT while it terminated a KS pair that the chain takes in; `KSTERM` copies
  the perturbers of a perturbed pair into JPERT, so that those bodies were made ghosts in place of the members and
  never restored (a star that was no member lost its mass for the rest of a run). The members are kept in the
  routine's own array, and after the reset of a merged hierarchy that the chain takes in (`RESET` uses JLIST and
  moves bodies) they are found again by name. Runs with chains differ from v2026.07.29 from the first absorption or
  reduction on, by (5), if not before by the entry that follows.
- `tpert.f`, `jpred.f`: the nearest body of an unperturbed pair [v2026.07.30]. `TPERT`, which `UNPERT`, `RENEW`,
  `KSMOD`, `DEFORM` and `EXPAND` call for the time a pair stays unperturbed, predicts the body in IMINR of the c.m.,
  an index from the last irregular step that is not renamed when KS formation or termination moves bodies. When it
  was N + NPAIRS + 1, the address of a c.m. that no longer exists, `JPRED` resolved the first two single bodies as
  the components of a pair that is gone and overwrote their coordinates and velocities (in a planted model the two
  bodies a terminated chain was about to regularize, by 1.4 and 0.8 velocity units; the energy of the run changed by
  0.47 of its total). `TPERT` takes an index above NTOT, the c.m. itself or a massless body as no body, and `JPRED`
  returns for an index above NTOT; the two sums of `TPERT` start from zero (their initialization was commented out).
  `RENEW` gives `TPERT` no nearest body for a pair that comes out of a chain. This concerns every run with
  regularized pairs, not only chains. A run with regularized pairs therefore differs from v2026.07.29 from early on
  (one model with twelve primordial pairs and no chains: from the fourth energy check; summed energy error 6.3×10⁻⁴
  against 1.1×10⁻³); a run without regularized pairs is unchanged (a model of 1024 bodies: every output file
  identical but the restart dump and the timing lines of the log). Together with the six corrections above: of eight
  planted models seven reach END RUN, in a build with array-bound checks as well, with every name and mass kept
  outside merged hierarchies and three-body subsystems; the largest energy change of one snapshot interval is 0.9 %
  of the total energy. On v2026.07.29 three abort and one changes its energy by 98 % in one interval. Not covered:
  one of the eight models stops in the zero-interval test of `REGCOR_GPU` (after a `CHTERM` a re-initialized
  perturber stands in the block list at the time of its own last force; why the delay list lets it in is not found).
  At the one call of `CHTERM` where a dormant pair is renewed before its c.m. has a step (the dominant pair's second
  body is such a c.m.), `TPERT` returns the ghost marker of the step and the pair is left unperturbed for about the
  largest block step (twenty renewals of one model); limiting it to one period there made that model change its
  energy by 5 % in one interval, for a reason not found, and was taken out. On the tree before the corrections of
  `TPERT` and `SETSYS` another model ran on in the block loop without the time advancing, after a chain that had
  absorbed a merged hierarchy with its inner pair resolved was ended at its step limit. The check of `ADJUST` does
  not see an energy change that `OUTPUT` books first, which happens with a snapshot interval below the adjustment
  interval. `conf.3` of a quadruple or higher hierarchy carries a member under the name of a c.m. body or without
  mass, and the members of an active three- or four-body regularization are written as ghosts.
- `bhplot.f`, `nbint.F` [v2026.07.30]. `BHPLOT1` resolved the KS pair of a black hole for its record with the index
  of the pair's first component where `KSRES2` and `GAMMA` take the pair: for a black hole in pair 2 or higher
  another pair was resolved, or two other bodies received coordinates from stale KS variables, and the black hole's
  own pair was not resolved. `NBINT` wrote the "no neighbour" value of the nearest-body index at the body's index in
  an array ordered by list position (builds without the SIMD library).
- `delay_add_tlist.f`: the bodies of the next block [v2026.07.31]. A body whose force polynomials are started
  inside a block (a new c.m., the single bodies that `KSREG` moves at a chain termination, the perturbers that
  `CHTERM` starts anew, the neighbours that mass loss and collisions restart) waits in a delay list and enters the
  step list when it is due no later than the next block. The routine took the time of the next block from the
  first body of the step list. After a chain termination at a block time the bodies still due at that time can all
  wait in the delay list; the first body of the step list is then due later, and delayed bodies due up to that
  later time were added, in the order of the delay list, until one of a deeper level lowered the limit. A body
  started at the pending block time, with a step commensurate with it, was then a member of that block for a step
  of zero length (thirty bodies in one planted model, the perturbers of the ended chain and the new c.m., which
  stopped in the zero-interval test of `REGCOR_GPU`: the open point of v2026.07.30). A body added before another
  that is due earlier could also move the next block past the due time of that other one (in a second model, in
  five blocks, three bodies were integrated where they were not due and three were left out of their block,
  without a stop). The next block time is now the earliest due time over the step list and the delay list, and the
  bodies added are those of the next block and no others. Evidence: with a check of every block against the due
  times of its bodies (a diagnostic, not part of the code) the eight planted models, a model without chains and
  one with stellar evolution have no such block, where two of the planted models had on v2026.07.30; all eight
  reach END RUN in a build with array-bound checks, with every name and mass kept. The energy record is of the same
  order on both trees (the largest change of one snapshot interval is 0.9 % on both) and is not what the correction
  is judged by. Scope: nothing changes while no delayed body is due before the first body of the step list. The
  models without chains write the same snapshot files as before (twelve pairs among 265 bodies; 24 pairs among
  1000 bodies; 1024 bodies without pairs; 1000 bodies with stellar evolution over 40 time units). Of the eight chain
  models one writes the same files, one the same up to the stop of v2026.07.30, and six differ from the first chain
  termination at which the two rules add different bodies, also where no block was wrong before: the members of
  the blocks are then the same and the order of the step list is not, and that order decides between equal
  candidates of the regularization search. The same can happen wherever several restarted bodies wait in the delay
  list. Not covered: a body in the delay list that is overdue (due before the last block, by a fault elsewhere)
  now holds the other delayed bodies back by one block, where the rule before added them; the diagnostic counts no
  such body in any of these runs.
- `chterm.f`, `renew.f`: dormant pairs among the dominant members of an ended chain [v2026.07.32]. When the closest
  two members at a termination include a dormant pair, no KS pair is formed from them: both are started as they are
  and the pair is re-activated. Three faults, the first the open point of v2026.07.30. (1) The pair was re-activated
  before its centre of mass had a step. `RENEW` takes the unperturbed interval from that step, which was still the
  ghost marker 2 DTK(1), so the pair moved as one body for about the largest block step, however close the other
  member was. In eight planted models this happened at 44 terminations; in 40 of them the tide of the other member
  exceeded the limit of unperturbed motion (2 (m1/m2)(a/R)^3 up to 4e-3 against GMIN = 1e-6), and each of those pairs
  stayed unperturbed for more than 2e5 of its periods, until the next chain took it up, or to the end of the run. The
  pair is now re-activated after `FPOLY2`, as at every other call, and `RENEW` looks for perturbers: with a body inside
  the limit the unperturbed interval is cut to the step of its centre of mass, so that the pair is tested again after
  that step (with one unperturbed period, as before, a heavy body came from 7 to 2.6 semi-major axes in one model, and
  the energy changed by 0.15). Where the step of the centre of mass is longer than the interval, nothing changes. (2) Of two dormant pairs only the second was re-activated. The other kept its mass at
  the centre of mass and none on its stars for the rest of the run, and the total energy moved by up to 0.3 from one
  snapshot to the next. Both are re-activated now (four planted cases: no change above 8e-4). (3) The test for a fast
  escaper from a chain of three measured the third body against the last pair of the list, which is another pair when
  none was formed; it is measured against the centre of mass of the two dominant members.
- `unpert.f`: the energy check when a pair becomes perturbed [v2026.07.32]. In the builds with SIMD or GPU code
  `ENERGY` counts an unperturbed pair as its centre of mass and a perturbed one by its two stars (`PHICOR`). The
  difference of the two potentials goes to `EMERGE`; the total of the last check, `BE(3)`, was shifted by the same
  amount as well, and the next check reported the difference as an energy error. It is about 1e-7 for a pair that an
  approaching body begins to perturb, and reached 5e-3 for a pair re-activated beside a massive body (1.4e-2 in the
  units of the test that halts a run). The shift is taken out. Orbits change only where a check would have crossed a
  limit that acts on the run (a halt, a restart with smaller steps, the step control of `KZ(17)`): the snapshot files
  of eight planted models are the same byte by byte. A remainder is left at the size of the tide that starts the
  perturbed motion: a single star within the c.m. separation of the pair contributes half of the correction whether
  the pair is perturbed or not (about 1e-7).
- `chfirr.f`, `kcpert_cor.f`: a pair beside a chain [v2026.07.32]. The force between a chain and a perturber replaces
  the attraction of the chain's mass at its centre of mass by that of its members. For a pair within a hundred times
  its own separation of the centre of mass, `CHFIRR` took the second part against the centre of mass as well, which
  gave back the force just subtracted (NBODY7 has the same form within twenty separations). That holds for a chain
  that is small against the distance. A chain of five or six members can be 0.1 to 0.2 length units long, with
  nothing at its centre of mass, and a tight pair that crossed this empty place accelerated the whole chain while
  the pair itself felt the members: in the passage that was traced the energy is constant to 1e-7 outside the hundred
  separations and rises by 0.63 inside. The two stars of the pair now act on every member (the loop was there and was
  not reached), and a pair is resolved only when it is perturbed, since the stars of an unperturbed pair are not
  predicted. In the other direction `KCPERT_COR` corrected the force of the chain on a perturbed pair only when the
  chain stood on the perturber list of the pair; otherwise the pair felt the chain as one point. It now takes the
  correction at the centre of mass of the pair, as `NBINT_COR` does for single bodies.
- `merge.f`, `reset.f`: the neighbours of a hierarchy [v2026.07.32]. The tidal part of the merger energy is a sum over
  the neighbours, whose numbers change when the pair is terminated. They were changed as if every later pair moved up
  by one place; `REMOVE_KS` moves the last pair to the free place and no other. The sum ran over wrong bodies, which
  matters little for the tide, but it could hold the outer pair twice, and the whole potential between the inner and
  the outer pair was then booked in `EMERGE` (0.10 and 0.12 at two resets of one model). Orbits do not depend on it.
- `energy.F`, `energy_mpi.F`, `phicor.f`: a chain carried by a dormant pair [v2026.07.32]. When the reference body of a
  chain is a dormant pair, its centre of mass carries the mass of the chain and its stars carry none. The potential at
  that body was multiplied by the masses of the stars, so that half of the potential of the chain in the cluster was
  missing (the whole of it in a build without GPU and SIMD code), and the correction for close pairs subtracted it at
  the neighbours. The total energy stepped by 0.05 when such a chain began and back when it ended. `PHICOR` now takes
  such a centre of mass as one body, as the neighbour of others and as the body whose potential is corrected. Orbits
  do not depend on it.
- `fchain.f`, `kspert.f`: the tide of a chain on a pair [v2026.07.32]. `KSPERT` adds the force of the chain as one body at
  the place of each star of the pair, and `FCHAIN` replaced it by the sum over the members after subtracting it at the
  centre of mass of the pair. The difference, the tide of the whole chain at its centre of mass, stayed beside the
  tide of the members: a pair felt twice the tide of a distant chain, and a median of nine times the direct value
  within 0.003 length units. Both are now evaluated at the star (ratio to the direct sum 1.0 in 1814 samples).
  `KSPERT` takes the massless pair that carries a chain as one body and looks for the chain among all perturbers.
- `delay.f`, `impact.f`, `setsys.f`: the second pair of a new chain [v2026.07.32]. A chain formed from two pairs, or with
  a close pair as a third body, keeps the index of the second pair while the first is terminated. The index was
  lowered by one for a pair behind the first, as if all later pairs moved up, and the pair in front of the intended
  one entered the chain (4 of 53 formations, none of 61 now). `DELAY` saves the names of these bodies and finds them
  again.
- `chmod_chain.f`, `impact.f`, `nblist.f`: the body that stands for an active triple or quadruple [v2026.07.32]. The chain
  could absorb it, or take it as a member at its formation. When the first of the two subsystems ended, its bodies
  were placed about a ghost and had no coordinates, and `NBLIST` searched for neighbours without end: the run hung
  without a message (three planted models met the case). Such a body is now excluded by its name, as `SEARCH` and the
  merger branch of `IMPACT` do. `NBLIST` stops with the state of the body when a coordinate has no value or its
  sphere none after 200 attempts.
- `ksres.f`, `ksres2.f`: no negative regularized interval [v2026.07.32]. The expansion that places the stars of a pair at
  the time of the block turns negative when the pair is many steps behind, as at the formation of a hierarchy before
  the turn of the pair, and the stars were then placed far from their centre of mass (3 cases in 12 models). The
  interval is set to zero, as in `RESOLV`. (The short expansion for distant bodies is limited to one step of the pair
  in either direction, as before.)
- new `chnear.f`, `kslist.f`, `tpert.f`: an unperturbed pair near a chain [v2026.07.32]. Both tests took the chain as one
  body at its centre of mass, and a pair stayed unperturbed while a member came close: in one model a member passed a
  pair of semi-major axis 1.2e-5 at 4e-6 with the centre of mass at 1.4e-2, and the energy changed by 1.6. `CHNEAR`
  gives both a lower limit of the distance of a member until the end of the block (its straight path in the block
  against the place of the pair), and the largest speed of a member, not below the speed that the energy of the chain
  can give to the lightest one (a slingshot). `KSLIST` selects the chain by that distance, and `TPERT` ends the
  unperturbed interval before a member can arrive at that speed.
- `chterm.f`: the members of an ended chain on the neighbour lists [v2026.07.32]. They are put on the list of every body
  that holds the centre of mass of the chain, as far as the list has room (NNBMAX). A list that still held the ghost of
  one certain member was skipped, as if it held all members; the others, the heaviest one among them, stayed out of it, and their force with them, until
  the next regular step of the body. The skip is taken out (`NBREST` adds only what is missing). Of forty planted
  models in which twelve tight pairs fall towards a triple, 25 had such lists (656 cases, bodies within a twentieth of
  the neighbour radius); none has now. In the 48 models of the first set below there was one such run, on v2026.07.31
  (two cases).
  Evidence for the two entries together: the true tide of the members of a chain on every unperturbed pair at every
  block. In nine of twelve planted models it exceeded the limit GMIN = 1e-6 before, by a factor of up to 3e6; now in
  one, at 14 blocks and by a factor of 4.4. In the forty models with the falling pairs 273651 samples exceeded it
  before, with tides of up to 1e-3; now 1366 do, the largest 3e-5, for at most six periods of the pair, all but one
  episode from the formation of a chain on (an interval that was set before the chain formed is not shortened).
  Evidence for the corrections around chains together: three sets of 48 planted models of 281 bodies (a heavy body,
  twenty pairs of which eighteen are tight, about ten chains and nine mergers each, over four time units). The faults
  were found in the three sets one after the other. On v2026.07.31 135 of the 144 models end with every check passed
  (the others stop, hang, lose the mass of a star or change the energy by more than the limit that halts a run), 44
  snapshot intervals change the total energy by more than 0.03 (the cluster without its pairs has 0.25 to 0.4), and
  the largest change is 3.1. On this version all 144 pass, one interval exceeds 0.03 (0.076, during a chain of three;
  not traced), and the median over the models of the largest change is 7e-4.
  The models are chaotic, and a version that differs in any force gives another sample: earlier states of these
  corrections also had runs that the energy check halted, and runs over the time limit of the test with one chain of
  2e5 steps. Not covered: the chain holds six members at most, and a pair that comes to a chain of five is integrated
  outside, however close it comes to a member (a change of 0.66 in one interval of one model, in an earlier state of
  these corrections). Close triples that are followed by the direct integration change the energy by a few
  hundredths. A build with array bounds checks runs 12 of these models, six others and 22 planted hierarchies without
  a violation. A build with MPI compiles and was not run.
- `output.F`, new `hiunfd.f`: the members of merged hierarchies in `conf.3` [v2026.07.32]. While a hierarchy is merged its
  KS pair holds the inner system as one body and the outer body, and the other members are ghosts whose data stand in
  the merger tables. `OUTPUT` restored a triple [B,S]. In a quadruple [B,B] the second star of the inner pair was
  written at the position and velocity of the outer pair, under the name of that pair's centre of mass; from the
  second level on (quartets [[B,S],S] and above) members had a mass at the ghost coordinate of 1e6, the first star the
  mass of the inner system, or two members each other's names. `HIUNFD` goes down the levels of the tables, whatever
  their number, and writes mass, position and velocity of every member to the place that carries its name; the second
  star of the inner pair of a quadruple and the centre of mass of the outer pair, whose names `KSREG` exchanges, are
  written under their own names. Every star is now in the file once, the second place of the pair of a [B,B]
  holds the second star of the inner pair, and the entry of every pair that joined holds its mass and centre of mass.
  Density and potential of a member are those of the centre of mass of the hierarchy (of a ghost, when the hierarchy is
  dormant in a chain). The relative motion inside a hierarchy stays at the phase of the merger, that of an outer pair
  at its last step before it, as before, since the engine does not integrate it. Orbits and the other
  output files do not change. Evidence: in 22 runs of planted systems of eleven kinds down to three levels (726
  snapshots) and in the 144 models with chains (39368 snapshots, 20592 of them with a hierarchy) every snapshot but
  one holds the names of the initial model with their masses, the entry of every pair has the mass and the centre of
  mass of its two stars, and the energy summed over the stars of the file agrees with the total of the engine as in
  files without a hierarchy (before: 1256 of 2118 files with a hierarchy had a wrong name or mass, and the centre of
  mass was off by up to 1e4 length units). Not covered, and the one exception: the members of a three- or four-body
  regularization that is active at the time of output (`TRIPLE`, `QUAD`) are written as ghosts beside one body of
  their summed mass, as before. A tree that is updated has to be configured again: the object list has a new
  file.
- `hmdot.f`, `hmdot2.f`: mass loss inside a merged hierarchy [v2026.07.32]. The orbit of a pair inside a hierarchy is widened
  at constant a M when one of its stars loses mass. For an outer pair `HMDOT2` scaled U and UDOT and left U0, the
  coordinates that `RESOLV` takes when the hierarchy ends: the pair came back with the separation from before the loss
  and a velocity that did not fit it, beside the new binding energy. For an inner pair `HMDOT` left the relative
  coordinates and velocities as they were, which is harmless for the restart and wrong in `conf.3`. Both are scaled
  now: in planted hierarchies with winds (0.24 % of the mass over three time units) a M of the pairs in `conf.3` is
  constant to 3e-4 (before: the separation was constant and a M fell by 1.5e-3).
- `adjust.F`, `output.F`: the energy check between two adjustments [v2026.07.32]. With snapshots more frequent than
  adjustments (DELTAT < DTADJ) `OUTPUT` moves the reference of the check, `BE(3)`, at every snapshot without a test, and
  `ADJUST` tested the change since the last snapshot only: a planted model went on after its energy had risen by 70
  units. `OUTPUT` now keeps what it has booked (DEOUT, a free word of COMMON/PARAMS/, so that a dump holds it and has the
  size it had), and `ADJUST` adds it to `DE` and `DELTA`, which it prints and tests.
  The sum of `DELTA` over a run is then `DETOT` (6.2e-3 in a model in which it was 7e-5 before). A run with
  DELTAT < DTADJ can stop on an error that went unnoticed; nothing changes when DELTAT is a multiple of DTADJ (same
  files and lines in four models).
- `update.F`, `intgrt.F`: two reads outside an array [v2026.07.32]. When a pair ends, `UPDATE` corrected the list of
  high-velocity bodies (`KZ(37) > 0`) with the length of another list: the last member was read at a wrong place, with
  a build with bounds checks at the address 0, and an empty list was searched, which could leave its length at -1.
  `INTGRT` read NAME(0) at the start under `KZ(46) > 0`, without an effect.
- `adjust.F`, `intgrt.F`, `check.f`, `nbody6.F`, `zero.f`: the end of a run while a subsystem is active [v2026.07.33].
  `ADJUST` does not end a run while a triple, quad or chain is active, since the final dump would not restart; it set
  their steps to zero and tested the end again at the next adjustment. About a massive black hole a chain is active at
  nearly every adjustment: a planted model with a merged hole of 50 M☉ among 256 stars, end time 4, ran to 11.75. The
  deferral now also sets `TDEFER` (a free word of COMMON/PARAMS/, cleared by `ZERO` and after every read of a dump),
  and `INTGRT` tests after every block, as it does for a stop request: the run ends at the first block without a
  subsystem, with the `END RUN` line of `ADJUST`, the periodic dump (`KZ(2) >= 1`) before it and the final dump
  (`KZ(1) > 0`) after it. The end then lies, as a rule, between the end time and the next adjustment (the planted
  model ends at 4.00037); a chain of more than five members, or of five within RMAXC, does not end on a zero step, and
  it is deferred again at the next adjustment, as before. Outputs keep their grid, and a restart from the final dump continues on it. The totals on that `END RUN`
  line are those of the last adjustment: the short interval after it is not energy-checked, as for the dump of a stop
  request. In 144 planted chain models every `conf.3` up to the end time is the same as with v2026.07.32; the seven
  that deferred end within 5e-4 of their end time. An MPI run finalizes on this end. Found on the way and left as
  it was: the restart within a run that `CHECK` starts (`KZ(2) >= 2` and an energy error above 5 QE) stops at the
  read of `comm.1` (end of file: the unit is left at the end of the restart read), and would bring back the `TCRIT`,
  `QE` and `DTADJ` of the dump if it read; Nbody6Dynamics refuses `KZ(2) >= 2` from 0.18.1 on.
- From upstream `dev`, cherry-picked with their authorship: supernova ghosts removed from neighbour and
  perturber lists in `mdot.F`, ghost guards in `coal.f`, `chterm.f`, `expel.f`, `expel2.f`; `lagr.f`
  cumulative statistics and initialised radii under KZ(8) = 0; the Eggleton IMF exponent in `imf2.f`; HDF5
  handle leaks in `custom_output_facility.F`, with the upstream test `tests/test_lagr_cumulative.py`
  [v2026.07-campaign.3].

## Credit

NBODY6++GPU is the work of Sverre Aarseth (NBODY6), Rainer Spurzem (NBODY6++), Long Wang (the GPU, SIMD and
MPI version), Keigo Nitadori (GPU kernels), the authors of the stellar-evolution routines (Jarrod Hurley,
Onno Pols, Christopher Tout; Sambaran Banerjee; Albrecht Kamlah and collaborators), and the contributors
recorded in the upstream history. Results obtained with this fork cite the upstream code papers:

- Aarseth 1999, PASP 111, 1333, DOI 10.1086/316455
- Spurzem 1999, J. Comput. Appl. Math. 109, 407, DOI 10.1016/S0377-0427(99)00166-1
- Nitadori & Aarseth 2012, MNRAS 424, 545, DOI 10.1111/j.1365-2966.2012.21227.x
- Wang et al. 2015, MNRAS 450, 4070, DOI 10.1093/mnras/stv817
- Kamlah et al. 2022, MNRAS 511, 4060, DOI 10.1093/mnras/stab3748
- Spurzem & Kamlah 2023, Living Rev. Comput. Astrophys. 9, 3, DOI 10.1007/s41115-023-00018-w

## Licensing

The upstream repository carries no licence file. The earlier public repository of the same code,
[nbodyx/Nbody6ppGPU](https://github.com/nbodyx/Nbody6ppGPU), is distributed under the MIT licence
("Copyright (c) 2015 NBODY6++GPU development team", added on 2023-07-28). I treat the inherited code on
those terms, with the attribution above, until the upstream maintainers state terms of their own.

My modifications on the branch `main` (the commits after v2026.07) are released under the MIT licence:

    Copyright (c) 2026 Paul-Adrian Gogîță

    Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
    associated documentation files (the "Software"), to deal in the Software without restriction,
    including without limitation the rights to use, copy, modify, merge, publish, distribute,
    sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is
    furnished to do so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in all copies or
    substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT
    NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
    NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES
    OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
    CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

Third-party files keep their own terms: `extra_inc/cuda/helper_cuda.h` and `helper_string.h` come from
NVIDIA's cuda-samples v13.0 under the BSD-3-Clause licence (`extra_inc/cuda/LICENSE.cuda-samples`);
`extra_inc/cuda/cutil.h`, `extra_inc/nompi/mpif.h` and the other bundled files carry their original notices.
