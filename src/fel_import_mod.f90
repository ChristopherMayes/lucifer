!+
! Module fel_import_mod
!
! The importdistribution equivalent. This module resamples a Bmad bunch_struct, with
! arbitrary times and weights, into the evenly spaced, equal-population slices the FEL
! step needs. The method is Genesis 1.3 v4's own, transcribed from SDDSBeam.cpp. The
! class name is historical: it reads plain HDF5. Method, Genesis provenance and
! validation are in the manual (sec-import). The only weighted
! generalization: the slice current is c*sum(w)/dslen where Genesis counts particles.
! The two are identical for uniform weights.
!
! Longitudinal mapping: a bunch particle's window position is s = z/beta = -c*(t - t_ref),
! which is Genesis's s = -c*t. It increases toward the head. It is min-shifted to zero, as
! in Genesis, so the latest particle is at the start of slice 1, the tail of the window.
! So both codes bin the same particle set the same way from a distribution file that holds
! the arrival time (sec-import).
!
! Note: The position was once +c*(t - t_ref), which put the earliest particle in slice 1 and
! loaded every bunch reversed in time. The distribution file held the negative of the
! arrival time, so Genesis loaded the same reversed bunch and the comparison did not show it.
!
! Genesis's match and center transforms are *not* ported. They exist because Genesis
! lattices carry no optics, so an imported bunch must be rematched by hand. A Bmad
! lattice carries its Twiss, and init_beam_distribution already generates bunches
! matched to the lattice element. The transform would be a second way to say what the
! lattice says. (An openPMD bunch that needs rematching is a Bmad tracking problem
! upstream of the FEL, and not an import option.) The bunch moments are still computed,
! as an unweighted analysis in Genesis's analyse form. They are unweighted on purpose:
! coincident split-weight copies then leave every moment bit-identical, which the
! invariance check relies on.
!
! Two Genesis quirks are *not* transcribed as functional (sec-import). The align,
! align_start and align_end parameters are parsed but never used in v4. The shotnoise
! flag is read but never consulted: Genesis applies the noise to every slice of nonzero
! current. Here the noise follows shot_noise (fill_slice). one4one is out of scope,
! since per-particle weights supersede it.
!
! The RNG is Bmad's (ran_uniform), and *not* a transcription of Genesis's RandomU. So
! everything the RNG touches is validated statistically. The current profile and the
! analyse moments are RNG-free and check exactly.
!-

module fel_import_mod

use fel_beam_mod

implicit none

!+
! Struct fel_resample_param_struct
!
! The &importdistribution settings, named after Genesis's where one exists.
!-

type fel_resample_param_struct
  real(rp) :: slice_width = 0            ! Sampling window / bunch length. 0: derived from the
                                         !   density of the bunch (fel_sampling_window).
  integer :: n_particle_per_slice = 8192 ! Macroparticles per slice after resampling.
  integer :: beamlet_size = 4            ! Beamlet size of the quiet load.
  real(rp) :: beamlet_min_electrons = 0  ! Fewest electrons a beamlet stands for. 0: one count
                                         !   in every slice (fel_beamlet_count).
  logical :: skip_empty = .false.        ! Load a slice with no charge with no particles.
  integer :: noise_method = fel_noise_weight$   ! How the shot noise is imposed (beam.shot_noise_method).
  integer :: n_slice = 0                 ! 0: round(bunch_length/slice_spacing).
  ! For validation only: resample a bunch Bmad generated from beam_init, and not one read
  ! from a file. So the SDDSBeam transcription can be checked on a known bunch. A
  ! generated bunch otherwise takes the analytic loader, which needs no resampling.
  logical :: use_beam_init = .false.
end type

private analyse_window

contains

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_import_bunch (bunch, gamma0, lambda0, slice_spacing, prm, quiet_start, shot_noise,
!                              grid_half_width, grid_n_pts, fbeam, err_flag, moments_out)
!
! Routine to resample a bunch_struct into FEL slices by the transcribed Genesis method
! (module header). gamma0 is the FEL reference, resolved from the lattice by the caller.
! It is also the filler energy for empty slices. lambda0 is the radiation wavelength,
! and slice_spacing = sample*lambda0. The caller seeds Bmad's RNG.
!
! Input:
!   bunch           -- bunch_struct: Bunch to resample. Dead particles are skipped.
!   gamma0          -- real(rp): FEL reference gamma. Sets fbeam%p0c.
!   lambda0         -- real(rp): Radiation wavelength [m].
!   slice_spacing   -- real(rp): Longitudinal slice spacing, sample*lambda0 [m].
!   prm             -- fel_resample_param_struct: The &importdistribution settings.
!   quiet_start     -- logical: Give the copies of each beamlet evenly spaced phases?
!                       If False, every phase is its own uniform draw.
!   shot_noise      -- logical: Impose shot noise on the slices of nonzero current?
!   grid_half_width -- real(rp): The field grid's half width [m], for the deposit-cell
!                       grouping of fel_impose_noise.
!   grid_n_pts      -- integer: The field grid's points per side, for the same grouping.
!
! Output:
!   fbeam           -- fel_beam_struct: The resampled packed beam.
!   err_flag        -- logical: Set True on error, False otherwise.
!   moments_out(11) -- real(rp), optional: The RNG-free analysis moments in Genesis's
!                       analyse order (gavg, xavg, pxavg, yavg, pyavg, ex, ey, bx, by,
!                       ax, ay), the deterministic quantities the exactness checks read.
!-

subroutine fel_import_bunch (bunch, gamma0, lambda0, slice_spacing, prm, quiet_start, shot_noise, &
                             grid_half_width, grid_n_pts, fbeam, err_flag, moments_out)

type (bunch_struct), target :: bunch
type (fel_resample_param_struct) prm
logical quiet_start, shot_noise
real(rp) grid_half_width
integer grid_n_pts, rule, rule_seen, n_keep_w
integer, allocatable :: keep_w(:)
type (fel_weight_draw_struct) weight_draw
real(rp) floor_nl, floor_worst
type (fel_beam_struct), target :: fbeam
type (fel_slice_struct), pointer :: sl
type (coord_struct), pointer :: cp

real(rp) gamma0, lambda0, slice_spacing
real(rp), optional :: moments_out(11)

! The whole-bunch working set, in Genesis's variables: s (window position), gamma,
! x, y and the slopes xp, yp. Weight rides along for the current sums.
real(rp), allocatable :: s(:), gam(:), x(:), y(:), xp(:), yp(:), wt(:)
! The per-slice candidate set, in Genesis's internal Particle coordinates
! (px = xp*gamma after the slope conversion).
real(rp), allocatable :: cg(:), cx(:), cy(:), cpx(:), cpy(:), theta(:), wk(:)

real(rp) mom(11), gavg, xavg, pxavg, yavg, pyavg, ex, ey, bx, by, ax, ay
type (fel_noise_tally_struct) tally
real(rp) smin, ttotal, dslen, sloc, p_mc, p0_mc, ks_l, cur, ne, w_part
integer n, nalive, i, ip, islice, nslice, mpart, ncand, mpart_s, npart_s
logical err_flag

character(*), parameter :: r_name = 'fel_import_bunch'

!

err_flag = .true.

if (prm%n_particle_per_slice < 1 .or. prm%beamlet_size < 1 .or. mod(prm%n_particle_per_slice, prm%beamlet_size) /= 0) then
  call out_io (s_error$, r_name, 'NPART MUST BE A POSITIVE MULTIPLE OF NBINS (Genesis''s rule).')
  return
endif
if (prm%slice_width <= 0) then
  call out_io (s_error$, r_name, 'SLICEWIDTH MUST BE POSITIVE.')
  return
endif

! The bunch in Genesis's variables. s = z/beta = -c*(t - t_ref) is -tau, and theta = ks*s
! is the chart theta has everywhere else in this port. The slopes are
! xp = Px/P = vec(2)/(1+pz).
! That is an exact round trip of Genesis's reconstruction px = xp*gamma (approximately
! gamma*beta_x) through this port's stored px = Px/p0.

n = size(bunch%particle)
nalive = count(bunch%particle%state == alive$)
if (nalive < 1) then
  call out_io (s_error$, r_name, 'BUNCH HAS NO LIVE PARTICLES.')
  return
endif

allocate (s(nalive), gam(nalive), x(nalive), y(nalive), xp(nalive), yp(nalive), wt(nalive))

i = 0
do ip = 1, n
  cp => bunch%particle(ip)
  if (cp%state /= alive$) cycle
  i = i + 1
  p_mc = (1 + cp%vec(6)) * cp%p0c / m_electron
  gam(i) = sqrt(p_mc**2 + 1)
  s(i) = cp%vec(5) * gam(i) / p_mc                ! z/beta, toward the head
  x(i) = cp%vec(1);  y(i) = cp%vec(3)
  xp(i) = cp%vec(2) / (1 + cp%vec(6))
  yp(i) = cp%vec(4) / (1 + cp%vec(6))
  wt(i) = cp%charge
enddo

! A bunch with no charge imports as a dark beam. Every window current and every weight
! is zero, and the run tracks and produces nothing, silently. The usual causes are an
! openPMD file without charge data and an unset beam.bunch_charge. The run is
! refused, and the error names both.

if (sum(wt) <= 0) then
  call out_io (s_error$, r_name, 'BUNCH HAS ZERO TOTAL CHARGE; NOTHING WOULD LASE.', &
    'AN openPMD FILE WITHOUT CHARGE DATA, OR AN UNSET beam.bunch_charge, IMPORTS DARK.')
  return
endif

smin = minval(s);  s = s - smin                    ! Genesis's min shift (sec-import).
ttotal = maxval(s)
if (ttotal <= 0) then
  call out_io (s_error$, r_name, 'BUNCH HAS ZERO LENGTH; NOTHING TO SLICE.')
  return
endif

nslice = fel_import_slice_count(bunch, slice_spacing, prm%n_slice)

! The bunch moments, in Genesis's analyse form. They are unweighted, with strict window
! bounds, so the two extreme particles are excluded as Genesis's eval defaults do.

call analyse_window (s, gam, x, y, xp, yp, 0.0_rp, ttotal, &
                     gavg, xavg, pxavg, yavg, pyavg, ex, ey, bx, by, ax, ay)

mom = [gavg, xavg, pxavg, yavg, pyavg, ex, ey, bx, by, ax, ay]
if (present(moments_out)) moments_out = mom

! The beam container.

p0_mc = sqrt(gamma0**2 - 1)
fbeam%p0c = p0_mc * m_electron
fbeam%phi0 = 0
fbeam%wavelength = lambda0
fbeam%slice_spacing = slice_spacing
fbeam%n_wavelength = fel_n_wavelength(slice_spacing, lambda0, err_flag)
if (err_flag) return
fbeam%s0 = 0
fbeam%beamlet_size = prm%beamlet_size
fbeam%one4one = .false.
if (allocated(fbeam%slice)) deallocate(fbeam%slice)
allocate (fbeam%slice(nslice))

! The slice loop (manual sec-import). Slice centers are at
! (islice-1)*slice_spacing. Candidates come from the dslen window, with strict
! inequalities.

dslen = prm%slice_width * ttotal
mpart = prm%n_particle_per_slice / prm%beamlet_size
ks_l = twopi / lambda0
rule_seen = 0
floor_worst = 0

allocate (cg(prm%n_particle_per_slice), cx(prm%n_particle_per_slice), cy(prm%n_particle_per_slice), cpx(prm%n_particle_per_slice), cpy(prm%n_particle_per_slice), &
          theta(prm%n_particle_per_slice), wk(prm%n_particle_per_slice))

! The weight load counts the electrons of all the slices once, so the charge of every
! slice's sampling window is summed before the first slice is loaded.

if (shot_noise .and. prm%noise_method == fel_noise_weight$) then
  w_part = 0
  do islice = 1, nslice
    sloc = (islice - 1) * slice_spacing
    do i = 1, nalive
      if (s(i) > sloc - 0.5_rp*dslen .and. s(i) < sloc + 0.5_rp*dslen) w_part = w_part + wt(i)
    enddo
  enddo
  call fel_weight_start (weight_draw, w_part * slice_spacing / dslen, .false.)
endif

do islice = 1, nslice
  sloc = (islice - 1) * slice_spacing

  ! Candidates: window membership and the weighted current from the same window.
  ncand = 0
  cur = 0
  do i = 1, nalive
    if (s(i) > sloc - 0.5_rp*dslen .and. s(i) < sloc + 0.5_rp*dslen) then
      cur = cur + wt(i)
      if (ncand < mpart) then          ! Keep up to mpart directly. Excess handled below.
        ncand = ncand + 1
        cg(ncand) = gam(i); cx(ncand) = x(i); cy(ncand) = y(i)
        cpx(ncand) = xp(i) * gam(i)    ! Genesis's slope-to-momentum conversion.
        cpy(ncand) = yp(i) * gam(i)
      else
        ! Genesis copies every candidate, then deletes at random (removeParticles:
        ! overwrite a random index with the last, and shrink). That equals
        ! reservoir-style replacement only if the transcription keeps Genesis's exact
        ! rule. So the rule is transcribed: append, then delete. Appending needs storage,
        ! so it is done in two passes instead.
        ncand = ncand + 1              ! Count only. Second pass below when oversized.
      endif
    endif
  enddo
  cur = cur * c_light / dslen                       ! c*sum(w)/dslen

  ! The slice's seeds, mpart_s, are mpart unless the slice holds too few electrons for
  ! that many beamlets (fel_beamlet_count). The candidates are then removed down to
  ! mpart_s by the same rule, and none is interpolated.

  mpart_s = mpart
  if (quiet_start) mpart_s = fel_beamlet_count (cur * slice_spacing / (c_light * e_charge), mpart, &
                                                prm%beamlet_min_electrons)
  npart_s = mpart_s * prm%beamlet_size

  ! A slice with no charge has no particles, with the noise or without it.

  if (prm%skip_empty .and. cur <= 0) mpart_s = 0
  if (mpart_s == 0) then
    sl => fbeam%slice(islice)
    call fel_slice_reallocate (sl, 1)
    sl%n = 0
    sl%m_ind = 1
    cycle
  endif

  if (ncand > mpart_s) then
    ! Second pass, transcribing removeParticles (gather_and_remove).
    call gather_and_remove ()
  endif

  call fill_slice ()
enddo

if (shot_noise) then
  if (quiet_start) then
    call fel_report_noise (rule_seen, floor_worst, tally, prm%beamlet_min_electrons)
  else
    call fel_report_noise (rule_seen, floor_worst, tally)
  endif
endif

err_flag = .false.

!------------------------------------------------------------------------------
contains

!+
! Subroutine gather_and_remove ()
!
! Routine to gather every window candidate, then apply Genesis's removeParticles:
! overwrite a random index with the last and shrink until mpart_s remain. The gather needs
! its own storage, since there can be far more candidates than npart.
!-

subroutine gather_and_remove ()

real(rp), allocatable :: ag(:), axx(:), ayy(:), apx(:), apy(:)
integer m, k
real(rp) uu

allocate (ag(ncand), axx(ncand), ayy(ncand), apx(ncand), apy(ncand))
m = 0
do k = 1, nalive
  if (s(k) > sloc - 0.5_rp*dslen .and. s(k) < sloc + 0.5_rp*dslen) then
    m = m + 1
    ag(m) = gam(k); axx(m) = x(k); ayy(m) = y(k)
    apx(m) = xp(k) * gam(k); apy(m) = yp(k) * gam(k)
  endif
enddo

do while (m > mpart_s)                               ! removeParticles's exact rule.
  call ran_uniform (uu)
  k = int(m * uu) + 1
  if (k > m) k = m
  ag(k) = ag(m); axx(k) = axx(m); ayy(k) = ayy(m)
  apx(k) = apx(m); apy(k) = apy(m)
  m = m - 1
enddo

cg(1:mpart_s) = ag(1:mpart_s); cx(1:mpart_s) = axx(1:mpart_s); cy(1:mpart_s) = ayy(1:mpart_s)
cpx(1:mpart_s) = apx(1:mpart_s); cpy(1:mpart_s) = apy(1:mpart_s)
ncand = mpart_s

end subroutine gather_and_remove

!..............................................................................
!+
! Subroutine fill_slice ()
!
! Routine to bring the candidate set to mpart_s seeds, with Genesis's addParticles when
! short. It then refills theta, mirrors each seed into beamlet_size copies, imposes the
! shot noise and stores the slice.
!-

subroutine fill_slice ()

real(rp) g1, x1, y1, px1, py1, g2, x2, y2, px2, py2, rmin, r, tmp, uu
real(rp) gam_p, beta_p
integer nd, nd0, k, j, n1, n2, i1, i2

! addParticles (sec-import): an empty set gets one filler at the reference energy. A
! singleton is mirrored. Then interpolate up to mpart_s.

nd = ncand
if (nd == 0) then
  cg(1) = gamma0; cx(1) = 0; cy(1) = 0; cpx(1) = 0; cpy(1) = 0
  nd = 1
endif
if (nd == 1 .and. mpart_s > 1) then
  cg(2) = cg(1); cx(2) = cx(1); cy(2) = cy(1); cpx(2) = cpx(1); cpy(2) = cpy(1)
  nd = 2
endif

if (nd < mpart_s) then
  ! Normalize the five coordinates to zero mean and unit rms. Cold dimensions keep scale
  ! 1, as in Genesis.
  g1 = sum(cg(1:nd))/nd;   g2 = sqrt(abs(sum(cg(1:nd)**2)/nd - g1**2))
  x1 = sum(cx(1:nd))/nd;   x2 = sqrt(abs(sum(cx(1:nd)**2)/nd - x1**2))
  y1 = sum(cy(1:nd))/nd;   y2 = sqrt(abs(sum(cy(1:nd)**2)/nd - y1**2))
  px1 = sum(cpx(1:nd))/nd; px2 = sqrt(abs(sum(cpx(1:nd)**2)/nd - px1**2))
  py1 = sum(cpy(1:nd))/nd; py2 = sqrt(abs(sum(cpy(1:nd)**2)/nd - py1**2))
  if (g2 == 0)  then; g2 = 1;  else; g2 = 1/g2;   endif
  if (x2 == 0)  then; x2 = 1;  else; x2 = 1/x2;   endif
  if (y2 == 0)  then; y2 = 1;  else; y2 = 1/y2;   endif
  if (px2 == 0) then; px2 = 1; else; px2 = 1/px2; endif
  if (py2 == 0) then; py2 = 1; else; py2 = 1/py2; endif
  cg(1:nd) = (cg(1:nd) - g1) * g2
  cx(1:nd) = (cx(1:nd) - x1) * x2
  cy(1:nd) = (cy(1:nd) - y1) * y2
  cpx(1:nd) = (cpx(1:nd) - px1) * px2
  cpy(1:nd) = (cpy(1:nd) - py1) * py2

  nd0 = nd                                         ! Parents only from the originals.
  do while (nd < mpart_s)
    call ran_uniform (uu)
    n1 = int(nd0 * uu) + 1
    if (n1 > nd0) n1 = nd0
    rmin = 1e9_rp
    n2 = n1
    do k = 1, nd0                                  ! Nearest neighbor, random metric.
      if (k == n1) cycle                           ! Genesis's distance skips self.
      tmp = cg(n1)-cg(k);  call ran_uniform (uu);  r = tmp*tmp*uu
      tmp = cx(n1)-cx(k);  call ran_uniform (uu);  r = r + tmp*tmp*uu
      tmp = cy(n1)-cy(k);  call ran_uniform (uu);  r = r + tmp*tmp*uu
      tmp = cpx(n1)-cpx(k); call ran_uniform (uu); r = r + tmp*tmp*uu
      tmp = cpy(n1)-cpy(k); call ran_uniform (uu); r = r + tmp*tmp*uu
      if (r < rmin) then
        n2 = k
        rmin = r
      endif
    enddo
    nd = nd + 1
    call ran_uniform (uu)
    cg(nd) = 0.5_rp*(cg(n1)+cg(n2)) + (2*uu-1)*(cg(n1)-cg(n2))
    call ran_uniform (uu)
    cx(nd) = 0.5_rp*(cx(n1)+cx(n2)) + (2*uu-1)*(cx(n1)-cx(n2))
    call ran_uniform (uu)
    cpx(nd) = 0.5_rp*(cpx(n1)+cpx(n2)) + (2*uu-1)*(cpx(n1)-cpx(n2))
    call ran_uniform (uu)
    cy(nd) = 0.5_rp*(cy(n1)+cy(n2)) + (2*uu-1)*(cy(n1)-cy(n2))
    call ran_uniform (uu)
    cpy(nd) = 0.5_rp*(cpy(n1)+cpy(n2)) + (2*uu-1)*(cpy(n1)-cpy(n2))
  enddo

  cg(1:nd) = cg(1:nd)/g2 + g1                      ! Scale back.
  cx(1:nd) = cx(1:nd)/x2 + x1
  cy(1:nd) = cy(1:nd)/y2 + y1
  cpx(1:nd) = cpx(1:nd)/px2 + px1
  cpy(1:nd) = cpy(1:nd)/py2 + py1
endif

! theta is refilled new over one beamlet spacing (sec-import). Then the beamlets are
! mirrored: seed i lands at beamlet_size consecutive indices. Without the quiet start the
! copies keep their coordinates and every phase is its own uniform draw. That load has
! macroparticle noise at every harmonic, as a real bunch has.

do k = 1, mpart_s
  call ran_uniform (uu)
  wk(k) = (twopi / prm%beamlet_size) * uu
enddo
do k = mpart_s, 1, -1
  i1 = k
  i2 = prm%beamlet_size * (k-1)
  do j = 0, prm%beamlet_size - 1
    cg(i2+j+1) = cg(i1); cx(i2+j+1) = cx(i1); cy(i2+j+1) = cy(i1)
    cpx(i2+j+1) = cpx(i1); cpy(i2+j+1) = cpy(i1)
    theta(i2+j+1) = wk(i1) + j * twopi / prm%beamlet_size
  enddo
enddo

! Uniform weights from the window current (Genesis's dQ semantics).

w_part = cur * slice_spacing / (c_light * npart_s)
sl => fbeam%slice(islice)
call fel_slice_reallocate (sl, npart_s)
sl%n = npart_s
sl%weight(1:npart_s) = w_part

! A slice is fbeam%n_wavelength periods long and holds the charge of all of them, so its
! macroparticles stand over all its periods, on one even grid (fel_slice_fill). The
! draws above are still taken, so the random numbers after them are the same.

if (quiet_start .and. fbeam%n_wavelength > 1) call fel_slice_fill (mpart_s, prm%beamlet_size, fbeam%n_wavelength, theta)
if (.not. quiet_start) then
  do k = 1, npart_s
    call ran_uniform (uu)
    theta(k) = twopi * fbeam%n_wavelength * uu
  enddo
endif

! Then the shared noise with ne = charge/e, skipped for empty slices as in Genesis. Then
! the stored chart: z = beta*theta/ks, px = (gamma*beta_x)/p0_mc.

ne = anint(cur * slice_spacing / (e_charge * c_light))

! Noise where the input file asks for it. Genesis's importdistribution applies it whether or
! not its shotnoise flag says so. This port applies it only with shot_noise = true.

! The weight load counts into every slice with charge, a slice under half an electron too.

if ((ne > 0 .or. (prm%noise_method == fel_noise_weight$ .and. cur > 0)) .and. shot_noise) then
  call fel_impose_noise (sl, theta(1:npart_s), npart_s, quiet_start, &
                         prm%beamlet_size, grid_half_width, grid_n_pts, islice, prm%noise_method, weight_draw, &
                         tally, rule, floor_nl, err_flag)
  if (err_flag) return
  if (mpart_s < mpart) tally%n_slice_thin = tally%n_slice_thin + 1
  rule_seen = max(rule_seen, rule)
  floor_worst = max(floor_worst, floor_nl)

  ! Under the weight load a beamlet none of whose copies drew an electron is not loaded.

  if (prm%noise_method == fel_noise_weight$) then
    call fel_loaded_beamlets (sl%weight, npart_s, prm%beamlet_size, keep_w, n_keep_w)
    if (n_keep_w < npart_s) then
      cg(1:n_keep_w) = cg(keep_w(1:n_keep_w));    cx(1:n_keep_w) = cx(keep_w(1:n_keep_w))
      cy(1:n_keep_w) = cy(keep_w(1:n_keep_w));    cpx(1:n_keep_w) = cpx(keep_w(1:n_keep_w))
      cpy(1:n_keep_w) = cpy(keep_w(1:n_keep_w));  theta(1:n_keep_w) = theta(keep_w(1:n_keep_w))
      sl%weight(1:n_keep_w) = sl%weight(keep_w(1:n_keep_w))
      npart_s = n_keep_w
      sl%n = npart_s
      tally%n_slice_thin = tally%n_slice_thin + 1
    endif
    if (npart_s == 0) then
      sl%m_ind = 1
      return
    endif
  endif
endif
sl%m_ind = fel_m_ind (sl, beamlet_groups(npart_s, prm%beamlet_size), &
                      npart_s / prm%beamlet_size)

do k = 1, npart_s
  gam_p = cg(k)
  beta_p = sqrt(gam_p**2 - 1) / gam_p
  sl%x(k) = cx(k);  sl%px(k) = cpx(k) / p0_mc
  sl%y(k) = cy(k);  sl%py(k) = cpy(k) / p0_mc
  sl%z(k) = beta_p * theta(k) / ks_l
  sl%pz(k) = (sqrt(gam_p**2 - 1) - p0_mc) / p0_mc
enddo

end subroutine fill_slice

end subroutine fel_import_bunch

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Function fel_import_slice_count (bunch, slice_spacing, n_slice_stated) result (n_slice)
!
! Routine to return the number of slices into which fel_import_bunch resamples a bunch.
! It is the stated number, or else the length of the bunch in slices, rounded, which is
! the rule of Genesis (manual sec-import).
!
! Input:
!   bunch          -- bunch_struct: The bunch to resample.
!   slice_spacing  -- real(rp): Slice spacing [m].
!   n_slice_stated -- integer: Stated number of slices, below 1 where none is stated.
!
! Output:
!   n_slice        -- integer: Number of slices, at least 1.
!-

function fel_import_slice_count (bunch, slice_spacing, n_slice_stated) result (n_slice)

type (bunch_struct), target :: bunch
type (coord_struct), pointer :: cp
real(rp) slice_spacing, p_mc, s, s_min, s_max
integer n_slice_stated, n_slice, ip

!

n_slice = n_slice_stated
if (n_slice >= 1) return

s_min = huge(1.0_rp);  s_max = -huge(1.0_rp)
do ip = 1, size(bunch%particle)
  cp => bunch%particle(ip)
  if (cp%state /= alive$) cycle
  p_mc = (1 + cp%vec(6)) * cp%p0c / m_electron
  s = cp%vec(5) * sqrt(p_mc**2 + 1) / p_mc         ! z/beta, toward the head
  s_min = min(s_min, s);  s_max = max(s_max, s)
enddo

n_slice = 1
if (s_max > s_min) n_slice = max(1, nint((s_max - s_min) / slice_spacing))

end function fel_import_slice_count

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine analyse_window (s, gam, x, y, xp, yp, s0, s1, gavg, xavg, pxavg, yavg, pyavg,
!                            ex, ey, bx, by, ax, ay)
!
! Routine to compute Genesis's analyse moments (manual sec-import): unweighted
! means, variances and Twiss over the particles with s0 < s < s1, on the slopes. The
! emittance is ex = sqrt(|var_x*var_px - cov^2|)*gavg, a normalized emittance through
! the mean energy. bx = var_x*gavg/ex and ax = -cov*gavg/ex. The moments are unweighted
! on purpose (module header).
!
! Input:
!   s(:)          -- real(rp): Window positions z/beta [m], min-shifted to zero.
!   gam(:)        -- real(rp): Lorentz factors.
!   x(:), y(:)    -- real(rp): Transverse positions [m].
!   xp(:), yp(:)  -- real(rp): Transverse slopes.
!   s0, s1        -- real(rp): Window bounds. Only particles with s0 < s < s1 count
!                     (strict, so the two extreme particles are excluded, as Genesis's
!                     eval defaults do).
!
! Output:
!   gavg          -- real(rp): Mean gamma.
!   xavg, yavg    -- real(rp): Mean positions [m].
!   pxavg, pyavg  -- real(rp): Mean slopes.
!   ex, ey        -- real(rp): Normalized emittances through the mean energy.
!   bx, by        -- real(rp): Twiss beta functions [m].
!   ax, ay        -- real(rp): Twiss alpha functions.
!-

subroutine analyse_window (s, gam, x, y, xp, yp, s0, s1, gavg, xavg, pxavg, yavg, pyavg, ex, ey, bx, by, ax, ay)

real(rp) s(:), gam(:), x(:), y(:), xp(:), yp(:)
real(rp) s0, s1, gavg, xavg, pxavg, yavg, pyavg, ex, ey, bx, by, ax, ay
real(rp) a1, a2, b1, b2, ab, c1, c2, d1, d2, cd, e1, scl
integer i, ncount

!

ncount = 0
a1 = 0; a2 = 0; b1 = 0; b2 = 0; ab = 0
c1 = 0; c2 = 0; d1 = 0; d2 = 0; cd = 0
e1 = 0

do i = 1, size(s)
  if (s(i) <= s0 .or. s(i) >= s1) cycle
  ncount = ncount + 1
  a1 = a1 + x(i);   a2 = a2 + x(i)**2
  b1 = b1 + xp(i);  b2 = b2 + xp(i)**2
  ab = ab + x(i)*xp(i)
  c1 = c1 + y(i);   c2 = c2 + y(i)**2
  d1 = d1 + yp(i);  d2 = d2 + yp(i)**2
  cd = cd + y(i)*yp(i)
  e1 = e1 + gam(i)
enddo

if (ncount > 0) then
  scl = 1.0_rp / ncount
  gavg = e1*scl
  xavg = a1*scl;  pxavg = b1*scl
  yavg = c1*scl;  pyavg = d1*scl
  a2 = a2*scl; b2 = b2*scl; ab = ab*scl
  c2 = c2*scl; d2 = d2*scl; cd = cd*scl
else
  gavg = 0; xavg = 0; pxavg = 0; yavg = 0; pyavg = 0
  a2 = 0; b2 = 0; ab = 0; c2 = 0; d2 = 0; cd = 0
endif

ex = sqrt(abs((a2 - xavg**2)*(b2 - pxavg**2) - (ab - xavg*pxavg)**2)) * gavg
ey = sqrt(abs((c2 - yavg**2)*(d2 - pyavg**2) - (cd - yavg*pyavg)**2)) * gavg
bx = (a2 - xavg**2) / ex * gavg
by = (c2 - yavg**2) / ey * gavg
ax = -(ab - xavg*pxavg) * gavg / ex
ay = -(cd - yavg*pyavg) * gavg / ey

end subroutine analyse_window

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!+
! Subroutine fel_write_genesis4_distribution (bunch, file_name, err_flag)
!
! Routine to write a bunch_struct as a Genesis 1.3 v4 distribution file. This is the
! &importdistribution input, and not a dump. The file has flat datasets t [s],
! p [gamma*beta], x, y [m], xp, yp [slopes], and the total charge. t is the arrival time
! t - t_ref = -z/(beta*c), so Genesis's s = -c*t is this port's window position z/beta.
! Both codes then bin the same particle set the same way (manual sec-import).
! Dead particles are skipped.
!
! Input:
!   bunch       -- bunch_struct: Bunch to write.
!   file_name   -- character(*): File to create.
!
! Output:
!   err_flag    -- logical: Set True on error, False otherwise.
!-

subroutine fel_write_genesis4_distribution (bunch, file_name, err_flag)

type (bunch_struct), target :: bunch
type (coord_struct), pointer :: cp

integer(hid_t) f_id
integer ip, i, nalive, h5_err
real(rp) p_mc, g
real(rp), allocatable :: t(:), p(:), x(:), y(:), xp(:), yp(:)
logical err_flag, err
character(*) file_name
character(*), parameter :: r_name = 'fel_write_genesis4_distribution'

!

err_flag = .true.

nalive = count(bunch%particle%state == alive$)
if (nalive < 1) then
  call out_io (s_error$, r_name, 'BUNCH HAS NO LIVE PARTICLES.')
  return
endif

allocate (t(nalive), p(nalive), x(nalive), y(nalive), xp(nalive), yp(nalive))

i = 0
do ip = 1, size(bunch%particle)
  cp => bunch%particle(ip)
  if (cp%state /= alive$) cycle
  i = i + 1
  p_mc = (1 + cp%vec(6)) * cp%p0c / m_electron
  g = sqrt(p_mc**2 + 1)
  t(i) = -cp%vec(5) * g / (p_mc * c_light)         ! t - t_ref
  p(i) = p_mc
  x(i) = cp%vec(1);  y(i) = cp%vec(3)
  xp(i) = cp%vec(2) / (1 + cp%vec(6))
  yp(i) = cp%vec(4) / (1 + cp%vec(6))
enddo

call hdf5_open_file (file_name, 'WRITE', f_id, err);  if (err) return

call hdf5_write_dataset_real (f_id, 'charge', [sum(bunch%particle%charge, mask = bunch%particle%state == alive$)], err)
if (err) return
call hdf5_write_dataset_real (f_id, 't',  t,  err);  if (err) return
call hdf5_write_dataset_real (f_id, 'p',  p,  err);  if (err) return
call hdf5_write_dataset_real (f_id, 'x',  x,  err);  if (err) return
call hdf5_write_dataset_real (f_id, 'y',  y,  err);  if (err) return
call hdf5_write_dataset_real (f_id, 'xp', xp, err);  if (err) return
call hdf5_write_dataset_real (f_id, 'yp', yp, err);  if (err) return

call H5Fclose_f (f_id, h5_err)

err_flag = .false.

end subroutine fel_write_genesis4_distribution

end module fel_import_mod
