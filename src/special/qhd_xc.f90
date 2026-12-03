! $Id$

!  Exchange-correlation forces on an electron gas in Cartesian geometry.
!  Used with qhd_pressure and qhd_bohm:
!    lexchange_term  Dirac exchange at T = 0,
!    lxc_term        local XC free energy (Groth et al.) at the kT of qhd_pressure; replaces
!                    lexchange_term,
!    lxc_gradient    XC gradient correction (Sjostrom and Daligault), T = 0 coefficient.
!  List qhd_xc after qhd_bohm so that their time-step bounds add up.
!
!  References:
!    XC free energy: S. Groth, T. Dornheim, T. Sjostrom, F. D. Malone, W. M. C. Foulkes and
!      M. Bonitz, Phys. Rev. Lett. 119, 135001 (2017), arXiv:1703.08074 (see fxc_unpolarized).
!    XC gradient correction: T. Sjostrom and J. Daligault, Phys. Rev. B 90, 155109 (2014),
!      arXiv:1408.1380. On-top pair density: G. G. Spink, R. J. Needs and N. D. Drummond, Phys.
!      Rev. B 88, 085121 (2013), arXiv:1307.5794, eq. 2 and Table III (zeta = 0).

!** AUTOMATIC CPARAM.INC GENERATION ****************************
! Declare (for generation of special_dummies.inc) the number of f array
! variables and auxiliary variables added by this module

! CPARAM logical, parameter :: lspecial = .true.

! MVAR CONTRIBUTION 0
! MAUX CONTRIBUTION 3

!***************************************************************
module Special

  use Cdata
  use Quiet
  use Messages

  implicit none

  include '../special.h'

  logical :: lexchange_term = .false.
  logical :: lxc_term = .false.
  logical :: lxc_gradient = .false.
  real(KIND=rkind8) :: m_particle_cgs = 0.0d0
  real :: table_ratio_min = 0.01
  real :: table_ratio_max = 100.0
  integer :: ntable = 2000
  integer :: xc_stencil_order = 0

  real(KIND=rkind8) :: m_particle = 0.0d0
  real, pointer :: kT => null()
  real(KIND=rkind8) :: e2_code = 0.0d0
  real :: qhd_exchange_coeff = 0.0
  real :: inv_m_particle = 0.0
  real :: xc_gradient_coeff = 0.0
  integer :: iexchange_pressure = 0
  integer :: ixc_pressure = 0
  integer :: ixc_gradient_pressure = 0

  real :: lnrho_table_min = 0.0
  real :: dlnrho_table = 1.0
  real, dimension(:), allocatable :: xc_cs2_table, xc_pressure_table
  real, dimension(:), allocatable :: gx_table, gx_u_table, gx_uu_table

! ln(rho) at the ends of the r_s ranges of the two fits; one warning per processor and fit.
  real :: lnrho_xc_min = 0.0
  real :: lnrho_xc_max = 0.0
  real :: lnrho_gradient_max = 0.0
  logical :: lxc_range_warned = .false.
  logical :: lgradient_range_warned = .false.

  logical, dimension(3) :: lactive = .false.

! Central-difference weights of the mixed stencil (qhd_stencils.f90).
  integer :: stencil_reach = 0
  real, dimension(:), allocatable :: d1_weight, d2_weight

  namelist /special_init_pars/ lexchange_term, lxc_term, lxc_gradient, m_particle_cgs, &
                               table_ratio_min, table_ratio_max, ntable, xc_stencil_order

  namelist /special_run_pars/ lexchange_term, lxc_term, lxc_gradient, m_particle_cgs, &
                              table_ratio_min, table_ratio_max, ntable, xc_stencil_order

  contains
!***********************************************************************
    subroutine register_special()

      use FArrayManager

      call svn_id("$Id$")

      call farray_register_auxiliary('exchange_pressure',iexchange_pressure)
      call farray_append_aux_var(',exchange_pressure',naux+naux_com < maux+maux_com)
      if (lroot) write(15,*) 'exchange_pressure = fltarr(mx,my,mz)*one'

      call farray_register_auxiliary('xc_pressure',ixc_pressure)
      call farray_append_aux_var(',xc_pressure',naux+naux_com < maux+maux_com)
      if (lroot) write(15,*) 'xc_pressure = fltarr(mx,my,mz)*one'

      call farray_register_auxiliary('xc_gradient_pressure',ixc_gradient_pressure)
      call farray_append_aux_var(',xc_gradient_pressure',naux+naux_com < maux+maux_com)
      if (lroot) write(15,*) 'xc_gradient_pressure = fltarr(mx,my,mz)*one'

    endsubroutine register_special
!***********************************************************************
    subroutine initialize_special(f)

      use EquationOfState, only: rho0
      use SharedVariables, only: get_shared_variable

      real, contiguous, dimension(:,:,:,:) :: f

      m_particle = m_particle_cgs/unit_mass
      lactive = (/ nxgrid/=1, nygrid/=1, nzgrid/=1 /)

      if (lexchange_term .or. lxc_term .or. lxc_gradient) then
        if (.not.ldensity .or. .not.lhydro) &
            call fatal_error('initialize_special','XC terms require DENSITY and HYDRO')
        if (lcylindrical_coords .or. lspherical_coords) &
            call fatal_error('initialize_special','XC terms require Cartesian coordinates')
        if (ldensity_nolog) &
            call fatal_error('initialize_special','XC terms require logarithmic density')
        if (unit_system/='cgs') &
            call fatal_error('initialize_special','XC terms require unit_system=cgs')
        if (m_particle<=0.0d0) &
            call fatal_error('initialize_special', 'set m_particle_cgs>0 (special_init_pars/run_pars)')
        if (lxc_term) call get_shared_variable('qhd_kT', kT, &
            caller='initialize_special of qhd_xc: lxc_term takes kT from qhd_pressure')
        if (lexchange_term .and. lxc_term) &
            call fatal_error('initialize_special', &
                'lexchange_term and lxc_term both include exchange; set one of them to F')
        if (ntable<2 .or. table_ratio_min<=0.0 .or. table_ratio_max<=table_ratio_min) &
            call fatal_error('initialize_special', 'need ntable>=2 and 0<table_ratio_min<table_ratio_max')

        e2_code = e_cgs**2/(dble(unit_energy)*dble(unit_length))
        qhd_exchange_coeff = real((3.0d0/(4.0d0*atan(1.0d0)))**(1.0d0/3.0d0)*e2_code/(3.0d0*m_particle))
        inv_m_particle = real(1.0d0/m_particle)
        xc_gradient_coeff = real(0.25d0*dble(hbar)**2/m_particle**2)

        if (lxc_gradient) call check_gradient_grid()
        if (lxc_term .or. lxc_gradient) call build_tables(rho0)
        if (lxc_term .or. lxc_gradient) call set_fit_density_ranges()
        if (lexchange_term) call check_exchange_temperature()
      endif

      call keep_compiler_quiet(f)

    endsubroutine initialize_special
!***********************************************************************
    subroutine check_gradient_grid()

! Grid requirements of the third derivatives of the gradient force; sets the mixed stencils.

      if (any(lactive .and. .not.lequidist)) &
          call fatal_error('check_gradient_grid','lxc_gradient requires equidistant grids')
      if (nghost<2) &
          call fatal_error('check_gradient_grid','lxc_gradient requires a DERIV module with nghost>=2')
      if (trim(der2_type)/='standard') &
          call fatal_error('check_gradient_grid',"lxc_gradient requires der2_type='standard'")

      if (xc_stencil_order == 0) xc_stencil_order = 2*nghost
      if (xc_stencil_order < 2 .or. xc_stencil_order > 2*nghost .or. mod(xc_stencil_order, 2) /= 0) &
          call fatal_error('check_gradient_grid', &
              'xc_stencil_order must be even and between 2 and 2*nghost (0 selects 2*nghost)')

      stencil_reach = xc_stencil_order/2
      if (allocated(d1_weight)) deallocate(d1_weight, d2_weight)
      allocate(d1_weight(stencil_reach), d2_weight(0:stencil_reach))
      d1_weight = first_derivative_weights(stencil_reach)
      d2_weight = second_derivative_weights(stencil_reach)

    endsubroutine check_gradient_grid
!***********************************************************************
    subroutine check_exchange_temperature()

! Warn if qhd_pressure is in the build with kT > 0, while the Dirac exchange is the one at T = 0.

      use SharedVariables, only: get_shared_variable

      real, pointer :: gas_kT
      integer :: ierr

      call get_shared_variable('qhd_kT', gas_kT, ierr, caller='check_exchange_temperature')
      if (ierr /= 0) return

      if (gas_kT > 0.0) call warning('check_exchange_temperature', &
          'lexchange_term is the T = 0 exchange, but kT of qhd_pressure is positive; see lxc_term')

    endsubroutine check_exchange_temperature
!***********************************************************************
    subroutine set_fit_density_ranges()

! ln(rho) at r_s = 20 (the lower end of both fits), 0.1 (XC free energy) and 0.5 (pair density).

      lnrho_xc_min = lnrho_of_rs(20.0d0)
      lnrho_xc_max = lnrho_of_rs(0.1d0)
      lnrho_gradient_max = lnrho_of_rs(0.5d0)

    endsubroutine set_fit_density_ranges
!***********************************************************************
    function lnrho_of_rs(rs) result(lnrho)

! ln of rho = m n at the density parameter rs, with n = 3/(4 pi (rs a_B)^3).

      real(KIND=rkind8), intent(in) :: rs
      real :: lnrho

      real(KIND=rkind8) :: pi_d, bohr

      pi_d = 4.0d0*atan(1.0d0)
      bohr = dble(hbar)**2/(m_particle*e2_code)

      lnrho = real(log(m_particle*3.0d0/(4.0d0*pi_d*(rs*bohr)**3)))

    endfunction lnrho_of_rs
!***********************************************************************
    subroutine build_tables(rho_ref)

! Tabulate against ln(rho), for table_ratio_min*rho_ref to table_ratio_max*rho_ref: cs2 and pressure
! of the local XC free energy, and gamma of the gradient term with its first and second derivatives
! in ln(n) (fourth-order central differences along the table, on two more nodes at each end).

      real, intent(in) :: rho_ref

      real(KIND=rkind8), dimension(ntable+4) :: gx_ext
      real(KIND=rkind8) :: n, h, xc_cs2, xc_pressure
      real :: lnrho_max
      integer :: i

      if (allocated(xc_cs2_table)) deallocate(xc_cs2_table, xc_pressure_table)
      if (allocated(gx_table)) deallocate(gx_table, gx_u_table, gx_uu_table)
      allocate(xc_cs2_table(ntable), xc_pressure_table(ntable))
      allocate(gx_table(ntable), gx_u_table(ntable), gx_uu_table(ntable))
      xc_cs2_table = 0.0
      xc_pressure_table = 0.0
      gx_table = 0.0
      gx_u_table = 0.0
      gx_uu_table = 0.0

      lnrho_table_min = log(table_ratio_min*rho_ref)
      lnrho_max = log(table_ratio_max*rho_ref)
      dlnrho_table = (lnrho_max - lnrho_table_min)/real(ntable-1)
      h = dble(dlnrho_table)

      if (lxc_term) then
        do i = 1, ntable
          n = exp(dble(lnrho_table_min) + dble(i-1)*h)/m_particle
          call xc_gas(n, dble(kT), xc_cs2, xc_pressure)
          xc_cs2_table(i) = real(xc_cs2)
          xc_pressure_table(i) = real(xc_pressure)
        enddo
      endif

      if (lxc_gradient) then
        do i = 1, ntable+4
          n = exp(dble(lnrho_table_min) + dble(i-3)*h)/m_particle
          gx_ext(i) = xc_gradient_gamma(n)
        enddo
        do i = 1, ntable
          gx_table(i) = real(gx_ext(i+2))
          gx_u_table(i) = real((-gx_ext(i+4) + 8.0d0*gx_ext(i+3) - 8.0d0*gx_ext(i+1) + gx_ext(i)) &
                               /(12.0d0*h))
          gx_uu_table(i) = real((-gx_ext(i+4) + 16.0d0*gx_ext(i+3) - 30.0d0*gx_ext(i+2) &
                                 + 16.0d0*gx_ext(i+1) - gx_ext(i))/(12.0d0*h**2))
        enddo
      endif

      if (lroot) then
        if (lxc_term) print*, 'build_tables: XC free energy of Groth et al. (2017) at kT =', kT
        if (lxc_gradient) print*, 'build_tables: XC gradient gamma at rho =', rho_ref, ':', &
            real(xc_gradient_gamma(dble(rho_ref)/m_particle))
      endif

    endsubroutine build_tables
!***********************************************************************
    function xc_gradient_gamma(n) result(gamma)

! gamma = 4 n g_xc (atomic units), with g_xc = 2 pi gamma_G^2 / ((1 - g0) k_F^4) from Sjostrom and
! Daligault, eqs. 2-7, gamma_G = 1/4 - (k_F^2/4 pi) d^2(n eps_c)/dn^2 and g0 the on-top pair density.

      real(KIND=rkind8), intent(in) :: n
      real(KIND=rkind8) :: gamma

      real(KIND=rkind8), parameter :: h = 1.0d-3
      real(KIND=rkind8) :: pi_d, bohr, rs, n_au, k_fermi, u, h_m2, h_m1, h_0, h_p1, h_p2
      real(KIND=rkind8) :: h_u, h_uu, gamma_g, g_xc

      pi_d = 4.0d0*atan(1.0d0)
      bohr = dble(hbar)**2/(m_particle*e2_code)
      rs = (3.0d0/(4.0d0*pi_d*n))**(1.0d0/3.0d0)/bohr
      n_au = 3.0d0/(4.0d0*pi_d*rs**3)
      k_fermi = (3.0d0*pi_d**2*n_au)**(1.0d0/3.0d0)

! d^2(n eps_c)/dn^2 = (h_uu - h_u)/n^2 with h(u) = n eps_c(n), u = ln n
      u = log(n_au)
      h_m2 = n_eps_c(exp(u - 2.0d0*h))
      h_m1 = n_eps_c(exp(u - h))
      h_0 = n_eps_c(n_au)
      h_p1 = n_eps_c(exp(u + h))
      h_p2 = n_eps_c(exp(u + 2.0d0*h))
      h_u = (-h_p2 + 8.0d0*h_p1 - 8.0d0*h_m1 + h_m2)/(12.0d0*h)
      h_uu = (-h_p2 + 16.0d0*h_p1 - 30.0d0*h_0 + 16.0d0*h_m1 - h_m2)/(12.0d0*h**2)

      gamma_g = 0.25d0 - k_fermi**2/(4.0d0*pi_d)*(h_uu - h_u)/n_au**2
      g_xc = 2.0d0*pi_d*gamma_g**2/((1.0d0 - on_top_pair_density(rs))*k_fermi**4)
      gamma = 4.0d0*n_au*g_xc

    endfunction xc_gradient_gamma
!***********************************************************************
    function n_eps_c(n_au) result(h)

! n eps_c in atomic units, eps_c(r_s) = f_xc(r_s, theta -> 0) - eps_x(r_s),
! eps_x = -(3/(4 pi)) (9 pi/4)^(1/3) / r_s.

      real(KIND=rkind8), intent(in) :: n_au
      real(KIND=rkind8) :: h

      real(KIND=rkind8) :: pi_d, rs

      pi_d = 4.0d0*atan(1.0d0)
      rs = (3.0d0/(4.0d0*pi_d*n_au))**(1.0d0/3.0d0)
      h = n_au*(fxc_unpolarized(rs, 0.0d0) &
                + 3.0d0/(4.0d0*pi_d)*(9.0d0*pi_d/4.0d0)**(1.0d0/3.0d0)/rs)

    endfunction n_eps_c
!***********************************************************************
    function on_top_pair_density(rs) result(g0)

! g(0) = (1/2) g_updown(0) of the unpolarized gas at T = 0, Spink et al. (2013), eq. 2 and
! Table III (zeta = 0), fitted for 0.5 <= r_s <= 20.

      real(KIND=rkind8), intent(in) :: rs
      real(KIND=rkind8) :: g0

      g0 = 0.5d0*(1.0d0 + 0.18315d0*sqrt(rs) - 0.0784043d0*rs) &
           /(1.0d0 + 1.02232d0*rs + 0.0837741d0*rs**3)

    endfunction on_top_pair_density
!***********************************************************************
    subroutine xc_gas(n, temperature, cs2, pressure)

! Pressure P_xc and isothermal sound speed squared cs2_xc = (1/m) dP_xc/dn of the
! exchange-correlation free energy per electron f(n) = f_xc(r_s(n), theta(n)) at fixed
! temperature. With u = ln n: P_xc = n f_u and dP_xc/dn = f_u + f_uu, by fourth-order
! central differences with the step h in u.

      real(KIND=rkind8), intent(in) :: n, temperature
      real(KIND=rkind8), intent(out) :: cs2, pressure

      real(KIND=rkind8), parameter :: h = 1.0d-3
      real(KIND=rkind8) :: u, f_m2, f_m1, f_0, f_p1, f_p2, f_u, f_uu

      u = log(n)
      f_m2 = xc_energy_per_electron(exp(u - 2.0d0*h), temperature)
      f_m1 = xc_energy_per_electron(exp(u - h), temperature)
      f_0 = xc_energy_per_electron(n, temperature)
      f_p1 = xc_energy_per_electron(exp(u + h), temperature)
      f_p2 = xc_energy_per_electron(exp(u + 2.0d0*h), temperature)

      f_u = (-f_p2 + 8.0d0*f_p1 - 8.0d0*f_m1 + f_m2)/(12.0d0*h)
      f_uu = (-f_p2 + 16.0d0*f_p1 - 30.0d0*f_0 + 16.0d0*f_m1 - f_m2)/(12.0d0*h**2)

      pressure = n*f_u
      cs2 = (f_u + f_uu)/m_particle

    endsubroutine xc_gas
!***********************************************************************
    function xc_energy_per_electron(n, temperature) result(f)

! Exchange-correlation free energy per electron, in code energy units, of the unpolarized
! uniform electron gas at the number density n and temperature kT = temperature.

      real(KIND=rkind8), intent(in) :: n, temperature

      real(KIND=rkind8) :: f
      real(KIND=rkind8) :: pi_d, hbar_d, bohr, hartree, rs, fermi_energy

      pi_d = 4.0d0*atan(1.0d0)
      hbar_d = dble(hbar)

      bohr = hbar_d**2/(m_particle*e2_code)
      hartree = m_particle*e2_code**2/hbar_d**2
      rs = (3.0d0/(4.0d0*pi_d*n))**(1.0d0/3.0d0)/bohr
      fermi_energy = hbar_d**2*(3.0d0*pi_d**2*n)**(2.0d0/3.0d0)/(2.0d0*m_particle)

      f = hartree*fxc_unpolarized(rs, temperature/fermi_energy)

    endfunction xc_energy_per_electron
!***********************************************************************
    function fxc_unpolarized(rs, theta) result(f)

! Exchange-correlation free energy per electron, in hartree, of the unpolarized uniform
! electron gas at the density parameter rs and the reduced temperature theta = kT/E_F:
! the fit of S. Groth, T. Dornheim, T. Sjostrom, F. D. Malone, W. M. C. Foulkes and
! M. Bonitz, Phys. Rev. Lett. 119, 135001 (2017) (arXiv:1703.08074): the Pade form of its
! Eq. (4) for xi = 0, with the constants of the authors' reference implementation, fxc.f90
! in github.com/agbonitz/xc_functional (ref. 83 of the paper), which this function follows.
! The paper gives the constants in its Supplemental Material.
! NOTE: that repository states no license
! The reduced temperature is cut at 1e-6, where the fit has reached its zero-temperature
! limit.

      real(KIND=rkind8), intent(in) :: rs, theta

      real(KIND=rkind8) :: f
      real(KIND=rkind8), parameter :: b1 = 0.34369020d0, b2 = 7.821595313560d0
      real(KIND=rkind8), parameter :: b3 = 0.3004839866620d0, b4 = 15.84434671250d0
      real(KIND=rkind8), parameter :: c1 = 0.87594420d0, c2 = -0.2301308435510d0
      real(KIND=rkind8), parameter :: d1 = 0.727008760d0, d2 = 2.382647341440d0
      real(KIND=rkind8), parameter :: d3 = 0.302212372510d0, d4 = 4.393477183950d0
      real(KIND=rkind8), parameter :: d5 = 0.7299513398450d0
      real(KIND=rkind8), parameter :: e1 = 0.253882140d0, e2 = 0.8157951385990d0
      real(KIND=rkind8), parameter :: e3 = 0.06468444104810d0, e4 = 15.09846204770d0
      real(KIND=rkind8), parameter :: e5 = 0.2307613574740d0

      real(KIND=rkind8) :: pi_d, lam, b5, th, th2, th4, tanh_1, tanh_sqrt
      real(KIND=rkind8) :: a, b, c, d, e

      pi_d = 4.0d0*atan(1.0d0)
      lam = (4.0d0/(pi_d*9.0d0))**(1.0d0/3.0d0)
! This relation ensures the Debye-Hueckel limit at high temperature.
      b5 = b3*sqrt(1.5d0)/lam

      th = max(theta, 1.0d-6)
      th2 = th**2
      th4 = th**4
      tanh_1 = tanh(1.0d0/th)
      tanh_sqrt = tanh(1.0d0/sqrt(th))

      a = 0.610887d0*tanh_1*(0.75d0 + 3.04363d0*th2 - 0.09227d0*th**3 + 1.7035d0*th4) &
          /(1.0d0 + 8.31051d0*th2 + 5.1105d0*th4)
      b = tanh_sqrt*(b1 + b2*th2 + b3*th4)/(1.0d0 + b4*th2 + b5*th4)
      d = tanh_sqrt*(d1 + d2*th2 + d3*th4)/(1.0d0 + d4*th2 + d5*th4)
      e = tanh_1*(e1 + e2*th2 + e3*th4)/(1.0d0 + e4*th2 + e5*th4)
      c = e*(c1 + c2*exp(-1.0d0/th))

      f = -(a + sqrt(rs)*b + rs*c)/(rs*(1.0d0 + sqrt(rs)*d + rs*e))

    endfunction fxc_unpolarized
!***********************************************************************
    subroutine init_special(f)

      real, contiguous, dimension(:,:,:,:) :: f

      call keep_compiler_quiet(f)

    endsubroutine init_special
!***********************************************************************
    subroutine pencil_criteria_special()

      if (lexchange_term .or. lxc_term .or. lxc_gradient) then
        lpenc_requested(i_lnrho) = .true.
        lpenc_requested(i_rho) = .true.
        lpenc_requested(i_glnrho) = .true.
      endif
      if (lxc_gradient) then
        lpenc_requested(i_hlnrho) = .true.
        lpenc_requested(i_del2lnrho) = .true.
      endif

    endsubroutine pencil_criteria_special
!***********************************************************************
    subroutine pencil_interdep_special(lpencil_in)

      logical, dimension(npencils) :: lpencil_in

      call keep_compiler_quiet(lpencil_in)

    endsubroutine pencil_interdep_special
!***********************************************************************
    subroutine calc_pencils_special(f,p)

      real, contiguous, dimension(:,:,:,:) :: f
      type (pencil_case) :: p

      call keep_compiler_quiet(f)
      call keep_compiler_quiet(p)

    endsubroutine calc_pencils_special
!***********************************************************************
    subroutine special_calc_hydro(f,df,p)

! Add the exchange or local XC pressure force and the XC gradient force to the momentum equation.

      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case), intent(in) :: p

      real, dimension(nx) :: cs2_local
      integer :: i

      if (.not.(lexchange_term .or. lxc_term .or. lxc_gradient)) return

      cs2_local = 0.0
      if (lexchange_term) then
        cs2_local = -qhd_exchange_coeff*(p%rho*inv_m_particle)**(1.0/3.0)
        f(l1:l2,m,n,iexchange_pressure) = 0.75*real(m_particle)*cs2_local*p%rho*inv_m_particle
      endif
      if (lxc_term) then
        call warn_outside_range(p%lnrho, lnrho_xc_min, lnrho_xc_max, &
            'r_s outside 0.1 to 20, the range of the XC fit', lxc_range_warned)
        cs2_local = table_value(xc_cs2_table, p%lnrho)
        f(l1:l2,m,n,ixc_pressure) = table_value(xc_pressure_table, p%lnrho)
      endif
      if (lexchange_term .or. lxc_term) then
        do i = 1, 3
          df(l1:l2,m,n,iux+i-1) = df(l1:l2,m,n,iux+i-1) - cs2_local*p%glnrho(:,i)
        enddo
      endif

      if (lxc_gradient) call add_xc_gradient_force(f,df,p)

    endsubroutine special_calc_hydro
!***********************************************************************
    subroutine add_xc_gradient_force(f,df,p)

! Force of the energy (1/2) int g_xc |grad n|^2. With f = ln rho, c = hbar^2/(4 m^2), primes d/df:
!   F_i = c (gamma d_i lap f + gamma' d_i f lap f + (gamma + gamma') (d_j f)(d_i d_j f)
!            + (1/2)(gamma' + gamma'') d_i f |grad f|^2),
! with momentum flux -(c/2) rho [2 gamma lap f + gamma' |grad f|^2]. Its linear wave,
! omega^2 = c gamma k^4, is added to the time-step bound.

      real, contiguous, dimension(:,:,:,:) :: f
      real, contiguous, dimension(:,:,:,:) :: df
      type (pencil_case), intent(in) :: p

      real, dimension(nx) :: gx, gx_u, gx_uu, glnrho2
      integer :: i

      call warn_outside_range(p%lnrho, lnrho_xc_min, lnrho_gradient_max, &
          'r_s outside 0.5 to 20, the range of the pair-density fit', lgradient_range_warned)

      gx = table_value(gx_table, p%lnrho)
      gx_u = table_value(gx_u_table, p%lnrho)
      gx_uu = table_value(gx_uu_table, p%lnrho)
      glnrho2 = sum(p%glnrho**2, dim=2)

      f(l1:l2,m,n,ixc_gradient_pressure) = &
          -0.5*xc_gradient_coeff*p%rho*(2.0*gx*p%del2lnrho + gx_u*glnrho2)

      do i = 1, 3
        if (.not.lactive(i)) cycle
        df(l1:l2,m,n,iux+i-1) = df(l1:l2,m,n,iux+i-1) + xc_gradient_coeff*( &
            gx*grad_laplacian_lnrho(f,i) + gx_u*p%glnrho(:,i)*p%del2lnrho &
            + (gx + gx_u)*glnrho_dot_hessian(p,i) + 0.5*(gx_u + gx_uu)*p%glnrho(:,i)*glnrho2)
      enddo

      if (lupdate_courant_dt) &
          advec_cs2 = advec_cs2 &
              + xc_gradient_coeff*max(gx, 0.0)*nyquist_k2(dx_1(l1:l2),dy_1(m),dz_1(n))**2

    endsubroutine add_xc_gradient_force
!***********************************************************************
    function table_value(table, lnrho) result(value)

! Linear interpolation in a table against ln(rho); fatal outside the table.

      real, dimension(:), intent(in) :: table
      real, dimension(nx), intent(in) :: lnrho
      real, dimension(nx) :: value

      real, dimension(nx) :: x_table, frac
      integer, dimension(nx) :: i_table

      x_table = (lnrho - lnrho_table_min)/dlnrho_table
      if (any(x_table < 0.0) .or. any(x_table > real(ntable-1))) &
          call fatal_error('table_value', 'density outside the table')
      i_table = min(int(x_table), ntable-2)
      frac = x_table - real(i_table)
      value = (1.0-frac)*table(i_table+1) + frac*table(i_table+2)

    endfunction table_value
!***********************************************************************
    subroutine warn_outside_range(lnrho, lnrho_min, lnrho_max, message, lwarned)

! Print message when ln(rho) leaves lnrho_min to lnrho_max, unless lwarned is already set.

      real, dimension(nx), intent(in) :: lnrho
      real, intent(in) :: lnrho_min, lnrho_max
      character (len=*), intent(in) :: message
      logical, intent(inout) :: lwarned

      if (lwarned) return
      if (any(lnrho < lnrho_min) .or. any(lnrho > lnrho_max)) then
        print*, 'special_calc_hydro: WARNING: ', message, ', on processor', iproc, ' at t =', t
        lwarned = .true.
      endif

    endsubroutine warn_outside_range
!***********************************************************************
    include 'qhd_stencils.f90'
!***********************************************************************
    subroutine read_special_init_pars(iomsg)

      use File_io, only: parallel_unit

      character(LEN=iomsglen), intent(out) :: iomsg
      integer :: iostat

      read(parallel_unit, NML=special_init_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""

    endsubroutine read_special_init_pars
!***********************************************************************
    subroutine write_special_init_pars(unit)

      integer, intent(in) :: unit

      write(unit, NML=special_init_pars)

    endsubroutine write_special_init_pars
!***********************************************************************
    subroutine read_special_run_pars(iomsg)

      use File_io, only: parallel_unit

      character(LEN=iomsglen), intent(out) :: iomsg
      integer :: iostat

      read(parallel_unit, NML=special_run_pars, IOSTAT=iostat, IOMSG=iomsg)
      if (iostat==0) iomsg=""

    endsubroutine read_special_run_pars
!***********************************************************************
    subroutine write_special_run_pars(unit)

      integer, intent(in) :: unit

      write(unit, NML=special_run_pars)

    endsubroutine write_special_run_pars
!***********************************************************************

!********************************************************************
!************        DO NOT DELETE THE FOLLOWING       **************
!********************************************************************
!**  This is an automatically generated include file that creates  **
!**  copies dummy routines from nospecial.f90 for any Special      **
!**  routines not implemented in this file                         **
!**                                                                **
    include '../special_dummies.inc'
!********************************************************************
endmodule Special
