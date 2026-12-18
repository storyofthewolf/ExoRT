
module calc_opd_mod
! version n68equiv
!
! Equivalent Extinction:  For every grid box, first compare the grey optical depths.
! Which ever has the largest grey optical depth (k*u), use the k-distribution.
! the other gases will be treated using equivalent extinction.
! This method would allow for dynamic selection of major and minor species
! continuously during the simulation.

  use shr_kind_mod,     only: r8 => shr_kind_r8
  use rayleigh_data
  use shr_const_mod,    only: SHR_CONST_PI,SHR_CONST_PI, SHR_CONST_G, &
                              SHR_CONST_RGAS, SHR_CONST_AVOGAD, &
                              SHR_CONST_STEBOL, &
                              SHR_CONST_BOLTZ, &
                              SHR_CONST_RHOFW, SHR_CONST_RHOICE, &
                              SHR_CONST_LOSCHMIDT
  ! mwdry is NOT imported here: the dry-air molecular weight is per-column
  ! state and enters calc_opd_gas as an argument (keeps the solve thread-safe)
  use physconst,        only: mwn2, mwco2, mwch4, mwc2h6, mwnh3, mwco, mwh2o, mwo2, mwh2, mwo3
  use radgrid
  use rad_interp_mod
  use ppgrid
  use kabs

  implicit none
  private
  save

  public :: calc_opd_gas
  public :: calc_opd_cld_h2o
  public :: calc_opd_cld_co2
  public :: calc_opd_aero

  ! Density of CO2 ice [kg m-3]. ExoRT's own constant: mainline ExoCAM's
  ! shr_const_mod has no CO2-ice density, so importing one from there broke
  ! every plain (no -DEXORT_CO2CLD) ExoCAM build of src.cam.exort. Same value
  ! as the former SHR_CONST_DENSITYCO2ICE in source/src.misc.
  real(r8), parameter :: density_co2ice = 1620._r8


!============================================================================
contains
!============================================================================

!============================================================================

  subroutine calc_opd_gas(tmid, pmid, coldens, coldens_dry, qh2o, qco2, qch4, qc2h6, qnh3, qco, qo2, qo3, qh2, qn2, &
                         pathlength, mwdry, tau_gas, tau_ray, iwlo, iwhi)

!------------------------------------------------------------------------
!
! Purpose: Calculate the optical depths of gases
!          Optical depths stored in tau_gas(g_value,wavelength_band,vertical_level)
!
!------------------------------------------------------------------------
!

    !use time_manager,   only: get_nstep

    implicit none

!------------------------------------------------------------------------
!
! Input Arguments
!
    real(r8), intent(in), dimension(pverp) :: tmid         ! temperatures at mid layers [K]
    real(r8), intent(in), dimension(pverp) :: pmid         ! pressure midlayers [mb]
    real(r8), intent(in), dimension(pverp) :: coldens      ! Wet Column density profile [molec m-2]
    real(r8), intent(in), dimension(pverp) :: coldens_dry  ! Dry Column density profile [molec m-2]
    real(r8), intent(in), dimension(pverp) :: qh2o         ! mass mixing ratio h2o profile [kg/kg] wet
    real(r8), intent(in), dimension(pverp) :: qco2         ! mass mixing ratio co2 profile [kg/kg] dry
    real(r8), intent(in), dimension(pverp) :: qch4         ! mass mixing ratio ch4 profile [kg/kg] dry
    real(r8), intent(in), dimension(pverp) :: qc2h6        ! mass mixing ratio c2h6 profile [kg/kg] dry
    real(r8), intent(in), dimension(pverp) :: qnh3         ! mass mixing ratio nh3 profile [kg/kg] dry
    real(r8), intent(in), dimension(pverp) :: qco          ! mass mixing ratio co profile [kg/kg] dry
    real(r8), intent(in), dimension(pverp) :: qo2          ! mass mixing ratio o2 profile [kg/kg] dry
    real(r8), intent(in), dimension(pverp) :: qo3          ! mass mixing ratio o3 profile [kg/kg] dry
    real(r8), intent(in), dimension(pverp) :: qh2          ! mass mixing ratio h2 profile [kg/kg] dry
    real(r8), intent(in), dimension(pverp) :: qn2          ! mass mixing ratio n2 profile [kg/kg] dry
    real(r8), intent(in), dimension(pverp) :: pathlength   ! thickness of layer [cm]
    real(r8), intent(in) :: mwdry                          ! per-column dry-air molecular weight [g/mol]
    real(r8), intent(out), dimension(ntot_gpt,pverp) ::  tau_gas
    real(r8), intent(out), dimension(ntot_wavlnrng,pverp) ::  tau_ray
    ! Optional band range to compute (default: all bands). aerad_driver passes
    ! the solver's optimized range; bands outside it are never read, so their
    ! outputs keep the zero initialization below.
    integer, intent(in), optional :: iwlo, iwhi

!------------------------------------------------------------------------
!
! Local Variables
!
    ! layer pressure, temperature
    ! used for interpolation of k-coefficients
    real(r8) :: pressure
    real(r8) :: temperature

    ! gas volume mixing ratios
    real(r8) :: h2ovmr, co2vmr
    real(r8) :: ch4vmr, c2h6vmr
    real(r8) :: nh3vmr, covmr
    real(r8) :: h2vmr, n2vmr
    real(r8) :: o2vmr, o3vmr

    ! indices for interpolation
    integer :: p_ref_index, t_ref_index, t_ref_index_mtckd
    integer :: t_ref_index_h2h2,t_ref_index_n2h2, t_ref_index_n2n2
    integer :: t_ref_index_o2o2,t_ref_index_o2n2, t_ref_index_o2co2
    integer :: t_ref_index_co2co2_sw, t_ref_index_co2co2_lw
    integer :: t_ref_index_co2ch4, t_ref_index_co2h2
    integer :: ik, iw, ig, itu, itl, itc, sp  ! indices
    integer :: it0  ! g-points before band iwbeg
    integer :: iwbeg, iwend  ! first and last band

    ! absorption coefficient "answers" returned from interpolators
    real(r8) :: ans_kmajor, ans_kgrey_h2o, ans_kgrey_co2, ans_kgrey_ch4, ans_kgrey_c2h6, ans_kgrey_nh3, ans_kgrey_co, ans_kgrey_o3, ans_kgrey_o2, ans
    real(r8), dimension(ngpt_max) :: ans_kmajor_gptvec
    real(r8), dimension(ntot_wavlnrng) :: ans_cia
    real(r8), dimension(ngauss_8gpt, ntot_wavlnrng) :: ans_h2os, ans_h2of

    ! Gas quantities
    real(r8) :: u_col, u_h2o, u_co2, u_ch4, u_c2h6, u_nh3, u_co, u_h2, u_n2, u_o2, u_o3
    real(r8), dimension(nspecies) :: ugas, tau_grey
    integer, dimension(1) :: imajor

    ! place holder temperatures for interpolation
    real(r8) :: t_kgas, t_n2n2, t_n2h2, t_h2h2, t_h2o_mtckd, t_o2o2, t_o2n2, t_o2co2
    real(r8) :: t_co2ch4, t_co2h2, t_co2co2_sw, t_co2co2_lw

    real(r8) :: wm, wl, wla, r, ns, w

    ! for rayleigh scattering calc, depolarization
    real(r8) :: depolN2, depolCO2, depolH2O, depolCH4, depolO2, depolCO, depolNH3
    ! for rayleigh scattering calc, Allen (1976) coefficients
    real(r8) :: allenN2, allenCO2, allenCH4, allenO2, allenCO, allenNH3
    ! rayleigh scattering cross sections [cm2 molecule-1]
    real(r8) :: sigmaRayl, sigmaRaylCO2, sigmaRaylN2, sigmaRaylH2, sigmaRaylH2O, sigmaRaylCH4, sigmaRaylO2, sigmaRaylCO, sigmaRaylNH3
    real(r8) :: kg_sw_minval  !! minimum value to check sw_abs error

    ! partial pressures
    real(r8) :: ppN2, ppH2, ppCO2, ppCH4, ppH2O, ppO2, ppCO, ppNH3

    ! amagats
    real(r8) :: amaN2, amaH2, amaCO2, amaCH4, amaO2
    ! MT_CKD H2O continuum density factors, rho/rho0 with rho0 at 1013 mb, 296 K (not amagats)
    real(r8) :: rhoH2O_mtckd, rhoFRGN_mtckd

    ! CIA optical depths
    real(r8), dimension(:,:), allocatable :: tau_cia  ! total
    ! individual
    real(r8), dimension(:,:), allocatable :: tau_n2n2_cia
    real(r8), dimension(:,:), allocatable :: tau_n2h2_cia
    real(r8), dimension(:,:), allocatable :: tau_h2h2_cia
    real(r8), dimension(:,:), allocatable :: tau_co2co2_lw_cia
    real(r8), dimension(:,:), allocatable :: tau_co2co2_sw_cia
    real(r8), dimension(:,:), allocatable :: tau_co2h2_cia
    real(r8), dimension(:,:), allocatable :: tau_co2ch4_cia
    real(r8), dimension(:,:), allocatable :: tau_o2o2_cia
    real(r8), dimension(:,:), allocatable :: tau_o2n2_cia
    real(r8), dimension(:,:), allocatable :: tau_o2co2_cia


!------------------------------------------------------------------------
!
! Start Code
    allocate( tau_cia(ntot_wavlnrng,pverp) )
    allocate( tau_n2n2_cia(ntot_wavlnrng,pverp) )
    allocate( tau_n2h2_cia(ntot_wavlnrng,pverp) )
    allocate( tau_h2h2_cia(ntot_wavlnrng,pverp) )
    allocate( tau_co2co2_lw_cia(ntot_wavlnrng,pverp) )
    allocate( tau_co2co2_sw_cia(ntot_wavlnrng,pverp) )
    allocate( tau_co2h2_cia(ntot_wavlnrng,pverp) )
    allocate( tau_co2ch4_cia(ntot_wavlnrng,pverp) )
    allocate( tau_o2o2_cia(ntot_wavlnrng,pverp) )
    allocate( tau_o2n2_cia(ntot_wavlnrng,pverp) )
    allocate( tau_o2co2_cia(ntot_wavlnrng,pverp) )
!

    !
    ! calculate optical depth over all spectral intervals
    iwbeg = 1
    iwend = ntot_wavlnrng
    if (present(iwlo)) iwbeg = iwlo
    if (present(iwhi)) iwend = iwhi
    it0 = sum(ngauss_pts(1:iwbeg-1))

    ! initialize some things to zero, just to be safe
    tau_ray(:,:) = 0.0
    tau_cia(:,:) = 0.0
    tau_n2n2_cia(:,:) = 0.0
    tau_n2h2_cia(:,:) = 0.0
    tau_h2h2_cia(:,:) = 0.0
    tau_co2co2_lw_cia(:,:) = 0.0
    tau_co2co2_sw_cia(:,:) = 0.0
    tau_co2h2_cia(:,:) = 0.0
    tau_co2ch4_cia(:,:) = 0.0
    tau_o2o2_cia(:,:) = 0.0
    tau_o2n2_cia(:,:) = 0.0
    tau_o2co2_cia(:,:) = 0.0

    do ik = 1,pverp

      ! optical depths are calculated at mid-layers
      ! level pverp is the atmosphere grid box nearest the surface
      ! level 1 is the psuedo layer above the model top to infinity

!write(*,*) "------- level ------ ", ik, " -----------------------"

      !! Define grid box volume mixing ratios and column densities

      ! qco2, qh2o, qch4 are in mass mixing ratio, multiply by mwdry/mw*** to get volume mixing ratio
      ! factor of 10^-4 converts molecules m-2 to molecules cm-2
      ! qh2o is defined relative to wet atm mass
      ! all others are defined relative to dry atm mass
      ! set all vmr quantities relative to dry mass except where noted
      w = qh2o(ik)/(1.0-qh2o(ik))             ! H2O mass mixing ratio relative to dry air
      h2ovmr  = w*mwdry/mwh2o                 ! H2O dry volume mixing ratio
      co2vmr  = qco2(ik)*mwdry/mwco2          ! CO2 volume mixing ratio dry
      ch4vmr  = qch4(ik)*mwdry/mwch4          ! CH4 volume mixing ratio dry
      c2h6vmr = qc2h6(ik)*mwdry/mwc2h6        ! C2H6 volume mixing ratio dry
      nh3vmr  = qnh3(ik)*mwdry/mwnh3          ! NH3 volume mixing ratio dry
      covmr   = qco(ik)*mwdry/mwco            ! CO volume mixing ratio dry
      o2vmr   = qo2(ik)*mwdry/mwo2            ! O2 volume mixing ratio dry
      o3vmr   = qo3(ik)*mwdry/mwo3            ! O3 volume mixing ratio dry
      h2vmr   = qh2(ik)*mwdry/mwh2            ! H2 volume mixing ratio dry
      n2vmr   = qn2(ik)*mwdry/mwn2            ! N2 volume mixing ratio dry

      u_h2o = h2ovmr*coldens_dry(ik)/10000.       !   water column amount [ molecules cm-2 ]
      u_co2 = co2vmr*coldens_dry(ik)/10000.       !   co2 column amount [ molecules cm-2 ]
      u_ch4 = ch4vmr*coldens_dry(ik)/10000.       !   ch4 column amount [ molecules cm-2 ]
      u_c2h6 = c2h6vmr*coldens_dry(ik)/10000.     !   c2h6 column amount [ molecules cm-2 ]
      u_nh3  = nh3vmr*coldens_dry(ik)/10000.      !   nh3 column amount [ molecules cm-2 ]
      u_co   = covmr*coldens_dry(ik)/10000.       !   co column amount [ molecules cm-2 ]
      u_o2 = o2vmr*coldens_dry(ik)/10000.         !   o2 column amount [ molecules cm-2 ]
      u_o3 = o3vmr*coldens_dry(ik)/10000.         !   o3 column amount [ molecules cm-2 ]
      u_h2 = h2vmr*coldens_dry(ik)/10000.         !   h2 column amount [ molecules cm-2 ]
      u_n2 = n2vmr*coldens_dry(ik)/10000.         !   n2 column amount [ molecules cm-2 ]

      ! determine partial pressures (mb)
      ppH2O = h2ovmr/(1.+h2ovmr)*pmid(ik)
      ppN2  = n2vmr*(pmid(ik))/(1.+h2ovmr)
      ppH2  = h2vmr*(pmid(ik))/(1.+h2ovmr)
      ppCO2 = co2vmr*(pmid(ik))/(1.+h2ovmr)
      ppCH4 = ch4vmr*(pmid(ik))/(1.+h2ovmr)
      ppO2  = o2vmr*(pmid(ik))/(1.+h2ovmr)


      ! calculate amagats of various gases
      amaN2   = (273.15/tmid(ik)) * (ppN2/1013.25)
      amaH2   = (273.15/tmid(ik)) * (ppH2/1013.25)
      amaCO2  = (273.15/tmid(ik)) * (ppCO2/1013.25)
      amaCH4  = (273.15/tmid(ik)) * (ppCH4/1013.25)
      amaO2   = (273.15/tmid(ik)) * (ppO2/1013.25)

      ! MT_CKD continuum coefficients are per unit rho/rho0, with rho0 at P0 = 1013 mb
      ! and T0 = 296 K (contnm.f90: RHOAVE = (PAVE/P0)*(T0/TAVE)), not per amagat.
      ! Self scales with the H2O partial density, foreign with the rest of the gas.
      rhoH2O_mtckd  = (296./tmid(ik)) * (ppH2O/1013.)
      rhoFRGN_mtckd = (296./tmid(ik)) * ((pmid(ik)-ppH2O)/1013.)

      ! create array of major gases
      ugas = (/u_h2o, u_co2, u_ch4, u_c2h6, u_o3, u_o2, u_nh3, u_co/)

      ! Find pressure coordinates for k-coefficients
      pressure = log10(pmid(ik))       ! log pressure
      ! find the reference pressure value, exit if pressure less than minimum of grid
      p_ref_index = kc_npress          ! index of reference pressure, default is max
      do  ! for K coefficient data sets
        if (p_ref_index .le. 1) exit
        if (log10pgrid(p_ref_index) .le. pressure ) exit
        p_ref_index = p_ref_index - 1
      enddo
      ! if pressure less than minimum of grid, force reference to minimum grid value
      ! force reference pressure for interpolation to minimum pressure in pgrid
      if (pressure .le. log10pgrid(1)) then
        p_ref_index = 1
        pressure = log10pgrid(p_ref_index)
      endif


      ! Find temperature coordinates for k-coefficients
      temperature = tmid(ik)              ! actual temperature [K]
      ! For gas absorption k coefficients
      t_ref_index = kc_ntemp  ! index of reference temperature
      t_kgas = temperature
      do
        if (t_ref_index .lt. 1) exit                   ! exit if temperature less than minimum grid
        if (t_kgas .gt. tgrid(kc_ntemp)) then  ! temperature greater than grid max
          t_kgas = tgrid(t_ref_index)   ! set t to max grid value
          exit                                              ! exit
        endif
        if ((tgrid(t_ref_index) .le. t_kgas)) exit ! found reference temperature
        t_ref_index = t_ref_index - 1                   ! increment reference temperature
      enddo
      ! if temperature less than minimum of grid, force reference to minimum grid value
      ! force reference temperature for interpolation to minimum temperature in tgrid
      if (t_ref_index .lt. 1) then
        t_ref_index = 1
        t_kgas = tgrid(t_ref_index)
      endif

      !
      !  Calculate gas absorption using equivalent extinction
      !
      !  First gray optical depths are computed for each gas.  The most optically thick
      !  gas is designated as the "major" absorber, and treated with a full k-distribution.
      !  All other species are "minor" and included using their gray absorption.

      itl = it0
      do sp=iwbeg, iwend
        tau_grey(:) = 0.0
        call bilinear_interpK_grey(k_grey_data, iH2O,   sp, pressure, p_ref_index, t_kgas, t_ref_index, ans_kgrey_h2o)
        call bilinear_interpK_grey(k_grey_data, iCO2,   sp, pressure, p_ref_index, t_kgas, t_ref_index, ans_kgrey_co2)
        call bilinear_interpK_grey(k_grey_data, iCH4,   sp, pressure, p_ref_index, t_kgas, t_ref_index, ans_kgrey_ch4)
        call bilinear_interpK_grey(k_grey_data, iC2H6,  sp, pressure, p_ref_index, t_kgas, t_ref_index, ans_kgrey_c2h6)
        call bilinear_interpK_grey(k_grey_data, iO3,    sp, pressure, p_ref_index, t_kgas, t_ref_index, ans_kgrey_o3)
        call bilinear_interpK_grey(k_grey_data, iO2,    sp, pressure, p_ref_index, t_kgas, t_ref_index, ans_kgrey_o2)
        call bilinear_interpK_grey(k_grey_data, iNH3,   sp, pressure, p_ref_index, t_kgas, t_ref_index, ans_kgrey_nh3)
        call bilinear_interpK_grey(k_grey_data, iCO,    sp, pressure, p_ref_index, t_kgas, t_ref_index, ans_kgrey_co)
        tau_grey(iH2O)  = ans_kgrey_h2o * ugas(iH2O)
        tau_grey(iCO2)  = ans_kgrey_co2 * ugas(iCO2)
        tau_grey(iCH4)  = ans_kgrey_ch4 * ugas(iCH4)
        tau_grey(iC2H6) = ans_kgrey_c2h6 * ugas(iC2H6)
        tau_grey(iO3)   = ans_kgrey_o3 * ugas(iO3)
        tau_grey(iO2)   = ans_kgrey_o2 * ugas(iO2)
        tau_grey(iNH3)  = ans_kgrey_nh3 * ugas(iNH3)
        tau_grey(iCO)   = ans_kgrey_co * ugas(iCO)
        imajor = maxloc(tau_grey)
        !write(*,*) ik, sp, gas_name(imajor), tau_grey, ans_kgrey_h2o, ans_kgrey_co2, ans_kgrey_ch4, ans_kgrey_c2h6
        ! major gas (k-distribution)
        call bilinear_interpK_8gpt_major_gptvec(k_major_data, imajor(1), sp, pressure, p_ref_index, t_kgas, t_ref_index, ans_kmajor_gptvec)
        !!write(*,*) "kmajor", ans_kmajor_gptvec
        do ig = 1,ngauss_pts(sp)
          itl = itl + 1
          tau_gas(itl,ik) = ans_kmajor_gptvec(ig)*ugas(imajor(1)) + (SUM(tau_grey) - tau_grey(imajor(1)))
        enddo
      enddo

      !
      !  Water Vapor Self Continuum
      !
      !===== MT_CKD =====!

      ! For water vapor self continuum, find temperature index
      ! find the reference temperature value, exit if temperature less than minimum of grid
      t_ref_index_mtckd = kmtckd_ntemp  ! index of reference temperature
      t_h2o_mtckd = temperature
      do
        if (t_ref_index_mtckd .lt. 1) exit                   ! exit if temperature less than minimum grid
        if (t_h2o_mtckd .gt. tgrid_mtckd(kmtckd_ntemp)) then  ! temperature greater than grid max
          t_h2o_mtckd = tgrid_mtckd(t_ref_index_mtckd)   ! set t to max grid value
          exit                                              ! exit
        endif
        if ((tgrid_mtckd(t_ref_index_mtckd) .le. t_h2o_mtckd)) exit ! found reference temperature
        t_ref_index_mtckd = t_ref_index_mtckd - 1                   ! increment reference temperature
      enddo
      ! if temperature less than minimum of grid, force reference to minimum grid value
      ! force reference temperature for interpolation to minimum temperature in tgrid
      if (t_ref_index_mtckd .lt. 1) then
        t_ref_index_mtckd = 1
        t_h2o_mtckd = tgrid_mtckd(t_ref_index_mtckd)
      endif

      !!  Do MT_CKD continuum
      itc=it0
      call interpH2Omtckd_ng(kh2oself_mtckd, t_h2o_mtckd, t_ref_index_mtckd, ans_h2os, iwbeg, iwend)
      call interpH2Omtckd_ng(kh2ofrgn_mtckd, t_h2o_mtckd, t_ref_index_mtckd, ans_h2of, iwbeg, iwend)
      do iw = iwbeg,iwend     ! loop over bands
        do ig=1, ngauss_pts(iw)
          itc=itc+1
          tau_gas(itc,ik) = tau_gas(itc,ik) + (ans_h2os(ig,iw)*rhoH2O_mtckd + ans_h2of(ig,iw)*rhoFRGN_mtckd) * u_h2o
         enddo
      enddo    ! close band loop


      !
      !  Collision Induced Absorption
      !
      !!====  Calculate N2-N2 CIA  ====!!
      if (u_n2 .gt. 0) then
        t_ref_index_n2n2 = kn2n2_ntemp
        t_n2n2 = temperature
        do
          if (t_ref_index_n2n2 .lt. 1) exit                   ! exit if temperature less than minimum grid
          if (t_n2n2 .gt. tgrid_n2n2(kn2n2_ntemp)) then  ! temperature greater than grid max
            t_n2n2 = tgrid_n2n2(t_ref_index_n2n2)   ! set t to max grid value
            exit                                              ! exit
          endif
          if ((tgrid_n2n2(t_ref_index_n2n2) .le. t_n2n2)) exit ! found reference temperature
          t_ref_index_n2n2 = t_ref_index_n2n2 - 1                   ! increment reference temperature
        enddo
        ! if temperature less than minimum of grid, force reference to minimum grid value
        ! force reference temperature for interpolation to minimum temperature in tgrid
        if (t_ref_index_n2n2 .lt. 1) then
          t_ref_index_n2n2 = 1
          t_n2n2 = tgrid_n2n2(t_ref_index_n2n2)
        endif
        call interpN2N2cia(kn2n2, t_n2n2, t_ref_index_n2n2, ans_cia, iwbeg, iwend)
        do iw=iwbeg,iwend      ! loop over bands
          tau_n2n2_cia(iw,ik) = ans_cia(iw) * amaN2 * amaN2 * pathlength(ik)
          !!!write(*,*) "N2-N2 CIA",iw, ans, n2vmr, tau_n2n2cia(iw,ik)
        enddo
      endif


      !!====  Calculate H2-H2 CIA  ====!!
      if (u_h2 .gt. 0) then
        t_ref_index_h2h2 = kh2h2_ntemp
        t_h2h2 = temperature
        do
          if (t_ref_index_h2h2 .lt. 1) exit                   ! exit if temperature less than minimum grid
          if (t_h2h2 .gt. tgrid_h2h2(kh2h2_ntemp)) then  ! temperature greater than grid max
            t_h2h2 = tgrid_h2h2(t_ref_index_h2h2)   ! set t to max grid value
            exit                                              ! exit
          endif
          if ((tgrid_h2h2(t_ref_index_h2h2) .le. t_h2h2)) exit ! found reference temperature
          t_ref_index_h2h2 = t_ref_index_h2h2 - 1                   ! increment reference temperature
        enddo
        ! if temperature less than minimum of grid, force reference to minimum grid value
        ! force reference temperature for interpolation to minimum temperature in tgrid
        if (t_ref_index_h2h2 .lt. 1) then
          t_ref_index_h2h2 = 1
          t_h2h2 = tgrid_h2h2(t_ref_index_h2h2)
        endif
        call interpH2H2cia(kh2h2, t_h2h2, t_ref_index_h2h2, ans_cia, iwbeg, iwend)
        do iw=iwbeg,iwend      ! loop over bands
           tau_h2h2_cia(iw,ik) = ans_cia(iw) * amaH2 * amaH2 * pathlength(ik)
          !!!write(*,*) "H2-H2 CIA",iw, ans, h2vmr, tau_h2h2cia(iw,ik)
        enddo
      endif


      !!====  Calculate N2-H2 CIA  ====!!
      if (u_h2 .gt. 0 .and. u_n2 .gt. 0) then
        t_ref_index_n2h2 = kn2h2_ntemp
        t_n2h2 = temperature
        do
          if (t_ref_index_n2h2 .lt. 1) exit                   ! exit if temperature less than minimum grid
          if (t_n2h2 .gt. tgrid_n2h2(kn2h2_ntemp)) then  ! temperature greater than grid max
            t_n2h2 = tgrid_n2h2(t_ref_index_n2h2)   ! set t to max grid value
            exit                                              ! exit
          endif
          if ((tgrid_n2h2(t_ref_index_n2h2) .le. t_n2h2)) exit ! found reference temperature
          t_ref_index_n2h2 = t_ref_index_n2h2 - 1                   ! increment reference temperature
        enddo
        ! if temperature less than minimum of grid, force reference to minimum grid value
        ! force reference temperature for interpolation to minimum temperature in tgrid
        if (t_ref_index_n2h2 .lt. 1) then
          t_ref_index_n2h2 = 1
          t_n2h2 = tgrid_n2h2(t_ref_index_n2h2)
        endif
        call interpN2H2cia(kn2h2, t_n2h2, t_ref_index_n2h2, ans_cia, iwbeg, iwend)
        do iw=iwbeg,iwend      ! loop over bands
          tau_n2h2_cia(iw,ik)  = ans_cia(iw) * amaN2 * amaH2 * pathlength(ik)
          !!!write(*,*) "N2-H2 CIA",iw, ans, h2vmr !tau_n2h2cia(iw,ik)
        enddo
      endif

     !!====  Calculate CO2-CO2 CIA  ====!!
     if (u_co2 .gt. 0) then
       t_ref_index_co2co2_lw = kco2co2_lw_ntemp
       t_co2co2_lw = temperature
       do
         if (t_ref_index_co2co2_lw .lt. 1) exit                   ! exit if temperature less than minimum grid
         if (t_co2co2_lw .gt. tgrid_co2co2_lw(kco2co2_lw_ntemp)) then  ! temperature greater than grid max
           t_co2co2_lw = tgrid_co2co2_lw(t_ref_index_co2co2_lw)   ! set t to max grid value
           exit                                              ! exit
         endif
         if ((tgrid_co2co2_lw(t_ref_index_co2co2_lw) .le. t_co2co2_lw)) exit ! found reference temperature
         t_ref_index_co2co2_lw = t_ref_index_co2co2_lw - 1                   ! increment reference temperature
       enddo
       ! if temperature less than minimum of grid, force reference to minimum grid value
       ! force reference temperature for interpolation to minimum temperature in tgrid
       if (t_ref_index_co2co2_lw .lt. 1) then
         t_ref_index_co2co2_lw = 1
         t_co2co2_lw = tgrid_co2co2_lw(t_ref_index_co2co2_lw)
       endif
       call interpCO2CO2cia_lw(kco2co2_lw, t_co2co2_lw, t_ref_index_co2co2_lw, ans_cia, iwbeg, iwend)
       do iw=iwbeg,iwend      ! loop over bands
         tau_co2co2_lw_cia(iw,ik) = ans_cia(iw) * amaCO2 * amaCO2 * pathlength(ik)
         !!!write(*,*) "CO2-CO2 CIA",iw, ans_cia(iw), amaCO2, pathlength(ik),  tau_co2co2_lw_cia(iw,ik)
       enddo

       t_ref_index_co2co2_sw = kco2co2_sw_ntemp
       t_co2co2_sw = temperature
       do
         if (t_ref_index_co2co2_sw .lt. 1) exit                   ! exit if temperature less than minimum grid
         if (t_co2co2_sw .gt. tgrid_co2co2_sw(kco2co2_sw_ntemp)) then  ! temperature greater than grid max
           t_co2co2_sw = tgrid_co2co2_sw(t_ref_index_co2co2_sw)   ! set t to max grid value
           exit                                              ! exit
         endif
         if ((tgrid_co2co2_sw(t_ref_index_co2co2_sw) .le. t_co2co2_sw)) exit ! found reference temperature
         t_ref_index_co2co2_sw = t_ref_index_co2co2_sw - 1                   ! increment reference temperature
       enddo
       ! if temperature less than minimum of grid, force reference to minimum grid value
       ! force reference temperature for interpolation to minimum temperature in tgrid
       if (t_ref_index_co2co2_sw .lt. 1) then
         t_ref_index_co2co2_sw = 1
         t_co2co2_sw = tgrid_co2co2_sw(t_ref_index_co2co2_sw)
       endif
       call interpCO2CO2cia_sw(kco2co2_sw, t_co2co2_sw, t_ref_index_co2co2_sw, ans_cia, iwbeg, iwend)
       do iw=iwbeg,iwend      ! loop over bands
         tau_co2co2_sw_cia(iw,ik) = ans_cia(iw) * amaCO2 * amaCO2 * pathlength(ik)
         !!!write(*,*) "CO2-CO2 CIA",iw, ans, co2vmr, tau_co2co2cia(iw,ik)
       enddo
     endif

     !!====  Calculate CO2-CH4 CIA  ====!!
     if (u_co2 .gt. 0 .and. u_ch4 .gt. 0) then
        t_ref_index_co2ch4 = kco2ch4_ntemp
        t_co2ch4 = temperature
        do
          if (t_ref_index_co2ch4 .lt. 1) exit                   ! exit if temperature less than minimum grid
          if (t_co2ch4 .gt. tgrid_co2ch4(kco2ch4_ntemp)) then  ! temperature greater than grid max
            t_co2ch4 = tgrid_co2ch4(t_ref_index_co2ch4)   ! set t to max grid value
            exit                                              ! exit
          endif
          if ((tgrid_co2ch4(t_ref_index_co2ch4) .le. t_co2ch4)) exit ! found reference temperature
          t_ref_index_co2ch4 = t_ref_index_co2ch4 - 1                   ! increment reference temperature
        enddo
        ! if temperature less than minimum of grid, force reference to minimum grid value
        ! force reference temperature for interpolation to minimum temperature in tgrid
        if (t_ref_index_co2ch4 .lt. 1) then
          t_ref_index_co2ch4 = 1
          t_co2ch4 = tgrid_co2ch4(t_ref_index_co2ch4)
        endif
        t_ref_index_co2ch4    = kco2ch4_ntemp
        call interpCO2CH4cia(kco2ch4, t_co2ch4, t_ref_index_co2ch4, ans_cia, iwbeg, iwend)
        do iw=iwbeg,iwend      ! loop over bands
          tau_co2ch4_cia(iw,ik) = ans_cia(iw) * amaCO2 * amaCH4 * pathlength(ik)
!          !write(*,*) "CO2-CH4 CIA",iw, ans, amaCO2, pathlength(ik),  tau_co2ch4cia(iw,ik)
        enddo
      endif

      !!====  Calculate CO2-H2 CIA  ====!!
      if (u_co2 .gt. 0 .and. u_h2 .gt. 0) then
        t_ref_index_co2h2 = kco2h2_ntemp
        t_co2h2 = temperature
        do
          if (t_ref_index_co2h2 .lt. 1) exit                   ! exit if temperature less than minimum grid
          if (t_co2h2 .gt. tgrid_co2h2(kco2h2_ntemp)) then  ! temperature greater than grid max
            t_co2h2 = tgrid_co2h2(t_ref_index_co2h2)   ! set t to max grid value
            exit                                              ! exit
          endif
          if ((tgrid_co2h2(t_ref_index_co2h2) .le. t_co2h2)) exit ! found reference temperature
          t_ref_index_co2h2 = t_ref_index_co2h2 - 1                   ! increment reference temperature
        enddo
        ! if temperature less than minimum of grid, force reference to minimum grid value
        ! force reference temperature for interpolation to minimum temperature in tgrid
        if (t_ref_index_co2h2 .lt. 1) then
          t_ref_index_co2h2 = 1
          t_co2h2 = tgrid_co2h2(t_ref_index_co2h2)
        endif
        call interpCO2H2cia(kco2h2, t_co2h2, t_ref_index_co2h2, ans_cia, iwbeg, iwend)
        do iw=iwbeg,iwend      ! loop over bands
          tau_co2h2_cia(iw,ik) = ans_cia(iw) * amaCO2 * amaH2 * pathlength(ik)
          !!!write(*,*) "CO2-H2 CIA",iw, ans, co2vmr, tau_co2ch2cia(iw,ik)
        enddo
      endif

      !!====  Calculate O2-O2 CIA  ====!!
      if (u_o2 .gt. 0) then
        t_ref_index_o2o2 = ko2o2_ntemp
        t_o2o2 = temperature
        do
          if (t_ref_index_o2o2 .lt. 1) exit                   ! exit if temperature less than minimum grid
          if (t_o2o2 .gt. tgrid_o2o2(ko2o2_ntemp)) then  ! temperature greater than grid max
            t_o2o2 = tgrid_o2o2(t_ref_index_o2o2)   ! set t to max grid value
            exit                                              ! exit
          endif
          if ((tgrid_o2o2(t_ref_index_o2o2) .le. t_o2o2)) exit ! found reference temperature
          t_ref_index_o2o2 = t_ref_index_o2o2 - 1                   ! increment reference temperature
        enddo
        ! if temperature less than minimum of grid, force reference to minimum grid value
        ! force reference temperature for interpolation to minimum temperature in tgrid
        if (t_ref_index_o2o2 .lt. 1) then
          t_ref_index_o2o2 = 1
          t_o2o2 = tgrid_o2o2(t_ref_index_o2o2)
        endif
        call interpO2O2cia(ko2o2, t_o2o2, t_ref_index_o2o2, ans_cia, iwbeg, iwend)
        do iw=iwbeg,iwend      ! loop over bands
          tau_o2o2_cia(iw,ik) = ans_cia(iw) * amaO2 * amaO2 * pathlength(ik)
          !!!write(*,*) "O2-O2 CIA",iw, ans, o2vmr, tau_o2o2cia(iw,ik)
        enddo
      endif

      !!====  Calculate O2-N2 CIA  ====!!
      if (u_o2 .gt. 0 .and. u_n2 .gt. 0) then
        t_ref_index_o2n2 = ko2n2_ntemp
        t_o2n2 = temperature
        do
          if (t_ref_index_o2n2 .lt. 1) exit                   ! exit if temperature less than minimum grid
          if (t_o2n2 .gt. tgrid_o2n2(ko2n2_ntemp)) then  ! temperature greater than grid max
            t_o2n2 = tgrid_o2n2(t_ref_index_o2n2)   ! set t to max grid value
            exit                                              ! exit
          endif
          if ((tgrid_o2n2(t_ref_index_o2n2) .le. t_o2n2)) exit ! found reference temperature
          t_ref_index_o2n2 = t_ref_index_o2n2 - 1                   ! increment reference temperature
        enddo
        ! if temperature less than minimum of grid, force reference to minimum grid value
        ! force reference temperature for interpolation to minimum temperature in tgrid
        if (t_ref_index_o2n2 .lt. 1) then
          t_ref_index_o2n2 = 1
          t_o2n2 = tgrid_o2n2(t_ref_index_o2n2)
        endif
        call interpO2N2cia(ko2n2, t_o2n2, t_ref_index_o2n2, ans_cia, iwbeg, iwend)
        do iw=iwbeg,iwend      ! loop over bands
          tau_o2n2_cia(iw,ik) = ans_cia(iw) * amaO2 * amaN2 * pathlength(ik)
          !!!write(*,*) "O2-N2 CIA",iw, ans, o2vmr, n2vmr, tau_o2n2cia(iw,ik)
        enddo
      endif

      !!====  Calculate O2-CO2 CIA  ====!!
      if (u_o2 .gt. 0 .and. u_co2 .gt. 0) then
        t_ref_index_o2co2 = ko2co2_ntemp
        t_o2co2 = temperature
        do
          if (t_ref_index_o2co2 .lt. 1) exit                   ! exit if temperature less than minimum grid
          if (t_o2co2 .gt. tgrid_o2co2(ko2co2_ntemp)) then  ! temperature greater than grid max
            t_o2co2 = tgrid_o2co2(t_ref_index_o2co2)   ! set t to max grid value
            exit                                              ! exit
          endif
          if ((tgrid_o2co2(t_ref_index_o2co2) .le. t_o2co2)) exit ! found reference temperature
          t_ref_index_o2co2 = t_ref_index_o2co2 - 1                   ! increment reference temperature
        enddo
        ! if temperature less than minimum of grid, force reference to minimum grid value
        ! force reference temperature for interpolation to minimum temperature in tgrid
        if (t_ref_index_o2co2 .lt. 1) then
          t_ref_index_o2co2 = 1
          t_o2co2 = tgrid_o2co2(t_ref_index_o2co2)
        endif
        call interpO2CO2cia(ko2co2, t_o2co2, t_ref_index_o2co2, ans_cia, iwbeg, iwend)
        do iw=iwbeg,iwend      ! loop over bands
          tau_o2co2_cia(iw,ik) = ans_cia(iw) * amaO2 * amaCO2 * pathlength(ik)
          !!!write(*,*) "O2-O2 CIA",iw, ans, o2vmr, tau_o2co2cia(iw,ik)
        enddo
      endif


      !
      ! Add CIA optical depths to total optical depth
      !
      itc = it0
      do iw=iwbeg,iwend      ! loop over bands
         do ig=1, ngauss_pts(iw)
           itc = itc + 1
            tau_gas(itc, ik) = tau_gas(itc, ik) + tau_n2n2_cia(iw,ik) + tau_n2h2_cia(iw,ik) + tau_h2h2_cia(iw,ik)  &
                                               +  tau_co2ch4_cia(iw,ik) + tau_co2h2_cia(iw,ik)  &
                                               +  tau_co2co2_sw_cia(iw,ik) + tau_co2co2_lw_cia(iw,ik) &
                                               +  tau_o2o2_cia(iw,ik) + tau_o2n2_cia(iw,ik) + tau_o2co2_cia(iw,ik)
         enddo
       enddo


      !
      !  Calculate Rayleigh scattering optical depth
      !
      do iw = iwbeg,iwend     ! loop over bands

        wm = (wavenum_edge(iw) + wavenum_edge(iw+1))/2.0    ! wavenumber at bin midpoint
        wl = 1.e4/wm  ! wavelength in microns
        wla = wl*1.0e4 ! wavelength in angstroms

        !
        ! Vardavas and Carver (1984), Allen (1976) N2, CO2 Rayleigh scattering
        !
        ! Rayleigh scattering for CO2, N2, CH4, O2, CO, NH3
        depolCO2 = (6+3*delCO2)/(6-7*delCO2)
        depolN2  = (6+3*delN2)/(6-7*delN2)
        depolCH4 = (6+3*delCH4)/(6-7*delCH4)
        depolO2  = (6+3*delO2)/(6-7*delO2)
        depolCO  = (6+3*delCO)/(6-7*delCO)
        depolNH3 = (6+3*delNH3)/(6-7*delNH3)
        
        allenCO2 = (1.0E-5*raylA_CO2*(1.0+1.0E-3*raylB_CO2/wl**2))**2
        allenN2 = (1.0E-5*raylA_N2*(1.0+1.0E-3*raylB_N2/wl**2))**2
        allenO2 = (1.0E-5*raylA_O2*(1.0+1.0E-3*raylB_O2/wl**2))**2
        allenCH4 = ((4869.8 + 4.1023e14/(1.133e10 - wm**2))*1.0e-8)**2   ! He et al. 2021, doi.org/10.5194/acp-21-14927-2021
        allenCO = (1.0E-5*raylA_CO*(1.0+1.0E-3*raylB_CO/wl**2))**2
        allenNH3 = (1.0E-5*raylA_NH3*(1.0+1.0E-3*raylB_NH3/wl**2))**2
        
        sigmaRaylCO2 = 4.577E-21/wl**4*depolCO2*allenCO2
        sigmaRaylN2 = 4.577E-21/wl**4*depolN2*allenN2
        sigmaRaylO2 = 4.577E-21/wl**4*depolO2*allenO2
        sigmaRaylCH4 = 4.577E-21/wl**4*depolCH4*allenCH4
        sigmaRaylCO = 4.577E-21/wl**4*depolCO*allenCO
        sigmaRaylNH3 = 4.577E-21/wl**4*depolNH3*allenNH3
        
        !  Rayleigh scattering from H2O
        ns = (5791817./(238.0185-(1./wl)**2) + 167909./(57.362-(1./wl)**2))/1.0E8  ! Bucholtz (1995)  !new
        r = 0.85*ns
        depolH2O = (6+3*delH2O)/(6-7*delH2O)
        sigmaRaylH2O = 4.577e-21*depolH2O*(r**2)/(wl**4)  !new

	! Rayleigh scattering from H2, Dalgarno & Williams 1962, ApJ, 136, 690D
      	sigmaRaylH2 = 8.14e-13/(wla**4) + 1.28e-6/(wla**6) + 1.61/(wla**8)

       ! Total Rayleigh scattering
       tau_ray(iw,ik) = sigmaRaylCO2*u_co2 + sigmaRaylN2*u_n2   + sigmaRaylH2O*u_h2o &
                      + sigmaRaylH2*u_h2   + sigmaRaylCH4*u_ch4 + sigmaRaylO2*u_o2 &
                      + sigmaRaylCO*u_co   + sigmaRaylNH3*u_nh3
      enddo  ! close band loop

    enddo  ! close level loop

!    close(10)
    return

  end subroutine calc_opd_gas



!============================================================================

  subroutine calc_opd_cld_h2o(ext_pmid, ext_cICE, ext_cLIQ, ext_REI, ext_REL, ext_cFRC, &
                         tau_cld_mcica, singscat_cld_mcica, asym_cld_mcica, cFRC_mcica, &
                         cICE_mcica, cLIQ_mcica, permuteseed, iwlo, iwhi )

!------------------------------------------------------------------------
!
!  Purpose: Calculate the optical depth and related properties of clouds.
!  Uses MIE optical properties for both ice clouds and liquid water clouds.
!  Uses Monte Carlo Independent Column Approximation (MCICA) to treat cloud
!    overlap. Pincus (2003), Raisanen (2004)
!------------------------------------------------------------------------

   use mcica,            only: mcica_subcol

   implicit none

!------------------------------------------------------------------------
!
! Input Arguments
!
    real(r8), intent(in), dimension(pverp)  ::  ext_pmid      ! [Pa] interface pressure
    real(r8), intent(in), dimension(pverp)  ::  ext_cICE   ! [g/m2]  ice
    real(r8), intent(in), dimension(pverp)  ::  ext_cLIQ   ! [g/m2]  liquid
    real(r8), intent(in), dimension(pverp)  ::  ext_REI    ! [microns]  ice radii
    real(r8), intent(in), dimension(pverp)  ::  ext_REL    ! [microns]  liquid
    real(r8), intent(in), dimension(pverp)  ::  ext_cFRC   ! cloud fraction
    integer,  intent(in)                    ::  permuteseed ! MCICA RNG seed (computed by the driver; per-column when decorrelation is on)
    ! Optional band range to compute (default: all bands). aerad_driver passes
    ! the solver's optimized range; bands outside it are never read, so their
    ! outputs keep the zero initialization below.
    integer, intent(in), optional :: iwlo, iwhi

    ! output bulk cloud optical properties after MCICA
    real(r8), intent(out), dimension(ncld_grp, ntot_gpt, pverp)  ::  tau_cld_mcica       ! cloud optical depth
    real(r8), intent(out), dimension(ncld_grp, ntot_gpt, pverp)  ::  singscat_cld_mcica  ! cloud single scattering albedo
    real(r8), intent(out), dimension(ncld_grp, ntot_gpt, pverp)  ::  asym_cld_mcica      ! cloud asymmetry parameter

    real(r8), intent(out), dimension(ntot_gpt, pverp) :: cFRC_mcica  ! stochastic cloud fraction
    real(r8), intent(out), dimension(ntot_gpt, pverp) :: cICE_mcica  ! stochastic ice cloud water content
    real(r8), intent(out), dimension(ntot_gpt, pverp) :: cLIQ_mcica  ! stochastic liquid cloud water content

!------------------------------------------------------------------------
!
! Local Variables
!
    real(r8), dimension(:,:,:), allocatable :: tau_cld_temp       ! cloud optical depth temporary array
    real(r8), dimension(:,:,:), allocatable :: singscat_cld_temp  ! cloud single scattering albedo temporary array
    real(r8), dimension(:,:,:), allocatable :: asym_cld_temp      ! cloud asymmetry parameter temporary array
    real(r8), dimension(:,:), allocatable :: tau_mcica_ice
    real(r8), dimension(:,:), allocatable :: ssa_mcica_ice
    real(r8), dimension(:,:), allocatable :: asym_mcica_ice
    real(r8), dimension(:,:), allocatable :: tau_mcica_liq
    real(r8), dimension(:,:), allocatable :: ssa_mcica_liq
    real(r8), dimension(:,:), allocatable :: asym_mcica_liq

    real(r8) :: Qliq
    real(r8) :: Wliq
    real(r8) :: Gliq

    real(r8) :: Qice
    real(r8) :: Wice
    real(r8) :: Gice

    real(r8) :: rho_liq
    real(r8) :: rho_ice
    real(r8) :: r_liq
    real(r8) :: r_ice

    integer :: iwend
    integer :: ig0, ig1   ! g-point range of bands iwbeg..iwend
    integer :: iwbeg
    integer :: iw
    integer :: ik
    integer :: ig

    integer :: icldovr
    integer :: liqcld
    integer :: icecld

!------------------------------------------------------------------------
!
! Start Code
    allocate( tau_cld_temp(ncld_grp, ntot_wavlnrng, pverp) )
    allocate( singscat_cld_temp(ncld_grp, ntot_wavlnrng, pverp) )
    allocate( asym_cld_temp(ncld_grp, ntot_wavlnrng, pverp) )
    allocate( tau_mcica_ice(ntot_gpt, pverp) )
    allocate( ssa_mcica_ice(ntot_gpt, pverp) )
    allocate( asym_mcica_ice(ntot_gpt, pverp) )
    allocate( tau_mcica_liq(ntot_gpt, pverp) )
    allocate( ssa_mcica_liq(ntot_gpt, pverp) )
    allocate( asym_mcica_liq(ntot_gpt, pverp) )
!

    rho_liq = SHR_CONST_RHOFW*1000.0   ! density of fresh water [g m-3]
    rho_ice = SHR_CONST_RHOICE*1000.0  ! density of ice water [g m-3]

    ! Calculate gas optical depths over all spectral intervals
    iwbeg = 1
    iwend = ntot_wavlnrng
    if (present(iwlo)) iwbeg = iwlo
    if (present(iwhi)) iwend = iwhi
    ig0 = sum(ngauss_pts(1:iwbeg-1)) + 1
    ig1 = sum(ngauss_pts(1:iwend))

    liqcld = 1
    icecld = 2

    !initialize cloud optics array
    tau_cld_temp(:,:,:) = 0.0
    singscat_cld_temp(:,:,:) = 0.0
    asym_cld_temp(:,:,:) = 0.0

    !
    ! Water clouds
    !
    do ik=1, pverp
      do iw=iwbeg, iwend

      r_liq = ext_REL(ik) * 1.0e-6   ! liquid cloud drop size [m]

        if (ext_cLIQ(ik) .le. cldmin) then
          tau_cld_temp(liqcld,iw,ik) = 0.0
          singscat_cld_temp(liqcld,iw,ik) = 0.0
          asym_cld_temp(liqcld,iw,ik) = 0.0
        else
          call interpolate_cld(liqcld, iw, r_liq*1.0e6, Qliq, Wliq, Gliq, Qcldliq, Qcldice, Wcldliq, Wcldice, Gcldliq, Gcldice)
          !!!write(*,*) "interpolate_cld, liquid: r,q,w,g ",ext_REL(ik), Qliq, Wliq, Gliq, ext_cLIQ(ik)
          tau_cld_temp(liqcld,iw,ik) = 3.*Qliq  / (4.*rho_liq*r_liq) * ext_cLIQ(ik)
          singscat_cld_temp(liqcld,iw,ik) = Wliq
          asym_cld_temp(liqcld,iw,ik) = Gliq
        endif

      enddo
    enddo

    !
    ! Ice clouds
    !
    do ik=1, pverp
      do iw=iwbeg, iwend

        r_ice = ext_REI(ik) * 1.0e-6   ! ice cloud particle size [m]

        if (ext_cICE(ik) .le. cldmin) then
          tau_cld_temp(icecld,iw,ik) = 0.0
          singscat_cld_temp(icecld,iw,ik) = 0.0
          asym_cld_temp(icecld,iw,ik) = 0.0
        else
          call interpolate_cld(icecld, iw, ext_REI(ik), Qice, Wice, Gice, Qcldliq, Qcldice, Wcldliq, Wcldice, Gcldliq, Gcldice)
          !!!write(*,*) "interpolate_cld, ice: r,q,w,g ",ext_REI(ik), Qice, Wice, Gice, ext_cICE(ik)
          tau_cld_temp(icecld,iw,ik) = 3.*Qice  / (4.*rho_ice*r_ice) * ext_cICE(ik)
          singscat_cld_temp(icecld,iw,ik) = Wice
          asym_cld_temp(icecld,iw,ik) = Gice
        endif

      enddo
    enddo

    ! Call MCICA sub-column generator (Monte Carlo Independent Column Approximation for cloud overlap)

    ! Select cloud overlap approach (1=random, 2=maximum-random, 3=maximum)
    icldovr = 2

    call mcica_subcol(icldovr, permuteseed, ext_pmid, ext_cFRC, ext_cICE, ext_cLIQ, &
                      tau_cld_temp(icecld,:,:), singscat_cld_temp(icecld,:,:), asym_cld_temp(icecld,:,:), &
                      tau_cld_temp(liqcld,:,:), singscat_cld_temp(liqcld,:,:), asym_cld_temp(liqcld,:,:), &
                      cFRC_mcica, cICE_mcica, cLIQ_mcica, &
                      tau_mcica_ice, ssa_mcica_ice, asym_mcica_ice, &
                      tau_mcica_liq, ssa_mcica_liq, asym_mcica_liq, igbeg=ig0, igend=ig1 )

    tau_cld_mcica(icecld,ig0:ig1,:) = tau_mcica_ice(ig0:ig1,:)
    singscat_cld_mcica(icecld,ig0:ig1,:) = ssa_mcica_ice(ig0:ig1,:)
    asym_cld_mcica(icecld,ig0:ig1,:) = asym_mcica_ice(ig0:ig1,:)
    tau_cld_mcica(liqcld,ig0:ig1,:) = tau_mcica_liq(ig0:ig1,:)
    singscat_cld_mcica(liqcld,ig0:ig1,:) = ssa_mcica_liq(ig0:ig1,:)
    asym_cld_mcica(liqcld,ig0:ig1,:) = asym_mcica_liq(ig0:ig1,:)

    return

  end subroutine calc_opd_cld_h2o

!============================================================================

  subroutine calc_opd_cld_co2(ext_cICE_co2, ext_REI_co2, &
                             tau_cld_co2, singscat_cld_co2, asym_cld_co2, iwlo, iwhi)

!------------------------------------------------------------------------
!
! Purpose: calculate optical depths for CO2 ice clouds.
!   CO2-ice cloud fraction is assumed to be 1, so no MCICA cloud-overlap
!   treatment is required (unlike the H2O calc_opd_cld_h2o path). Optical
!   properties are interpolated from the CO2-ice Mie table by effective radius.
!
!------------------------------------------------------------------------

   implicit none

!------------------------------------------------------------------------
!
! Input Arguments
!
    real(r8), intent(in), dimension(pverp)  ::  ext_cICE_co2   ! [g/m2]    CO2 ice water path
    real(r8), intent(in), dimension(pverp)  ::  ext_REI_co2    ! [microns] CO2 ice radii

    ! output cloud optical properties (no MCICA; cloud fraction = 1)
    real(r8), intent(out), dimension(ntot_wavlnrng, pverp)  ::  tau_cld_co2       ! cloud optical depth
    real(r8), intent(out), dimension(ntot_wavlnrng, pverp)  ::  singscat_cld_co2  ! cloud single scattering albedo
    real(r8), intent(out), dimension(ntot_wavlnrng, pverp)  ::  asym_cld_co2      ! cloud asymmetry parameter
    ! Optional band range to compute (default: all bands). aerad_driver passes
    ! the solver's optimized range; bands outside it are never read, so their
    ! outputs keep the zero initialization below.
    integer, intent(in), optional :: iwlo, iwhi

!------------------------------------------------------------------------
!
! Local Variables
!
    real(r8) :: r_ice
    real(r8) :: rho_co2ice
    integer  :: ik, iw, iwbeg, iwend
    real(r8) :: Qice, Wice, Gice

!------------------------------------------------------------------------
!
! Start Code
!
    tau_cld_co2(:,:) = 0.0
    singscat_cld_co2(:,:) = 0.0
    asym_cld_co2(:,:) = 0.0

    rho_co2ice = density_co2ice*1000.0  ! density of CO2 ice [g m-3]

    iwbeg = 1
    iwend = ntot_wavlnrng
    if (present(iwlo)) iwbeg = iwlo
    if (present(iwhi)) iwend = iwhi

    do ik=1, pverp
      r_ice = ext_REI_co2(ik) * 1.0e-6   ! CO2 ice cloud particle size [m]
      do iw=iwbeg, iwend
        if (ext_cICE_co2(ik) .le. cldmin) then
          tau_cld_co2(iw,ik) = 0.0
          singscat_cld_co2(iw,ik) = 0.0
          asym_cld_co2(iw,ik) = 0.0
        else
          call interpolate_cld_co2(iw, ext_REI_co2(ik), Qice, Wice, Gice, &
                                   Qcldice_co2, Wcldice_co2, Gcldice_co2)
          tau_cld_co2(iw,ik) = 3.*Qice / (4.*rho_co2ice*r_ice) * ext_cICE_co2(ik)
          singscat_cld_co2(iw,ik) = Wice
          asym_cld_co2(iw,ik) = Gice
        endif
        tau_cld_co2(iw,ik) = min(tau_cld_co2(iw,ik), taumax_co2cld)
        singscat_cld_co2(iw,ik) = min(singscat_cld_co2(iw,ik), ssamax_co2cld)
      enddo
    enddo

    return
  end subroutine calc_opd_cld_co2

!============================================================================

  subroutine calc_opd_aero(qcarma, masspath, tau_aer, wtau_aer, gwtau_aer, iwlo, iwhi)

!------------------------------------------------------------------------
!
! Purpose: Calculate the optical depths of CARMA haze aerosols.
!   The haze optics (mass extinction kcarma, single-scattering albedo
!   wcarma, asymmetry gcarma) are pre-tabulated on the exact CARMA
!   element/bin grid, so no size interpolation is needed. Haze fraction is
!   1 (grid-box-mean mass mixing ratio supplied from outside ExoRT), so the
!   outputs are band-indexed like the CO2 ice clouds: the element/bin sums
!   of tau, w*tau, and g*w*tau are formed here so the solver merge in
!   rad_precalc is a plain accumulation.
!
!   All inputs are pre-mapped to the radiative grid by aerad_driver
!   (ik=1 is the buffer layer from the model top to space, ik=2..pverp
!   carry atmosphere layers 1..pver), so the loop runs 1..pverp with no
!   index arithmetic, like the other calc_*opd kernels.
!
!------------------------------------------------------------------------

    implicit none

!------------------------------------------------------------------------
!
! Input Arguments
!
    real(r8), intent(in), dimension(pverp,nelem_carma,nbin_carma) :: qcarma  ! CARMA haze binwise mass mixing ratio [kg/kg]
    real(r8), intent(in), dimension(pverp) :: masspath                       ! air mass path of each radiative layer [kg m-2]

    real(r8), intent(out), dimension(ntot_wavlnrng,pverp) :: tau_aer    ! sum over elem/bin of tau
    real(r8), intent(out), dimension(ntot_wavlnrng,pverp) :: wtau_aer   ! sum over elem/bin of w*tau
    real(r8), intent(out), dimension(ntot_wavlnrng,pverp) :: gwtau_aer  ! sum over elem/bin of g*w*tau
    ! Optional band range to compute (default: all bands). aerad_driver passes
    ! the solver's optimized range; bands outside it are never read, so their
    ! outputs keep the zero initialization below.
    integer, intent(in), optional :: iwlo, iwhi

!
! Local Variables
!
    integer  :: ik, iw, ie, ib
    integer  :: iwbeg, iwend
    real(r8) :: tau_bin   ! optical depth of one element/bin

!------------------------------------------------------------------------
!
! Start Code
!
    iwbeg = 1
    iwend = ntot_wavlnrng
    if (present(iwlo)) iwbeg = iwlo
    if (present(iwhi)) iwend = iwhi
    tau_aer(:,:) = 0.0
    wtau_aer(:,:) = 0.0
    gwtau_aer(:,:) = 0.0

    do ik=1, pverp
      do ib=1, nbin_carma
        do ie=1, nelem_carma
          if (qcarma(ik,ie,ib) .gt. 0.0) then
            do iw=iwbeg, iwend
              tau_bin = qcarma(ik,ie,ib)*masspath(ik)*kcarma(ie,ib,iw)   ! [kg/kg * kg/m2 * m2/kg]
              tau_aer(iw,ik) = tau_aer(iw,ik) + tau_bin
              wtau_aer(iw,ik) = wtau_aer(iw,ik) + wcarma(ie,ib,iw)*tau_bin
              gwtau_aer(iw,ik) = gwtau_aer(iw,ik) + gcarma(ie,ib,iw)*wcarma(ie,ib,iw)*tau_bin
            enddo
          endif
        enddo
      enddo
    enddo

    return
  end subroutine calc_opd_aero



end module calc_opd_mod
