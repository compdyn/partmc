! Copyright (C) 2007-2012, 2016 Matthew West
! Licensed under the GNU General Public License version 2 or (at your
! option) any later version. See the file COPYING for details.

!> \file
!> The pmc_mosaic module.

!> Interface to the MOSAIC aerosol and gas phase chemistry code.
module pmc_mosaic

  use pmc_aero_data
  use pmc_aero_state
  use pmc_constants
  use pmc_env_state
  use pmc_gas_data
  use pmc_gas_state
  use pmc_mpi
  use pmc_output
  use pmc_util

  !> What to do with a particle that MOSAIC flags: stop the run.
  integer, parameter :: MOSAIC_ON_ERROR_STOP = 1
  !> What to do with a particle that MOSAIC flags: remove it (default).
  integer, parameter :: MOSAIC_ON_ERROR_REMOVE = 2
  !> What to do with a particle that MOSAIC flags: keep MOSAIC's
  !> recovered values.
  integer, parameter :: MOSAIC_ON_ERROR_KEEP = 3

  !> Number of particles that MOSAIC flagged on this process.
  integer, save :: mosaic_n_part_flagged = 0
  !> Number of particles removed because MOSAIC flagged them, on this
  !> process.
  integer, save :: mosaic_n_part_removed = 0
  !> Number of calls in which MOSAIC flagged the whole box (for example,
  !> the ASTEM step limit), on this process.
  integer, save :: mosaic_n_box_flagged = 0
  !> Number of warnings printed about MOSAIC flags on this process.
  integer, save, private :: n_flag_warnings = 0
  !> Maximum number of warnings printed about MOSAIC flags per process.
  integer, parameter, private :: MAX_FLAG_WARNINGS = 10

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Whether MOSAIC support is compiled in.
  logical function mosaic_support()

#ifdef PMC_USE_MOSAIC
    mosaic_support = .true.
#else
    mosaic_support = .false.
#endif

  end function mosaic_support

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Initialize all MOSAIC data-structures.
  subroutine mosaic_init(env_state, aero_data, del_t, do_optical)

#ifdef PMC_USE_MOSAIC
    use module_data_mosaic_aero, only: alpha_ASTEM, rtol_eqb_ASTEM, &
         ptol_mol_ASTEM, mGAS_AER_XFER, mDYNAMIC_SOLVER

    use module_data_mosaic_main, only: &
         mgas, maer, mcld, maeroptic, mshellcore, &
         msolar, mphoto, &
         naerbin, naer_tot, &
         m_partmc_mosaic, &
         ngas_max, ntot_max, naer_max
    use module_data_mosaic_boxmod, only: mmode, lun_aeroptic, &
        tbeg_sec, dt_sec, rlon, rlat, zalt_m, &
        RH, te, pr_atm, cair_mlc, cair_molm3, ppb
    use module_data_mosaic_aero, only: mcoag_flag1, nbin_a_max, &
         mSIZE_FRAMEWORK, mhyst_method, mUNSTRUCTURED, mhyst_uporlo_jhyst, &
         maeroptic_aero, ipmcmos_aero
    use module_data_mosaic_constants, only: avogad
    use module_mosaic_init_aerpar, only: mosaic_init_aer_params
#endif

    !> Environment state.
    type(env_state_t), intent(inout) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Timestep for coagulation.
    real(kind=dp), intent(in) :: del_t
    !> Whether to compute optical properties.
    logical, intent(in) :: do_optical

#ifdef PMC_USE_MOSAIC
    ! MOSAIC function interfaces
    interface
       subroutine LoadPeroxyParameters()
       end subroutine LoadPeroxyParameters
       subroutine init_data_modules()
       end subroutine init_data_modules
        subroutine mosaic_allocate_memory(init_flag)
          integer, optional :: init_flag
        end subroutine
    end interface

    ! local variables
    integer :: i_spec
    character(len=:), allocatable :: unmapped_names
    logical, save :: already_warned_unmapped = .false.

    m_partmc_mosaic = 100

    call init_data_modules  ! initialize indices and vars

    ! allocate aerosol bins
    naerbin = 1
    naer_max = naer_tot * naerbin
    ntot_max = ngas_max + naer_max
    nbin_a_max = naerbin
    call mosaic_allocate_memory()
    ! use the PartMC-MOSAIC species densities and hygroscopicities in
    ! mosaic_init_aer_params (in particular an OC density of 1000 kg/m^3,
    ! not 1400 kg/m^3); the library normally copies this flag from the
    ! input file in readinputfile(), which PartMC does not call, so
    ! without this line it is not set
    ipmcmos_aero = 1
    call mosaic_init_aer_params  ! initialize mw_aer_mac, dens_aer_mac, etc.

    ! parameters
    mmode = 1               ! 1 = time integration, 2 = parametric analysis
    mgas = 1                ! 1 = gas chem on, 0 = gas chem off
    maer = 1               ! 1 = aer chem on, 0 = aer chem off
    mcoag_flag1 = 0
    mSIZE_FRAMEWORK = mUNSTRUCTURED ! particle-resolved (unstructured bins)
    mhyst_method = mhyst_uporlo_jhyst ! use jhyst_leg for hysteresis
    mcld = 0                ! 1 = cld chem on, 0 = cld chem off
    if (do_optical) then
       maeroptic = 1        ! 1 = aer_optical on, 0 = aer_optical off
    else
       maeroptic = 0
    end if
    ! the aerosol-side optical flag gates the refractive-index calculation
    ! inside calc_dry_n_wet_aerosol_props(); the library normally copies it
    ! from maeroptic in readinputfile(), which PartMC does not call
    maeroptic_aero = maeroptic
    mshellcore = 1          ! 0 = no shellcore, 1 = core is BC only
                            ! 2 = core is BC and DUST
    msolar = 1              ! 1 = diurnally varying phot, 2 = fixed phot
    mphoto = 2              ! 1 = Rick's param, 2 = Yang's param
    mGAS_AER_XFER = 1       ! 1 = gas-aerosol partitioning, 0 = no partition
    mDYNAMIC_SOLVER = 1     ! 1 = astem, 2 = lsodes
    alpha_ASTEM = 0.5d0     ! solver parameter. range: 0.01 - 1.0
    rtol_eqb_ASTEM = 0.01d0 ! relative eqb tolerance. range: 0.01 - 0.03
    ptol_mol_ASTEM = 0.01d0 ! percent mol tolerance.  range: 0.01 - 1.0

    ! time variables
    dt_sec = del_t                                 ! time-step (s)
    ! time since the beginning of the year, 00:00 UTC (s). PartMC counts
    ! start_day from 1 on 1 January, while MOSAIC counts days from 0 (it puts
    ! noon on 21 March at day 79.5, for a year that is not a leap year)
    tbeg_sec = (env_state%start_day - 1)*24*3600 + &
         nint(env_state%start_time)

    ! geographic location
    rlon = deg2rad(env_state%longitude)            ! longitude
    rlat = deg2rad(env_state%latitude)             ! latitude
    zalt_m = env_state%altitude                    ! altitude (m)

    ! environmental parameters: map PartMC -> MOSAIC
    RH = env_state%rel_humid * 100.d0              ! relative humidity (%)
    te = env_state%temp                            ! temperature (K)
    pr_atm = env_state%pressure / const%air_std_press ! pressure (atm)
    cair_mlc = avogad*pr_atm/(82.056d0*te)         ! air conc [molec/cc]
    cair_molm3 = 1d6*pr_atm/(82.056d0*te)          ! air conc [mol/m^3]
    ppb = 1d9

    call LoadPeroxyParameters ! Aperox and Bperox only once

    ! ensure H2O is a valid species
    call assert_msg(111041803, aero_data%i_water > 0, &
         "MOSAIC requires H2O as an aerosol species")

    ! warn about species that MOSAIC does not know: they are not
    ! passed to MOSAIC, so they are invisible to it (they do not
    ! contribute to the particle size, chemistry, or optical properties
    ! within MOSAIC) and are passed through unchanged
    unmapped_names = ""
    do i_spec = 1,aero_data_n_spec(aero_data)
       if ((aero_data%mosaic_index(i_spec) == 0) &
            .and. (i_spec /= aero_data%i_water)) then
          unmapped_names = unmapped_names // " " &
               // trim(aero_data%name(i_spec))
       end if
    end do
    if ((pmc_mpi_rank() == 0) .and. (len(unmapped_names) > 0)) then
       call warn_msg(735226416, "aerosol species invisible to MOSAIC " &
            // "(they do not contribute to particle size, chemistry, " &
            // "or optical properties within MOSAIC):" // unmapped_names &
            // " (check spelling; MOSAIC species names are case-sensitive)", &
            already_warned_unmapped)
    end if

#endif

  end subroutine mosaic_init

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Clean-up after running MOSAIC, deallocating memory.
  subroutine mosaic_cleanup()

#ifdef PMC_USE_MOSAIC
    ! MOSAIC function interfaces
    interface
       subroutine mosaic_deallocate_memory()
       end subroutine mosaic_deallocate_memory
    end interface

    call mosaic_deallocate_memory()
#endif

  end subroutine mosaic_cleanup

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Map all data PartMC -> MOSAIC.
  subroutine mosaic_from_partmc(env_state, aero_data, &
       aero_state, gas_data, gas_state)

#ifdef PMC_USE_MOSAIC
    use module_data_mosaic_aero, only: nbin_a, nbin_a_max
    use module_data_mosaic_boxmod, only: tbeg_sec, dt_sec, &
         RH, te, pr_atm, cair_mlc, cair_molm3, ppb, cnn, &
         dt_min, tcur_sec, tmid_sec, told_sec, &
         knum_a, kjhyst_a, kwater_a, kdpdry_a, ksigmag_a
    use module_data_mosaic_main, only: naerbin, naer_tot, ngas_max, &
         naer_max, ntot_max, ntot_used, naerbin_used
    use module_data_mosaic_constants, only: avogad
#endif

    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(in) :: aero_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(in) :: gas_state

#ifdef PMC_USE_MOSAIC
    ! local variables
    real(kind=dp) :: tmar21_sec  ! Time at noon, march 21, UTC (s).
    real(kind=dp) :: conv_fac(aero_data_n_spec(aero_data))
    integer :: i_part, i_spec, i_spec_mosaic
    real(kind=dp) :: num_conc
    integer :: offset
    real(kind=dp) :: V_dry       ! total dry volume per particle (m^3)

    ! MOSAIC function interfaces
    interface
        subroutine mosaic_allocate_memory(init_flag)
          integer, optional :: init_flag
        end subroutine
        subroutine mosaic_deallocate_memory()
        end subroutine mosaic_deallocate_memory
    end interface

    ! update time variables
    tmar21_sec = real((79*24 + 12)*3600, kind=dp)    ! noon, mar 21, UTC
    tcur_sec = real(tbeg_sec, kind=dp) + env_state%elapsed_time
    ! current (old) time since the beg of year 00:00, UTC (s)
    told_sec = tcur_sec - dt_sec   ! start of current timestep

    tmid_sec = tcur_sec + 0.5d0*dt_sec
    if(tmid_sec .ge. tmar21_sec)then
       tmid_sec = tmid_sec - tmar21_sec     ! seconds since noon, march 21
    else
       tmid_sec = tmid_sec &
            + dble(((365-79)*24 - 12)*3600) ! seconds since noon, march 21
    endif

    ! transport timestep (min)
    dt_min = dt_sec/60d0

    ! compute aerosol conversion factors
    do i_spec = 1,aero_data_n_spec(aero_data)
       ! converts m^3(species) to umol(species)/m^3(air)
       conv_fac(i_spec) = 1.0d6 * aero_data%density(i_spec) &
            / aero_data%molec_weight(i_spec)
    enddo

    ! environmental parameters: map PartMC -> MOSAIC
    RH = env_state%rel_humid * 100.d0              ! relative humidity (%)
    te = env_state%temp                            ! temperature (K)
    pr_atm = env_state%pressure / const%air_std_press ! pressure (atm)
    cair_mlc = avogad*pr_atm/(82.056d0*te)   ! air conc [molec/cc]
    cair_molm3 = 1d6*pr_atm/(82.056d0*te)    ! air conc [mol/m^3]
    ppb = 1d9

    ! aerosol data: map PartMC -> MOSAIC
    nbin_a = aero_state_total_particles(aero_state)
    naerbin_used = nbin_a
    ntot_used = ngas_max + nbin_a * naer_tot
    if (nbin_a > naerbin) then
       ! deallocate before reallocating with larger size
       call mosaic_deallocate_memory()
       naerbin = nbin_a
       naer_max = naer_tot * naerbin
       ntot_max = ngas_max + naer_max
       nbin_a_max = naerbin
       call mosaic_allocate_memory()
    end if
    cnn = 0d0    ! initialize to zero
    ! work backwards for consistency with mosaic_to_partmc(), which
    ! has specific ordering requirements
    do i_part = aero_state_n_part(aero_state),1,-1
       offset = ngas_max + (i_part - 1)*naer_tot
       num_conc = aero_weight_array_num_conc(aero_state%awa, &
            aero_state%apa%particle(i_part), aero_data)
       do i_spec = 1,aero_data_n_spec(aero_data)
          i_spec_mosaic = aero_data%mosaic_index(i_spec)
          if (i_spec_mosaic > 0) then
             ! convert m^3(species) to umol(species)/m^3(air)
              cnn(offset + kwater_a + i_spec_mosaic) &
                  = aero_state%apa%particle(i_part)%vol(i_spec) &
                  * conv_fac(i_spec) * num_conc
          end if
       end do
       ! handle water specially
       ! convert m^3(water) to kg(water)/m^3(air)
       cnn(offset + kwater_a) = &
            aero_state%apa%particle(i_part)%vol(aero_data%i_water) &
            * aero_data%density(aero_data%i_water) * num_conc
        cnn(offset + knum_a) = 1d-6 * num_conc ! num conc (#/cc(air))
        ! compute dry diameter (µm) from total dry volume
        V_dry = 0.0d0
        do i_spec = 1, aero_data_n_spec(aero_data)
           if (i_spec /= aero_data%i_water) then
              V_dry = V_dry + aero_state%apa%particle(i_part)%vol(i_spec)
           end if
        end do
        if (V_dry > 0.0d0) then
           cnn(offset + kdpdry_a) = (6.0d0 * V_dry / const%pi)**(1.0d0/3.0d0) * 1.0d6
        else
           cnn(offset + kdpdry_a) = 1.0d-3  ! 1 nm default for negligible mass
        end if
        cnn(offset + ksigmag_a) = 1.0d0  ! monodisperse (unstructured/particle-resolved)
        cnn(offset +  kjhyst_a) = aero_state%apa%particle(i_part)%water_hyst_leg
    end do
    ! gas chemistry: map PartMC -> MOSAIC
    do i_spec = 1,gas_data_n_spec(gas_data)
       i_spec_mosaic = gas_data%mosaic_index(i_spec)
       if (i_spec_mosaic > 0) then
          ! convert ppbv to molec/cc
          cnn(i_spec_mosaic) = gas_state%mix_rat(i_spec) * cair_mlc / ppb
       end if
    end do
#endif

  end subroutine mosaic_from_partmc

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Map all data MOSAIC -> PartMC.
  subroutine mosaic_to_partmc(env_state, aero_data, aero_state, gas_data, &
       gas_state, uuid, on_error)

#ifdef PMC_USE_MOSAIC
    use module_data_mosaic_main, only: msolar, naer_tot, ngas_max
    use module_data_mosaic_aero, only: mosaic_bin_status, mosaic_box_status
    use module_data_mosaic_boxmod, only: cnn, &
         cair_mlc, ppb, te, pr_atm, cos_sza, RH, &
         knum_a, kjhyst_a, kwater_a
    use module_data_mosaic_constants, only: avogad
#endif

    !> Environment state.
    type(env_state_t), intent(inout) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(inout) :: gas_state
    !> UUID for this simulation.
    character(len=PMC_UUID_LEN), intent(in) :: uuid
    !> What to do with particles that MOSAIC flags (MOSAIC_ON_ERROR_STOP,
    !> MOSAIC_ON_ERROR_REMOVE or MOSAIC_ON_ERROR_KEEP).
    integer, intent(in) :: on_error

#ifdef PMC_USE_MOSAIC
    ! local variables
    real(kind=dp) :: conv_fac(aero_data_n_spec(aero_data)), num_conc
    integer :: i_part, i_spec, i_spec_mosaic
    integer :: offset, n_flagged, i_first
    real(kind=dp), allocatable :: reweight_num_conc(:)

    ! compute aerosol conversion factors
    do i_spec = 1,aero_data_n_spec(aero_data)
       ! converts m^3(species) to umol(species)/m^3(air)
       conv_fac(i_spec) = 1.0d6 * aero_data%density(i_spec) &
            / aero_data%molec_weight(i_spec)
    enddo

    ! environmental parameters: map MOSAIC -> PartMC
    env_state%rel_humid = RH / 100d0
    env_state%temp = te
    env_state%pressure = pr_atm * const%air_std_press
    if (msolar == 1) then
       env_state%solar_zenith_angle = acos(cos_sza)
    end if
    cair_mlc = avogad*pr_atm/(82.056d0*te)   ! air conc [molec/cc]
    ppb = 1d9

    ! gas chemistry: map MOSAIC -> PartMC
    do i_spec = 1,gas_data_n_spec(gas_data)
       i_spec_mosaic = gas_data%mosaic_index(i_spec)
       if (i_spec_mosaic > 0) then
          ! convert molec/cc to ppbv
          gas_state%mix_rat(i_spec) = cnn(i_spec_mosaic) / cair_mlc * ppb
       end if
    end do

    ! We're modifying particle diameters, so the bin sort is now invalid
    aero_state%valid_sort = .false.

    ! aerosol data: map MOSAIC -> PartMC
    allocate(reweight_num_conc(aero_state_n_part(aero_state)))
    call aero_state_num_conc_for_reweight(aero_state, aero_data, &
         reweight_num_conc)
    do i_part = 1,aero_state_n_part(aero_state),1
       offset = ngas_max + (i_part - 1)*naer_tot
       num_conc = aero_weight_array_num_conc(aero_state%awa, &
            aero_state%apa%particle(i_part), aero_data)
       do i_spec = 1,aero_data_n_spec(aero_data)
          i_spec_mosaic = aero_data%mosaic_index(i_spec)
          if (i_spec_mosaic > 0) then
             ! convert umol(species)/m^3(air) to m^3(species)
             aero_state%apa%particle(i_part)%vol(i_spec) = &
                  cnn(offset + kwater_a + i_spec_mosaic) &
                  / (conv_fac(i_spec) * num_conc)
          end if
       end do
       ! MOSAIC returns jhyst_undefined (-1) for particles that it did
       ! not process (no_aerosol); these keep their hysteresis leg
       if (nint(cnn(offset + kjhyst_a)) >= 0) then
          aero_state%apa%particle(i_part)%water_hyst_leg &
               = nint(cnn(offset + kjhyst_a))
       end if

       ! handle water specially
       ! convert kg(water)/m^3(air) to m^3(water)
       aero_state%apa%particle(i_part)%vol(aero_data%i_water) = &
            cnn(offset +  kwater_a) / aero_data%density(aero_data%i_water) / num_conc
!            water_a(i_part) / aero_data%density(aero_data%i_water) / num_conc
    end do

    ! Conditions that MOSAIC recovered from (they used to stop the
    ! program). See mosaic_box_status and mosaic_bin_status in MOSAIC's
    ! module_data_mosaic_aero for the meaning of each bit.
    if (mosaic_box_status /= 0) then
       mosaic_n_box_flagged = mosaic_n_box_flagged + 1
       call assert_msg(245170601, on_error /= MOSAIC_ON_ERROR_STOP, &
            'MOSAIC flagged the box, status ' &
            // trim(integer_to_string(mosaic_box_status)))
       call warn_flags('MOSAIC flagged the box, status ' &
            // trim(integer_to_string(mosaic_box_status)))
    end if
    n_flagged = 0
    if (allocated(mosaic_bin_status)) then
       n_flagged = count(mosaic_bin_status(1:aero_state_n_part(aero_state)) &
            /= 0)
    end if
    if (n_flagged > 0) then
       mosaic_n_part_flagged = mosaic_n_part_flagged + n_flagged
       do i_first = 1,aero_state_n_part(aero_state)
          if (mosaic_bin_status(i_first) /= 0) exit
       end do
       call assert_msg(245170602, on_error /= MOSAIC_ON_ERROR_STOP, &
            'MOSAIC flagged ' // trim(integer_to_string(n_flagged)) &
            // ' particle(s); the first is particle ' &
            // trim(integer_to_string(i_first)) // ' with status ' &
            // trim(integer_to_string(mosaic_bin_status(i_first))))
       if (on_error == MOSAIC_ON_ERROR_REMOVE) then
          ! Work backwards: removing particle i_part moves the last
          ! particle into its place, and that one has already been checked.
          do i_part = aero_state_n_part(aero_state),1,-1
             if (mosaic_bin_status(i_part) /= 0) then
                reweight_num_conc(i_part) = reweight_num_conc( &
                     aero_state_n_part(aero_state))
                call aero_state_remove_particle_no_info(aero_state, i_part)
             end if
          end do
          reweight_num_conc = reweight_num_conc(1:aero_state_n_part(aero_state))
          mosaic_n_part_removed = mosaic_n_part_removed + n_flagged
          call warn_flags('MOSAIC flagged ' // trim(integer_to_string( &
               n_flagged)) // ' particle(s), removed; the first had status ' &
               // trim(integer_to_string(mosaic_bin_status(i_first))))
       else
          call warn_flags('MOSAIC flagged ' // trim(integer_to_string( &
               n_flagged)) // ' particle(s), kept; the first had status ' &
               // trim(integer_to_string(mosaic_bin_status(i_first))))
       end if
    end if

    ! adjust particles to account for weight changes
    call aero_state_reweight(aero_state, aero_data, reweight_num_conc)

#endif

  end subroutine mosaic_to_partmc

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Print a warning about MOSAIC flags, for the first MAX_FLAG_WARNINGS
  !> only. The counts are in mosaic_n_part_flagged,
  !> mosaic_n_part_removed and mosaic_n_box_flagged.
  subroutine warn_flags(msg)

    !> Warning message.
    character(len=*), intent(in) :: msg

    n_flag_warnings = n_flag_warnings + 1
    if (n_flag_warnings <= MAX_FLAG_WARNINGS) then
       call warn_msg(245170603, msg)
       if (n_flag_warnings == MAX_FLAG_WARNINGS) then
          call warn_msg(245170604, 'no more warnings about MOSAIC flags ' &
               // 'will be printed by this process')
       end if
    end if

  end subroutine warn_flags

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Do one timestep with MOSAIC.
  !!
  !! If \c do_optical is set, the aerosol optical properties are also
  !! computed here (mosaic_aero_optical()), from the state after the
  !! chemistry.
  !!
  !! MOSAIC flags a particle when it recovers from a condition that
  !! used to stop the program (for example, zero water in a liquid
  !! particle). By default such particles are removed and a warning is
  !! printed; \c on_error can instead keep them or stop the run.
  subroutine mosaic_timestep(env_state, aero_data, aero_state, gas_data, &
       gas_state, do_optical, uuid, on_error)

#ifdef PMC_USE_MOSAIC
    use module_data_mosaic_main, only: msolar
    use module_data_mosaic_aero, only: nbin_a_max
#endif

    !> Environment state.
    type(env_state_t), intent(inout) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(inout) :: gas_state
    !> Whether to compute optical properties.
    logical, intent(in) :: do_optical
    !> UUID for this simulation.
    character(len=PMC_UUID_LEN), intent(in) :: uuid
    !> What to do with particles that MOSAIC flags: MOSAIC_ON_ERROR_STOP,
    !> MOSAIC_ON_ERROR_REMOVE (default) or MOSAIC_ON_ERROR_KEEP.
    integer, intent(in), optional :: on_error

#ifdef PMC_USE_MOSAIC

  !Local variables
  integer :: it, use_on_error
  integer, allocatable :: jaerosolstate(:)
  integer, allocatable :: iter_MESA(:)
  real(kind=dp), allocatable :: dp_wet_a(:)
  real(kind=dp), allocatable :: aH2O_a(:), gam_ratio(:)

    ! MOSAIC function interfaces
    interface
       subroutine SolarZenithAngle()
       end subroutine SolarZenithAngle
       subroutine IntegrateChemistry( it, jaerosolstate, dp_wet_a, aH2O_a, gam_ratio, iter_mesa)
        use module_data_mosaic_kind,  only: r8
        use module_data_mosaic_aero,  only: nbin_a_max
       integer, intent(in) :: it
  integer,  intent(out), dimension(nbin_a_max) :: iter_MESA
  real(r8), intent(out), dimension(nbin_a_max) :: aH2O_a, gam_ratio
  integer, dimension(nbin_a_max) :: jaerosolstate
  real(r8), dimension(nbin_a_max) :: dp_wet_a
       end subroutine IntegrateChemistry
    end interface

    ! map PartMC -> MOSAIC
    call mosaic_from_partmc(env_state, aero_data, aero_state, gas_data, &
         gas_state)

    allocate(jaerosolstate(nbin_a_max))
    allocate(iter_MESA(nbin_a_max))
    allocate(dp_wet_a(nbin_a_max))
    allocate(aH2O_a(nbin_a_max))
    allocate(gam_ratio(nbin_a_max))

    if (msolar == 1) then
      call SolarZenithAngle
    end if

     ! it = 1 on every call. MOSAIC v2 updates its temperature-dependent
     ! constants on every call whatever it is; with mhyst_uporlo_jhyst, it
     ! only gates the mass-balance messages (printed while it <= 48)
     it = 1
     jaerosolstate = 0
     ! intent(inout) in MOSAIC, and not set there for particles that it
     ! does not process
     dp_wet_a = 0d0
     iter_MESA = 0
     aH2O_a = 0d0
     gam_ratio = 0d0
     call IntegrateChemistry( it,          & !intent-ins
         jaerosolstate, dp_wet_a,         & !intent-inouts
          aH2O_a, gam_ratio, iter_mesa     ) !intent-outs

    ! compute optical properties from the post-chemistry MOSAIC state
    ! (cnn), before mosaic_to_partmc() which may change the number of
    ! particles
    if (do_optical) then
       call mosaic_aero_optical(env_state, aero_data, &
            aero_state, gas_data, gas_state)
    end if

    use_on_error = MOSAIC_ON_ERROR_REMOVE
    if (present(on_error)) use_on_error = on_error
    call assert_msg(245170605, (use_on_error == MOSAIC_ON_ERROR_STOP) &
         .or. (use_on_error == MOSAIC_ON_ERROR_REMOVE) &
         .or. (use_on_error == MOSAIC_ON_ERROR_KEEP), &
         'unknown on_error value ' // trim(integer_to_string(use_on_error)))
    call mosaic_to_partmc(env_state, aero_data, aero_state, gas_data, &
         gas_state, uuid, use_on_error)
#endif

  end subroutine mosaic_timestep

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Compute the optical properties of each aerosol particle.
  !!
  !! Assumes the caller has already mapped the current aerosol composition
  !! into the MOSAIC cnn() array. The optical properties are currently
  !! computed every timestep from within mosaic_timestep(); this decision
  !! could be re-evaluated in the future.
  subroutine mosaic_aero_optical(env_state, aero_data, &
       aero_state, gas_data, gas_state)

#ifdef PMC_USE_MOSAIC
    use module_data_mosaic_kind, only: r8
    use module_data_mosaic_aero, only: naer, nelectrolyte, &
         ngas_aerchtot, ngas_volatile, nbin_a, nbin_a_max, jtotal, &
         ref_index_a, dens_comp_a, mw_comp_a, dens_aer_mac, mw_aer_mac
    use module_data_mosaic_main, only: ngas_max, naer_tot
    use module_data_mosaic_boxmod, only: cnn, knum_a, kwater_a, kdpdry_a
    use module_mosaic_box_aerchem, only: aerosol_optical_properties
    use module_mosaic_miedriver, only: miedriver
#endif

    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(in) :: gas_state

#ifdef PMC_USE_MOSAIC
    integer :: i_part, iaer, offset, n_part
    real(r8) :: vlambc, qextc, qscatc, gscac, extc, scatc
    real(r8) :: tot_cl_in, tot_nh4_in, tot_no3_in, XT

    ! MOSAIC aerchem working arrays, sized to the current bin count
    integer,  allocatable :: jaerosolstate(:), jphase(:)
    real(r8), allocatable :: num_a(:), water_a(:)
    real(r8), allocatable :: Dp_dry_a(:), Dp_wet_a(:), dp_core_a(:)
    real(r8), allocatable :: area_dry_a(:), area_wet_a(:)
    real(r8), allocatable :: dens_dry_a(:), dens_wet_a(:)
    real(r8), allocatable :: mass_dry_a(:), mass_wet_a(:)
    real(r8), allocatable :: vol_dry_a(:), vol_wet_a(:)
    real(r8), allocatable :: aer(:,:,:), electrolyte(:,:,:)
    real(r8), allocatable :: gas(:), total_species(:)
    complex,  allocatable :: ri_shell_a(:), ri_avg_a(:), ri_core_a(:)

    ! This routine assumes the caller has already mapped the current
    ! (post-chemistry) aerosol composition into the MOSAIC cnn() array,
    ! either via mosaic_timestep()/IntegrateChemistry() or an explicit
    ! mosaic_from_partmc() call. We do NOT re-map here, so that the optical
    ! properties reflect the post-chemistry state.
    n_part = aero_state_n_part(aero_state)
    if (n_part < 1) return
    nbin_a = n_part

    allocate(jaerosolstate(nbin_a_max), jphase(nbin_a_max))
    allocate(num_a(nbin_a_max), water_a(nbin_a_max))
    allocate(Dp_dry_a(nbin_a_max), Dp_wet_a(nbin_a_max), dp_core_a(nbin_a_max))
    allocate(area_dry_a(nbin_a_max), area_wet_a(nbin_a_max))
    allocate(dens_dry_a(nbin_a_max), dens_wet_a(nbin_a_max))
    allocate(mass_dry_a(nbin_a_max), mass_wet_a(nbin_a_max))
    allocate(vol_dry_a(nbin_a_max), vol_wet_a(nbin_a_max))
    allocate(aer(naer,3,nbin_a_max), electrolyte(nelectrolyte,3,nbin_a_max))
    allocate(gas(ngas_aerchtot), total_species(ngas_volatile))
    allocate(ri_shell_a(nbin_a_max), ri_avg_a(nbin_a_max), &
         ri_core_a(nbin_a_max))

    aer = 0.0_r8
    electrolyte = 0.0_r8
    num_a = 0.0_r8
    water_a = 0.0_r8
    Dp_dry_a = 0.0_r8
    ! Dp_wet_a/dp_core_a and the dry/wet property arrays are intent(inout)
    ! and only written by aerosol_optical_properties() for bins it deems
    ! valid; bins flagged no_aerosol are left untouched, so they MUST be
    ! pre-zeroed or the Mie driver would receive uninitialized diameters.
    Dp_wet_a = 0.0_r8
    dp_core_a = 0.0_r8
    area_dry_a = 0.0_r8
    area_wet_a = 0.0_r8
    dens_dry_a = 0.0_r8
    dens_wet_a = 0.0_r8
    mass_dry_a = 0.0_r8
    mass_wet_a = 0.0_r8
    vol_dry_a = 0.0_r8
    vol_wet_a = 0.0_r8
    jaerosolstate = 0
    jphase = jtotal
    ! optics use the existing condensed phase only
    gas = 0.0_r8
    total_species = 0.0_r8
    tot_cl_in = 0.0_r8
    tot_nh4_in = 0.0_r8
    tot_no3_in = 0.0_r8
    XT = 0.0_r8
    ri_shell_a = (0.0, 0.0)
    ri_avg_a = (0.0, 0.0)
    ri_core_a = (0.0, 0.0)

    ! unpack post-chemistry cnn() -> MOSAIC aerchem working arrays
    do i_part = 1,n_part
       offset = ngas_max + (i_part - 1)*naer_tot
       num_a(i_part) = cnn(offset + knum_a)             ! #/cc(air)
       water_a(i_part) = cnn(offset + kwater_a)           ! kg/m^3(air)
       Dp_dry_a(i_part) = cnn(offset + kdpdry_a) * 1.0d-4  ! um -> cm
       do iaer = 1, naer
          ! cnn species are umol/m^3(air); aer expects nmol/m^3(air)
          aer(iaer, jtotal, i_part) = cnn(offset + kwater_a + iaer) * 1.0d3
       end do
    end do

    ! compute wet & core diameters and shell/core refractive indices
    call aerosol_optical_properties( &
         gas, aer, num_a, water_a, &
         dens_comp_a, mw_comp_a, dens_aer_mac, mw_aer_mac, ref_index_a, &
         Dp_dry_a, Dp_wet_a, dp_core_a, &
         ri_shell_a, ri_core_a, ri_avg_a, jaerosolstate, jphase, &
         tot_cl_in, tot_nh4_in, tot_no3_in, XT, area_dry_a, area_wet_a, &
         dens_dry_a, dens_wet_a, mass_dry_a, mass_wet_a, vol_dry_a, &
         vol_wet_a, total_species, electrolyte)

    ! per-particle Mie calculation at 550 nm, then map results -> PartMC
    do i_part = 1,n_part
       if (Dp_wet_a(i_part) <= 0.0_r8) then
          ! MOSAIC did not process this particle (no_aerosol: no dry mass
          ! of species MOSAIC knows, or below its mass cutoff), so it has no
          ! wet diameter, and the Mie driver would compute
          ! dp_core_a/Dp_wet_a = 0/0. Such a particle has no optical effect.
          aero_state%apa%particle(i_part)%absorb_cross_sect = 0d0
          aero_state%apa%particle(i_part)%scatter_cross_sect = 0d0
          aero_state%apa%particle(i_part)%asymmetry = 0d0
          aero_state%apa%particle(i_part)%refract_shell = (0d0, 0d0)
          aero_state%apa%particle(i_part)%refract_core = (0d0, 0d0)
          aero_state%apa%particle(i_part)%core_vol = 0d0
          cycle
       end if
       vlambc = 0.550d0 ! wavelength (um)
       call miedriver(Dp_wet_a(i_part), dp_core_a(i_part), &
            ri_shell_a(i_part), ri_core_a(i_part), vlambc, &
            qextc, qscatc, gscac, extc, scatc)
       aero_state%apa%particle(i_part)%absorb_cross_sect = &
            (extc - scatc) / 1d4                            ! cm^2 -> m^2
       aero_state%apa%particle(i_part)%scatter_cross_sect = &
            scatc / 1d4                                     ! cm^2 -> m^2
       aero_state%apa%particle(i_part)%asymmetry = gscac    ! (1)
       aero_state%apa%particle(i_part)%refract_shell = &
            cmplx(ri_shell_a(i_part), kind=dc) ! (1)
       aero_state%apa%particle(i_part)%refract_core = &
            cmplx(ri_core_a(i_part), kind=dc) ! (1)
       aero_state%apa%particle(i_part)%core_vol = &
            aero_data_diam2vol(aero_data, dp_core_a(i_part)) / 1d6 ! (m^3)
    end do
#endif

  end subroutine mosaic_aero_optical

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Compute the optical properties of each aerosol particle for initial
  !> timestep.
  subroutine mosaic_aero_optical_init(env_state, aero_data, &
       aero_state, gas_data, gas_state)

    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(in) :: gas_state

#ifdef PMC_USE_MOSAIC
    ! map PartMC -> MOSAIC
    call mosaic_from_partmc(env_state, aero_data, aero_state, &
         gas_data, gas_state)

    call mosaic_aero_optical(env_state, aero_data, &
         aero_state, gas_data, gas_state)
#endif

  end subroutine mosaic_aero_optical_init

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Set the wavelength that the optical cross-sections are calculated at
  !> with MOSAIC: 550 nm (the Mie calculation in mosaic_aero_optical()).
  subroutine mosaic_optical_wavelengths(aero_data)

    type(aero_data_t), intent(inout) :: aero_data

    if(allocated(aero_data%wavelengths)) deallocate(aero_data%wavelengths)
    allocate(aero_data%wavelengths(n_swbands))
    aero_data%wavelengths = 550.0d0 * 1d-9

  end subroutine mosaic_optical_wavelengths

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module pmc_mosaic
