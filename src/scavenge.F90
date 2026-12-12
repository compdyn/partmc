! Copyright (C) 2026 Matthew West
! Licensed under the GNU General Public License version 2 or (at your
! option) any later version. See the file COPYING for details.

!> \file
!> The pmc_scavenge module.

!> Wet scavenging and in-cloud aqueous sulfate production, prescribed
!> by a timed cloud and precipitation profile.
!!
!! While a cloud is present (supersaturation \f$s > 0\f$), particles
!! whose dry critical supersaturation from kappa-Kohler theory
!! (Petters and Kreidenweis, 2007, Atmos. Chem. Phys. 7, 1961-1971) is
!! at most \f$s\f$ are activated to cloud droplets. Each time step:
!!
!!   1. Particles are removed at a first-order rate: activated
!!      particles at \c rate_act (nucleation scavenging followed by
!!      rain-out) and the others at \c rate_int (impaction scavenging
!!      of interstitial and below-cloud particles); see Seinfeld and
!!      Pandis (2016, Atmospheric Chemistry and Physics, 3rd ed.,
!!      Chapter 20).
!!   2. While \f$s > 0\f$, gas-phase SO2 is oxidized to particulate
!!      sulfate at the first-order rate \c rate_aq, limited by the H2O2
!!      available, which is consumed one-to-one in moles (S(IV)
!!      oxidation by H2O2 dominates in cloud water at pH below about
!!      5; Seinfeld and Pandis, 2016, Chapter 7). The new sulfate is
!!      shared equally among the activated particles in number terms:
!!      the H2O2 path is nearly independent of pH and its rate is
!!      proportional to the droplet volume, and droplets that grow in
!!      the same updraft have similar sizes. This adds mass to the
!!      larger, activated particles only and so produces the minimum
!!      between the Aitken and accumulation modes seen downwind of
!!      non-precipitating clouds (Hoppel et al., 1986, Geophys. Res.
!!      Lett. 13, 125-128).
!!   3. The soluble gases in \c SCAVENGE_GAS_NAMES are removed at the
!!      first-order rate \c rate_gas.
!!
!! The supersaturation and rates are prescribed (piecewise constant in
!! time), not computed from cloud microphysics. Ammonium uptake to
!! neutralize the new sulfate is left to the gas-aerosol partitioning
!! scheme (for example MOSAIC).
module pmc_scavenge

  use pmc_util
  use pmc_constants
  use pmc_rand
  use pmc_spec_file
  use pmc_env_state
  use pmc_aero_data
  use pmc_aero_particle
  use pmc_aero_state
  use pmc_aero_info
  use pmc_aero_weight_array
  use pmc_gas_data
  use pmc_gas_state
  use pmc_mpi
#ifdef PMC_USE_MPI
  use mpi
#endif

  !> Number of soluble gases removed by precipitation.
  integer, parameter :: SCAVENGE_N_GAS = 5
  !> Soluble gases removed at the rate \c rate_gas. Species that are
  !> not in the gas data are skipped.
  character(len=5), parameter :: SCAVENGE_GAS_NAMES(SCAVENGE_N_GAS) &
       = ["HNO3 ", "H2SO4", "NH3  ", "H2O2 ", "SO2  "]

  !> Prescribed cloud and precipitation profile.
  !!
  !! Each value holds from its time until the next time (piecewise
  !! constant). Times are counted from the start of the run, so a run
  !! restarted from a saved state starts its profile again at zero.
  type scavenge_t
     !> Start times of the profile intervals (s).
     real(kind=dp), allocatable :: time(:)
     !> Cloud supersaturation (1), 0 for no cloud.
     real(kind=dp), allocatable :: supersat(:)
     !> Removal rate of activated particles (s^{-1}).
     real(kind=dp), allocatable :: rate_act(:)
     !> Removal rate of non-activated particles (s^{-1}).
     real(kind=dp), allocatable :: rate_int(:)
     !> First-order rate of aqueous SO2 oxidation in cloud (s^{-1}).
     real(kind=dp), allocatable :: rate_aq(:)
     !> Removal rate of soluble gases (s^{-1}).
     real(kind=dp), allocatable :: rate_gas(:)
  end type scavenge_t

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Do scavenging and aqueous sulfate production for one time step.
  !!
  !! The profile is evaluated at the middle of the time step, so a
  !! profile interval whose ends are multiples of \c del_t applies to
  !! exactly the time steps inside it.
  subroutine scavenge_timestep(scavenge, time, del_t, env_state, &
       aero_data, aero_state, gas_data, gas_state, n_scav)

    !> Scavenging profile.
    type(scavenge_t), intent(in) :: scavenge
    !> Time at the end of the time step, from the start of the run (s).
    real(kind=dp), intent(in) :: time
    !> Time step (s).
    real(kind=dp), intent(in) :: del_t
    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(inout) :: gas_state
    !> Number of computational particles removed.
    integer, intent(out) :: n_scav

    real(kind=dp) :: supersat, rate_act, rate_int, rate_aq, rate_gas
    logical, allocatable :: activated(:)

    call scavenge_profile_values(scavenge, time - del_t / 2d0, supersat, &
         rate_act, rate_int, rate_aq, rate_gas)

    n_scav = 0
    if ((rate_act > 0d0) .or. (rate_int > 0d0) .or. (rate_aq > 0d0)) then
       call scavenge_activated(supersat, env_state, aero_data, aero_state, &
            activated)
       call scavenge_remove_particles(rate_act, rate_int, del_t, &
            aero_state, activated, n_scav)
       if ((supersat > 0d0) .and. (rate_aq > 0d0)) then
          call scavenge_aqueous_sulfate(rate_aq, del_t, env_state, &
               aero_data, aero_state, gas_data, gas_state, activated)
       end if
    end if
    if (rate_gas > 0d0) then
       call scavenge_gases(rate_gas, del_t, gas_data, gas_state)
    end if

  end subroutine scavenge_timestep

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Return the profile values that hold at the given time.
  subroutine scavenge_profile_values(scavenge, time, supersat, rate_act, &
       rate_int, rate_aq, rate_gas)

    !> Scavenging profile.
    type(scavenge_t), intent(in) :: scavenge
    !> Time from the start of the run (s).
    real(kind=dp), intent(in) :: time
    !> Cloud supersaturation (1).
    real(kind=dp), intent(out) :: supersat
    !> Removal rate of activated particles (s^{-1}).
    real(kind=dp), intent(out) :: rate_act
    !> Removal rate of non-activated particles (s^{-1}).
    real(kind=dp), intent(out) :: rate_int
    !> Aqueous SO2 oxidation rate (s^{-1}).
    real(kind=dp), intent(out) :: rate_aq
    !> Soluble gas removal rate (s^{-1}).
    real(kind=dp), intent(out) :: rate_gas

    integer :: i

    i = max(1, find_1d(size(scavenge%time), scavenge%time, time))
    supersat = scavenge%supersat(i)
    rate_act = scavenge%rate_act(i)
    rate_int = scavenge%rate_int(i)
    rate_aq = scavenge%rate_aq(i)
    rate_gas = scavenge%rate_gas(i)

  end subroutine scavenge_profile_values

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Find the particles that are activated at the given supersaturation:
  !> those whose critical supersaturation, from their dry diameter and
  !> volume-weighted kappa at the current temperature, is at most \c
  !> supersat. With \c supersat at most zero, no particle is activated.
  subroutine scavenge_activated(supersat, env_state, aero_data, &
       aero_state, activated)

    !> Cloud supersaturation (1).
    real(kind=dp), intent(in) :: supersat
    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(in) :: aero_state
    !> Whether each particle is activated.
    logical, allocatable, intent(inout) :: activated(:)

    integer :: i_part

    if (allocated(activated)) deallocate(activated)
    allocate(activated(aero_state_n_part(aero_state)))
    activated = .false.
    if (supersat <= 0d0) return
    do i_part = 1,aero_state_n_part(aero_state)
       ! a particle with no dry material has no critical supersaturation
       if (aero_particle_dry_volume(aero_state%apa%particle(i_part), &
            aero_data) <= 0d0) cycle
       activated(i_part) = (aero_particle_crit_rel_humid( &
            aero_state%apa%particle(i_part), aero_data, env_state) - 1d0 &
            <= supersat)
    end do

  end subroutine scavenge_activated

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Remove each activated particle with probability
  !> <tt>1 - exp(-rate_act * del_t)</tt> and each other particle with
  !> probability <tt>1 - exp(-rate_int * del_t)</tt>. Each
  !> computational particle is removed or kept as a whole, so the
  !> weighting is unchanged and the removals are recorded like other
  !> losses to outside the air parcel.
  subroutine scavenge_remove_particles(rate_act, rate_int, del_t, &
       aero_state, activated, n_scav)

    !> Removal rate of activated particles (s^{-1}).
    real(kind=dp), intent(in) :: rate_act
    !> Removal rate of non-activated particles (s^{-1}).
    real(kind=dp), intent(in) :: rate_int
    !> Time step (s).
    real(kind=dp), intent(in) :: del_t
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Whether each particle is activated, kept in step with the
    !> particles as they are removed.
    logical, allocatable, intent(inout) :: activated(:)
    !> Number of computational particles removed.
    integer, intent(out) :: n_scav

    real(kind=dp) :: prob_act, prob_int, prob
    integer :: i_part, n_part
    type(aero_info_t) :: aero_info

    n_scav = 0
    prob_act = 1d0 - exp(-rate_act * del_t)
    prob_int = 1d0 - exp(-rate_int * del_t)
    if ((prob_act <= 0d0) .and. (prob_int <= 0d0)) return
    ! Work backwards: removing particle i_part moves the last particle
    ! into its place, and that one has already been considered.
    do i_part = aero_state_n_part(aero_state),1,-1
       if (activated(i_part)) then
          prob = prob_act
       else
          prob = prob_int
       end if
       if (prob <= 0d0) cycle
       if (pmc_random() >= prob) cycle
       n_part = aero_state_n_part(aero_state)
       activated(i_part) = activated(n_part)
       aero_info%id = aero_state%apa%particle(i_part)%id
       aero_info%action = AERO_INFO_DILUTION
       aero_info%other_id = 0
       call aero_state_remove_particle_with_info(aero_state, i_part, &
            aero_info)
       n_scav = n_scav + 1
    end do
    activated = activated(1:aero_state_n_part(aero_state))

  end subroutine scavenge_remove_particles

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Oxidize SO2 to particulate sulfate in cloud for one time step.
  !!
  !! The SO2 oxidized is <tt>[SO2] (1 - exp(-rate_aq * del_t))</tt>,
  !! limited by and taken from the H2O2 when H2O2 is a gas species. The
  !! sulfate is added as SO4 in equal amounts to each activated
  !! particle in number terms: a computational particle that stands for
  !! the number concentration \f$n_i\f$ gains the volume \f$\Delta V /
  !! N_{\rm act}\f$, where \f$\Delta V\f$ is the new sulfate volume per
  !! volume of air and \f$N_{\rm act} = \sum_{\rm activated} n_i\f$.
  !! The particles are then reweighted, as their sizes have changed.
  subroutine scavenge_aqueous_sulfate(rate_aq, del_t, env_state, &
       aero_data, aero_state, gas_data, gas_state, activated)

    !> Aqueous SO2 oxidation rate (s^{-1}).
    real(kind=dp), intent(in) :: rate_aq
    !> Time step (s).
    real(kind=dp), intent(in) :: del_t
    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(inout) :: gas_state
    !> Whether each particle is activated.
    logical, intent(in) :: activated(:)

    integer :: i_gas_so2, i_gas_h2o2, i_aero_so4, i_part
    real(kind=dp) :: so2_ox_ppb, act_num_conc, so4_vol_conc, so4_vol
    real(kind=dp), allocatable :: reweight_num_conc(:)

    call assert(576207901, size(activated) == aero_state_n_part(aero_state))
    if (.not. any(activated)) return
    i_gas_so2 = gas_data_spec_by_name(gas_data, "SO2")
    if (i_gas_so2 == 0) return
    i_aero_so4 = aero_data_spec_by_name(aero_data, "SO4")
    call assert_msg(966821846, i_aero_so4 > 0, &
         "aqueous sulfate production requires SO4 as an aerosol species")
    i_gas_h2o2 = gas_data_spec_by_name(gas_data, "H2O2")

    so2_ox_ppb = max(0d0, gas_state%mix_rat(i_gas_so2)) &
         * (1d0 - exp(-rate_aq * del_t))
    if (i_gas_h2o2 > 0) then
       so2_ox_ppb = min(so2_ox_ppb, max(0d0, gas_state%mix_rat(i_gas_h2o2)))
    end if
    if (so2_ox_ppb <= 0d0) return

    act_num_conc = 0d0
    do i_part = 1,aero_state_n_part(aero_state)
       if (activated(i_part)) then
          act_num_conc = act_num_conc + aero_weight_array_num_conc( &
               aero_state%awa, aero_state%apa%particle(i_part), aero_data)
       end if
    end do
    if (act_num_conc <= 0d0) return

    gas_state%mix_rat(i_gas_so2) = gas_state%mix_rat(i_gas_so2) - so2_ox_ppb
    if (i_gas_h2o2 > 0) then
       gas_state%mix_rat(i_gas_h2o2) = gas_state%mix_rat(i_gas_h2o2) &
            - so2_ox_ppb
    end if

    ! molecules m^{-3} -> m^3(SO4) m^{-3}
    so4_vol_conc = env_state_ppb_to_conc(env_state, so2_ox_ppb) &
         / const%avagadro * aero_data%molec_weight(i_aero_so4) &
         / aero_data%density(i_aero_so4)
    so4_vol = so4_vol_conc / act_num_conc

    ! particle diameters change, so the bin sort is now invalid
    aero_state%valid_sort = .false.
    allocate(reweight_num_conc(aero_state_n_part(aero_state)))
    call aero_state_num_conc_for_reweight(aero_state, aero_data, &
         reweight_num_conc)
    do i_part = 1,aero_state_n_part(aero_state)
       if (activated(i_part)) then
          aero_state%apa%particle(i_part)%vol(i_aero_so4) &
               = aero_state%apa%particle(i_part)%vol(i_aero_so4) + so4_vol
       end if
    end do
    call aero_state_reweight(aero_state, aero_data, reweight_num_conc)

  end subroutine scavenge_aqueous_sulfate

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Remove the soluble gases in \c SCAVENGE_GAS_NAMES at the
  !> first-order rate \c rate_gas for one time step.
  subroutine scavenge_gases(rate_gas, del_t, gas_data, gas_state)

    !> Soluble gas removal rate (s^{-1}).
    real(kind=dp), intent(in) :: rate_gas
    !> Time step (s).
    real(kind=dp), intent(in) :: del_t
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(inout) :: gas_state

    integer :: i, i_gas
    real(kind=dp) :: factor

    factor = exp(-rate_gas * del_t)
    do i = 1,SCAVENGE_N_GAS
       i_gas = gas_data_spec_by_name(gas_data, trim(SCAVENGE_GAS_NAMES(i)))
       if (i_gas > 0) then
          gas_state%mix_rat(i_gas) = gas_state%mix_rat(i_gas) * factor
       end if
    end do

  end subroutine scavenge_gases

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Read the scavenging profile from a spec file.
  subroutine spec_file_read_scavenge(file, scavenge)

    !> Spec file.
    type(spec_file_t), intent(inout) :: file
    !> Scavenging profile.
    type(scavenge_t), intent(inout) :: scavenge

    character(len=PMC_MAX_FILENAME_LEN) :: sub_filename
    type(spec_file_t) :: sub_file
    character(len=SPEC_LINE_MAX_VAR_LEN), allocatable :: names(:)
    real(kind=dp), allocatable :: vals(:,:)
    character(len=SPEC_LINE_MAX_VAR_LEN), parameter :: expected_names(6) &
         = [character(len=SPEC_LINE_MAX_VAR_LEN) :: "time", "supersat", &
         "rate_act", "rate_int", "rate_aq", "rate_gas"]
    integer :: i

    !> \page input_format_scavenge Input File Format: Scavenging Profile
    !!
    !! The scavenging profile gives the cloud supersaturation and the
    !! scavenging rates as piecewise-constant functions of time: each
    !! value holds from its time until the next time. Times are in
    !! seconds from the start of the run, also when the run is
    !! restarted from a saved state. The file must have exactly these
    !! six lines, in this order, each with the same number of values:
    !!   - \b time (real, unit s): the start time of each interval,
    !!     increasing
    !!   - \b supersat (real, dimensionless): the cloud
    !!     supersaturation, 0 for no cloud. Particles whose dry critical
    !!     supersaturation (kappa-Kohler) is at most this value are
    !!     activated
    !!   - \b rate_act (real, unit s^{-1}): the removal rate of
    !!     activated particles
    !!   - \b rate_int (real, unit s^{-1}): the removal rate of
    !!     non-activated particles
    !!   - \b rate_aq (real, unit s^{-1}): the first-order rate of
    !!     aqueous oxidation of SO2 to particulate SO4 while
    !!     supersat > 0, limited by H2O2 if it is a gas species
    !!   - \b rate_gas (real, unit s^{-1}): the removal rate of the
    !!     soluble gases HNO3, H2SO4, NH3, H2O2 and SO2
    !!
    !! Example:
    !! <pre>
    !! time      0     7200   10800
    !! supersat  0     0.003  0
    !! rate_act  0     2e-4   0
    !! rate_int  0     1e-6   0
    !! rate_aq   0     1e-4   0
    !! rate_gas  0     1e-4   0
    !! </pre>
    !!
    !! See also:
    !!   - \ref spec_file_format --- the input file text format

    call spec_file_read_string(file, 'scavenging_profile', sub_filename)
    call spec_file_open(sub_filename, sub_file)
    call spec_file_read_real_named_array(sub_file, 0, names, vals)
    call spec_file_close(sub_file)

    if (size(names) /= size(expected_names)) then
       call die_msg(667806758, 'scavenging profile ' // trim(sub_filename) &
            // ' must have exactly six lines: time, supersat, rate_act, ' &
            // 'rate_int, rate_aq, rate_gas')
    end if
    do i = 1,size(expected_names)
       if (names(i) /= expected_names(i)) then
          call die_msg(183978664, 'line ' // trim(integer_to_string(i)) &
               // ' of scavenging profile ' // trim(sub_filename) &
               // ' must start with: ' // trim(expected_names(i)) &
               // ' not: ' // trim(names(i)))
       end if
    end do
    call assert_msg(613779595, size(vals, 2) >= 1, &
         'scavenging profile ' // trim(sub_filename) &
         // ' must have at least one time')
    do i = 2,size(vals, 2)
       call assert_msg(305104706, vals(1, i) > vals(1, i - 1), &
            'times in scavenging profile ' // trim(sub_filename) &
            // ' must be increasing')
    end do
    call assert_msg(608754615, all(vals(2:6, :) >= 0d0), &
         'supersaturations and rates in scavenging profile ' &
         // trim(sub_filename) // ' must be non-negative')

    scavenge%time = vals(1, :)
    scavenge%supersat = vals(2, :)
    scavenge%rate_act = vals(3, :)
    scavenge%rate_int = vals(4, :)
    scavenge%rate_aq = vals(5, :)
    scavenge%rate_gas = vals(6, :)

  end subroutine spec_file_read_scavenge

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Determines the number of bytes required to pack the given value.
  integer function pmc_mpi_pack_size_scavenge(val)

    !> Value to pack.
    type(scavenge_t), intent(in) :: val

    pmc_mpi_pack_size_scavenge = &
         pmc_mpi_pack_size_real_array(val%time) &
         + pmc_mpi_pack_size_real_array(val%supersat) &
         + pmc_mpi_pack_size_real_array(val%rate_act) &
         + pmc_mpi_pack_size_real_array(val%rate_int) &
         + pmc_mpi_pack_size_real_array(val%rate_aq) &
         + pmc_mpi_pack_size_real_array(val%rate_gas)

  end function pmc_mpi_pack_size_scavenge

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Packs the given value into the buffer, advancing position.
  subroutine pmc_mpi_pack_scavenge(buffer, position, val)

    !> Memory buffer.
    character, intent(inout) :: buffer(:)
    !> Current buffer position.
    integer, intent(inout) :: position
    !> Value to pack.
    type(scavenge_t), intent(in) :: val

#ifdef PMC_USE_MPI
    integer :: prev_position

    prev_position = position
    call pmc_mpi_pack_real_array(buffer, position, val%time)
    call pmc_mpi_pack_real_array(buffer, position, val%supersat)
    call pmc_mpi_pack_real_array(buffer, position, val%rate_act)
    call pmc_mpi_pack_real_array(buffer, position, val%rate_int)
    call pmc_mpi_pack_real_array(buffer, position, val%rate_aq)
    call pmc_mpi_pack_real_array(buffer, position, val%rate_gas)
    call assert(153678757, &
         position - prev_position <= pmc_mpi_pack_size_scavenge(val))
#endif

  end subroutine pmc_mpi_pack_scavenge

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Unpacks the given value from the buffer, advancing position.
  subroutine pmc_mpi_unpack_scavenge(buffer, position, val)

    !> Memory buffer.
    character, intent(inout) :: buffer(:)
    !> Current buffer position.
    integer, intent(inout) :: position
    !> Value to unpack.
    type(scavenge_t), intent(inout) :: val

#ifdef PMC_USE_MPI
    integer :: prev_position

    prev_position = position
    call pmc_mpi_unpack_real_array(buffer, position, val%time)
    call pmc_mpi_unpack_real_array(buffer, position, val%supersat)
    call pmc_mpi_unpack_real_array(buffer, position, val%rate_act)
    call pmc_mpi_unpack_real_array(buffer, position, val%rate_int)
    call pmc_mpi_unpack_real_array(buffer, position, val%rate_aq)
    call pmc_mpi_unpack_real_array(buffer, position, val%rate_gas)
    call assert(331245145, &
         position - prev_position <= pmc_mpi_pack_size_scavenge(val))
#endif

  end subroutine pmc_mpi_unpack_scavenge

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module pmc_scavenge
