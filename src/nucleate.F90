! Copyright (C) 2010-2015 Matthew West
! Licensed under the GNU General Public License version 2 or (at your
! option) any later version. See the file COPYING for details.

!> \file
!> The pmc_nucleate module.

!> Aerosol nucleation functions.
module pmc_nucleate

  use pmc_env_state
  use pmc_aero_state
  use pmc_aero_data
  use pmc_gas_data
  use pmc_gas_state
  use pmc_coag_kernel_brown

  !> Type code for unknown or invalid nucleation type.
  integer, parameter :: NUCLEATE_TYPE_INVALID   = 0
  !> Type code for H2SO4 to SO4 nucleation with quadratic rate.
  integer, parameter :: NUCLEATE_TYPE_SULF_ACID = 1
  !> Type code for kinetic H2SO4 nucleation with a given coefficient.
  integer, parameter :: NUCLEATE_TYPE_KINETIC   = 2

  !> Kinetic coefficient of the \c sulf_acid nucleation type (m^3 s^{-1}).
  real(kind=dp), parameter :: NUCLEATE_SULF_ACID_COEFF = 1d-18
  !> Diameter at which clusters form (m).
  real(kind=dp), parameter :: NUCLEATE_CLUSTER_DIAM = 1d-9

  !> Source name for nucleated particles.
  character(len=AERO_SOURCE_NAME_LEN), parameter :: NUCLEATE_SOURCE_NAME &
       = "nucleate"

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Do nucleation of the type given by the first argument.
  subroutine nucleate(nucleate_type, nucleate_source, nucleate_weight_class, &
       env_state, gas_data, aero_data, aero_state, gas_state, del_t, &
       allow_doubling, allow_halving, nucleate_coeff, nucleate_diam, &
       nucleate_growth_rate)

    !> Type of nucleation.
    integer, intent(in) :: nucleate_type
    !> Nucleate source number.
    integer, intent(in) :: nucleate_source
    !> Nucleate weight class.
    integer, intent(in) :: nucleate_weight_class
    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas state.
    type(gas_state_t), intent(inout) :: gas_state
    !> Time to perform nucleation for.
    real(kind=dp), intent(in) :: del_t
    !> Whether to allow doubling of the population.
    logical, intent(in) :: allow_doubling
    !> Whether to allow halving of the population.
    logical, intent(in) :: allow_halving
    !> Kinetic coefficient for the \c kinetic type (m^3 s^{-1}).
    real(kind=dp), intent(in), optional :: nucleate_coeff
    !> Diameter of new particles for the \c kinetic type (m).
    real(kind=dp), intent(in), optional :: nucleate_diam
    !> Growth rate of new particles for the \c kinetic type (m s^{-1}).
    real(kind=dp), intent(in), optional :: nucleate_growth_rate

    if (nucleate_type == NUCLEATE_TYPE_SULF_ACID) then
       call nucleate_sulf_acid(nucleate_source, nucleate_weight_class, &
            env_state, gas_data, aero_data, aero_state, gas_state, del_t, &
            allow_doubling, allow_halving, NUCLEATE_SULF_ACID_COEFF, &
            NUCLEATE_CLUSTER_DIAM, 0d0)
    elseif (nucleate_type == NUCLEATE_TYPE_KINETIC) then
       call assert_msg(377082935, present(nucleate_coeff) &
            .and. present(nucleate_diam) .and. present(nucleate_growth_rate), &
            "kinetic nucleation needs a coefficient, diameter and growth rate")
       call nucleate_sulf_acid(nucleate_source, nucleate_weight_class, &
            env_state, gas_data, aero_data, aero_state, gas_state, del_t, &
            allow_doubling, allow_halving, nucleate_coeff, nucleate_diam, &
            nucleate_growth_rate)
    else
       call die_msg(983831728, &
            "unknown nucleation type: " &
            // trim(integer_to_string(nucleate_type)))
    end if

  end subroutine nucleate

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Nucleate sulfuric acid into aerosol particles, using a power-law
  !> dependence, for time \c del_t.
  !!
  !! The modeled emission rate is \f$ J = K H^2 \f$, where \f$H\f$ is
  !! the concentration of \f$ \rm H_2SO_4 \f$ and \f$K\f$ is a
  !! constant coefficient.
  !!
  !! The reference is:
  !!
  !! C. Kuang, P. H. McMurry, A. V. McCormick, and F. L. Eisele
  !! (2008), Dependence of nucleation rates on sulfuric acid vapor
  !! concentration in diverse atmospheric locations,
  !! <i>J. Geophys. Res.</i>, 113, D10209, doi:<a
  !! href="http://dx.doi.org/10.1029/2007JD009253">10.1029/2007JD009253</a>.
  subroutine nucleate_sulf_acid(nucleate_source, nucleate_weight_class, &
       env_state, gas_data, aero_data, aero_state, gas_state, del_t, &
       allow_doubling, allow_halving, nucleate_coeff, nucleate_diam, &
       nucleate_growth_rate)

    !> Nucleate source number.
    integer, intent(in) :: nucleate_source
    !> Nucleate weight class.
    integer, intent(in) :: nucleate_weight_class
    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas state.
    type(gas_state_t), intent(inout) :: gas_state
    !> Time to perform nucleation for.
    real(kind=dp), intent(in) :: del_t
    !> Whether to allow doubling of the population.
    logical, intent(in) :: allow_doubling
    !> Whether to allow halving of the population.
    logical, intent(in) :: allow_halving
    !> Kinetic coefficient K in J = K [H2SO4]^2 (m^3 s^{-1}).
    real(kind=dp), intent(in) :: nucleate_coeff
    !> Diameter of new particles (m). Above the cluster diameter (1 nm),
    !> the rate is multiplied by the fraction of clusters that survive
    !> coagulation while growing to this diameter.
    real(kind=dp), intent(in) :: nucleate_diam
    !> Growth rate of the new particles (m s^{-1}), used for the
    !> survival fraction.
    real(kind=dp), intent(in) :: nucleate_growth_rate


    integer :: i_gas_h2so4, i_aero_so4, n_samp, i_samp, i_bin, i_group, n_group
    integer :: i_class, i_source
    real(kind=dp) :: sulf_acid_conc, nucleate_rate, n_samp_avg
    real(kind=dp) :: total_so4_vol, so4_vol, h2so4_removed_conc
    type(aero_particle_t) :: aero_particle

    ! look up the species numbers
    i_gas_h2so4 = gas_data_spec_by_name(gas_data, "H2SO4")
    call assert_msg(886839228, i_gas_h2so4 > 0, &
         "nucleate_sulf_acid requires H2SO4 as a gas species")
    i_aero_so4 = aero_data_spec_by_name(aero_data, "SO4")
    call assert_msg(551966998, i_aero_so4 > 0, &
         "nucleate_sulf_acid requires SO4 as an aerosol species")

    ! H2SO4 concentration in molecules / m^3
    sulf_acid_conc = env_state_ppb_to_conc(env_state, &
         gas_state%mix_rat(i_gas_h2so4))

    ! particle nucleation rate in (particles m^{-3} s^{-1})
    nucleate_rate = nucleate_coeff * sulf_acid_conc**2
    if ((nucleate_diam > NUCLEATE_CLUSTER_DIAM * (1d0 + 1d-6)) &
         .and. (nucleate_rate > 0d0)) then
       nucleate_rate = nucleate_rate * nucleate_survival(aero_data, &
            aero_state, env_state, i_aero_so4, nucleate_diam, &
            nucleate_growth_rate)
    end if

    ! weight class to nucleate into
    i_class = aero_state_weight_class_for_source(aero_state, nucleate_source)
    i_source = nucleate_source

    ! add particles to each weight group
    total_so4_vol = 0d0
    do i_group = 1,aero_weight_array_n_group(aero_state%awa)
       ! adjust weight if necessary
       n_samp_avg = nucleate_rate * del_t / aero_weight_num_conc_at_radius( &
            aero_state%awa%weight(i_group, i_class), diam2rad(nucleate_diam))
       call aero_state_prepare_weight_for_add(aero_state, aero_data, &
            i_group, i_class, n_samp_avg, allow_doubling, allow_halving)

       ! determine number of nucleated particles
       n_samp_avg = nucleate_rate * del_t / aero_weight_num_conc_at_radius( &
            aero_state%awa%weight(i_group, i_class), diam2rad(nucleate_diam))
       n_samp = rand_poisson(n_samp_avg)

       ! create the particles
       do i_samp = 1,n_samp
          so4_vol = aero_data_diam2vol(aero_data, nucleate_diam)
          total_so4_vol = total_so4_vol + so4_vol

          call aero_particle_zero(aero_particle, aero_data)
          call aero_particle_set_component(aero_particle, i_source, &
               env_state%elapsed_time)
          aero_particle%vol(i_aero_so4) = so4_vol
          aero_particle%n_primary_parts = 1
          call aero_particle_new_id(aero_particle)
          call aero_particle_set_weight(aero_particle, i_group, i_class)
          call aero_state_add_particle(aero_state, aero_particle, aero_data)
       end do
    end do

    ! remove gases that formed new particles
    h2so4_removed_conc = &
         total_so4_vol &                        ! volume of SO4
         * aero_weight_array_num_conc_at_radius(aero_state%awa, i_class, &
         diam2rad(nucleate_diam)) &             ! volume conc of SO4
         * aero_data%density(i_aero_so4) &      ! mass conc of SO4
         / aero_data%molec_weight(i_aero_so4) & ! mole conc of SO4
         * const%avagadro                       ! molecule conc of SO4
    gas_state%mix_rat(i_gas_h2so4) = gas_state%mix_rat(i_gas_h2so4) &
         - env_state_conc_to_ppb(env_state, h2so4_removed_conc)
    if (gas_state%mix_rat(i_gas_h2so4) < 0d0) then
       gas_state%mix_rat(i_gas_h2so4) = 0d0
    end if

  end subroutine nucleate_sulf_acid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Fraction of clusters formed at 1 nm that survive coagulation with
  !> the existing particles while growing to the diameter \c diam, from
  !> Lehtinen et al. (2007, J. Aerosol Sci. 38, 988-994):
  !>
  !>   J(d) / J(d_1) = exp(-gamma d_1 CoagS(d_1) / GR),
  !>   gamma = ((d / d_1)^(m + 1) - 1) / (m + 1),
  !>   m = log(CoagS(d) / CoagS(d_1)) / log(d / d_1),
  !>
  !> where CoagS(d) is the coagulation sink of a particle of diameter d
  !> onto the current population (Brownian kernel) and GR the growth rate.
  real(kind=dp) function nucleate_survival(aero_data, aero_state, &
       env_state, i_aero_so4, diam, growth_rate)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(in) :: aero_state
    !> Environment state.
    type(env_state_t), intent(in) :: env_state
    !> Index of SO4 in the aerosol species.
    integer, intent(in) :: i_aero_so4
    !> Diameter of new particles (m).
    real(kind=dp), intent(in) :: diam
    !> Growth rate (m s^{-1}).
    real(kind=dp), intent(in) :: growth_rate

    real(kind=dp) :: coag_sink_1, coag_sink_x, k1, kx, num_conc, vol_1, vol_x
    real(kind=dp) :: vol_j, den_j, m, gamma, ratio
    integer :: i_part

    call assert_msg(253360017, growth_rate > 0d0, &
         "nucleation growth rate must be positive")
    vol_1 = aero_data_diam2vol(aero_data, NUCLEATE_CLUSTER_DIAM)
    vol_x = aero_data_diam2vol(aero_data, diam)
    coag_sink_1 = 0d0
    coag_sink_x = 0d0
    do i_part = 1,aero_state_n_part(aero_state)
       vol_j = aero_particle_volume(aero_state%apa%particle(i_part))
       den_j = aero_particle_density(aero_state%apa%particle(i_part), &
            aero_data)
       num_conc = aero_weight_array_num_conc(aero_state%awa, &
            aero_state%apa%particle(i_part), aero_data)
       call kernel_brown_helper(vol_1, aero_data%density(i_aero_so4), &
            vol_j, den_j, aero_data, env_state%temp, env_state%pressure, k1)
       call kernel_brown_helper(vol_x, aero_data%density(i_aero_so4), &
            vol_j, den_j, aero_data, env_state%temp, env_state%pressure, kx)
       coag_sink_1 = coag_sink_1 + k1 * num_conc
       coag_sink_x = coag_sink_x + kx * num_conc
    end do
    if ((coag_sink_1 <= 0d0) .or. (coag_sink_x <= 0d0)) then
       nucleate_survival = 1d0
       return
    end if
    ratio = diam / NUCLEATE_CLUSTER_DIAM
    m = log(coag_sink_x / coag_sink_1) / log(ratio)
    if (abs(m + 1d0) < 1d-8) then
       gamma = log(ratio)
    else
       gamma = (ratio**(m + 1d0) - 1d0) / (m + 1d0)
    end if
    nucleate_survival = exp(-gamma * NUCLEATE_CLUSTER_DIAM * coag_sink_1 &
         / growth_rate)

  end function nucleate_survival

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine spec_file_read_nucleate_type(file, aero_data, nucleate_type, &
       nucleate_source, nucleate_weight_class, nucleate_coeff, &
       nucleate_diam, nucleate_growth_rate)

    !> Spec file.
    type(spec_file_t), intent(inout) :: file
    !> Aerosol data.
    type(aero_data_t), intent(inout) :: aero_data
    !> Nucleate type.
    integer, intent(out) :: nucleate_type
    !> Nucleate source number.
    integer, intent(out) :: nucleate_source
    !> Nucleate weight class.
    integer, intent(out) :: nucleate_weight_class
    !> Kinetic nucleation coefficient (m^3 s^{-1}).
    real(kind=dp), intent(out) :: nucleate_coeff
    !> Diameter of new particles (m).
    real(kind=dp), intent(out) :: nucleate_diam
    !> Growth rate of new particles (m s^{-1}).
    real(kind=dp), intent(out) :: nucleate_growth_rate

    character(len=SPEC_LINE_MAX_VAR_LEN) :: nucleate_type_name

    !> \page input_format_nucleate Input File Format: Nucleation Parameterization
    !!
    !! The nucleation parameterization is specified by the parameter:
    !!   - \b nucleate (string): the type of nucleation
    !!     parameterization --- must be one of: "none" for no
    !!     nucleation; "sulf_acid" for the nucleate_sulf_acid()
    !!     parameterization, J = K [H2SO4]^2 with K = 10^{-18} m^3 s^{-1};
    !!     or "kinetic" for the same parameterization with K given by:
    !!     - \b nucleate_coeff (real, unit m^3 s^{-1}): the kinetic
    !!       coefficient K (observed values span about 10^{-20} to
    !!       10^{-17} m^3 s^{-1}, Kuang et al., 2008)
    !!     - \b nucleate_diam (real, unit m): the diameter of new
    !!       particles, at least 1 nm. Above 1 nm, the rate of clusters
    !!       formed at 1 nm is multiplied by the fraction that survive
    !!       coagulation while growing to this diameter (Lehtinen et al.,
    !!       2007), so that the smallest particles need not be tracked
    !!     - \b nucleate_growth_rate (real, unit m s^{-1}): the growth rate
    !!       of the new particles used for the survival fraction (observed
    !!       values are about 1 to 20 nm/h, Kulmala et al., 2004)
    !!
    !! See also:
    !!   - \ref spec_file_format --- the input file text format

    call spec_file_read_string(file, 'nucleate', nucleate_type_name)
    nucleate_coeff = NUCLEATE_SULF_ACID_COEFF
    nucleate_diam = NUCLEATE_CLUSTER_DIAM
    nucleate_growth_rate = 0d0
    if ((nucleate_type_name == 'sulf_acid') &
         .or. (nucleate_type_name == 'kinetic')) then
       if (nucleate_type_name == 'sulf_acid') then
          nucleate_type = NUCLEATE_TYPE_SULF_ACID
       else
          nucleate_type = NUCLEATE_TYPE_KINETIC
          call spec_file_read_real(file, 'nucleate_coeff', nucleate_coeff)
          call assert_msg(902515866, nucleate_coeff >= 0d0, &
               "nucleate_coeff must be non-negative")
          call spec_file_read_real(file, 'nucleate_diam', nucleate_diam)
          call assert_msg(611236574, &
               nucleate_diam >= NUCLEATE_CLUSTER_DIAM * (1d0 - 1d-6), &
               "nucleate_diam must be at least 1 nm")
          call spec_file_read_real(file, 'nucleate_growth_rate', &
               nucleate_growth_rate)
          call assert_msg(198402762, nucleate_growth_rate > 0d0, &
               "nucleate_growth_rate must be positive")
       end if
       nucleate_source = aero_data_source_by_name(aero_data, &
            NUCLEATE_SOURCE_NAME)
       nucleate_weight_class = aero_data_weight_class_by_name(aero_data, &
            NUCLEATE_SOURCE_NAME)
    else
       call spec_file_die_msg(707263678, file, "unknown nucleate type: " &
            // trim(nucleate_type_name))
    end if

  end subroutine spec_file_read_nucleate_type

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module pmc_nucleate
