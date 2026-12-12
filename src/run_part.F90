! Copyright (C) 2005-2017 Nicole Riemer and Matthew West
! Licensed under the GNU General Public License version 2 or (at your
! option) any later version. See the file COPYING for details.

!> \file
!> The pmc_run_part module.

!> Monte Carlo simulation.
module pmc_run_part

  use pmc_constants
  use pmc_util
  use pmc_aero_state
  use pmc_scenario
  use pmc_env_state
  use pmc_aero_data
  use pmc_gas_data
  use pmc_gas_state
  use pmc_output
  use pmc_mosaic
  use pmc_coagulation
  use pmc_coagulation_dist
  use pmc_coag_kernel
  use pmc_nucleate
  use pmc_scavenge
  use pmc_ice_nucleation
  use pmc_mpi
  use pmc_camp_interface
  use pmc_photolysis
  use pmc_tchem_interface
#ifdef PMC_USE_CAMP
  use camp_camp_core
  use camp_camp_state
  use camp_env_state, only: camp_env_state_t => env_state_t
#endif
#ifdef PMC_USE_SUNDIALS
  use pmc_condense
#endif
#ifdef PMC_USE_MPI
  use mpi
#endif

  !> Type code for undefined or invalid parallel coagulation method.
  integer, parameter :: PARALLEL_COAG_TYPE_INVALID = 0
  !> Type code for local parallel coagulation.
  integer, parameter :: PARALLEL_COAG_TYPE_LOCAL   = 1
  !> Type code for distributed parallel coagulation.
  integer, parameter :: PARALLEL_COAG_TYPE_DIST    = 2

  !> Options controlling the execution of run_part().
  type run_part_opt_t
     !> Final time (s).
     real(kind=dp) :: t_max
     !> Output interval (0 disables) (s).
     real(kind=dp) :: t_output
     !> Progress interval (0 disables) (s).
     real(kind=dp) :: t_progress
     !> Timestep for coagulation.
     real(kind=dp) :: del_t
     !> Prefix for output files.
     character(len=300) :: output_prefix
     !> Type of coagulation kernel.
     integer :: coag_kernel_type
     !> Type of nucleation.
     integer :: nucleate_type
     !> Source of nucleation.
     integer :: nucleate_source
     !> Weight class of nucleation.
     integer :: nucleate_weight_class
     !> Kinetic nucleation coefficient (m^3 s^{-1}).
     real(kind=dp) :: nucleate_coeff = 0d0
     !> Diameter of nucleated particles (m).
     real(kind=dp) :: nucleate_diam = 1d-9
     !> Growth rate of nucleated particles (m s^{-1}).
     real(kind=dp) :: nucleate_growth_rate = 0d0
     !> Whether to do coagulation.
     logical :: do_coagulation
     !> Whether to do nucleation.
     logical :: do_nucleation
     !> Whether to do freezing.
     logical :: do_immersion_freezing
     !> Whether to do wet scavenging and aqueous sulfate production.
     logical :: do_scavenging = .false.
     !> Scavenging profile.
     type(scavenge_t) :: scavenge
     !> The immersion freezing scheme options.
     integer :: immersion_freezing_scheme_type
     !> Slope parameter for the INAS parameterization (singular scheme only).
     real(kind=dp) :: INAS_a
     !> Intercept parameter for the INAS parameterization (singular scheme only).
     real(kind=dp) :: INAS_b
     !> The freezing rate parameter for "const" scheme.
     real(kind=dp) :: freezing_rate
     !> Whether to use the naive algorithm for time-dependent scheme.
     !> (If false, use the binned tau-leaping algorithm.)
     logical :: do_freezing_naive
     !> Allow doubling if needed.
     logical :: allow_doubling
     !> Allow halving if needed.
     logical :: allow_halving
     !> Whether to do condensation.
     logical :: do_condensation
     !> Whether to do MOSAIC.
     logical :: do_mosaic
     !> Whether to compute optical properties.
     logical :: do_optical
     !> Whether to have explicitly selected weighting.
     logical :: do_select_weighting
     !> Type of particle weighting scheme.
     integer :: weighting_type
     !> Weighting exponent for power weighting scheme.
     real(kind=dp) :: weighting_exponent
     !> Repeat number of run.
     integer :: i_repeat
     !> Total number of repeats.
     integer :: n_repeat
     !> Wall clock time of start.
     real(kind=dp) :: t_wall_start
     !> Whether to record particle removal information.
     logical :: record_removals
     !> Whether to run in parallel.
     logical :: do_parallel
     !> Parallel output type.
     integer :: output_type
     !> Mixing timescale between processes (s).
     real(kind=dp) :: mix_timescale
     !> Whether to average gases each timestep.
     logical :: gas_average
     !> Whether to average environment each timestep.
     logical :: env_average
     !> Parallel coagulation method type.
     integer :: parallel_coag_type
     !> Whether to run CAMP.
     logical :: do_camp_chem
     !> Whether to run TChem.
     logical :: do_tchem
     !> UUID for this simulation.
     character(len=PMC_UUID_LEN) :: uuid
  end type run_part_opt_t

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Do a particle-resolved Monte Carlo simulation.
#ifdef PMC_USE_CAMP
  subroutine run_part(scenario, env_state, aero_data, aero_state, gas_data, &
       gas_state, run_part_opt, camp_core, photolysis)
#else
  subroutine run_part(scenario, env_state, aero_data, aero_state, gas_data, &
       gas_state, run_part_opt)
#endif

    !> Environment state.
    type(scenario_t), intent(in) :: scenario
    !> Environment state.
    type(env_state_t), intent(inout) :: env_state
    !> Aerosol data.
    type(aero_data_t), intent(inout) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas data.
    type(gas_data_t), intent(in) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(inout) :: gas_state
    !> Monte Carlo options.
    type(run_part_opt_t), intent(in) :: run_part_opt
#ifdef PMC_USE_CAMP
    !> CAMP chemistry core
    type(camp_core_t), pointer, intent(inout), optional :: camp_core
    !> Photolysis calculator
    type(photolysis_t), pointer, intent(inout), optional :: photolysis
#endif

    real(kind=dp) :: time, pre_time, pre_del_t, prop_done
    real(kind=dp) :: last_output_time, last_progress_time
    integer :: rank, n_proc, pre_index, ncid
    integer :: pre_i_repeat
    integer :: n_samp, n_coag, n_emit, n_dil_in, n_dil_out, n_nuc
    integer :: progress_n_samp, progress_n_coag
    integer :: progress_n_emit, progress_n_dil_in, progress_n_dil_out
    integer :: progress_n_nuc, n_part_before
    integer :: global_n_part, global_n_samp, global_n_coag
    integer :: global_n_emit, global_n_dil_in, global_n_dil_out
    integer :: global_n_nuc
    logical :: do_output, do_state, do_state_netcdf, do_progress, did_coag
    real(kind=dp) :: t_start, t_wall_now, t_wall_elapsed, t_wall_remain
    type(env_state_t) :: old_env_state
    integer :: n_time, i_time, pre_i_time
    integer :: i_state, i_state_netcdf, i_output
    integer :: i_cur, i_next

    rank = pmc_mpi_rank()
    n_proc = pmc_mpi_size()

    i_time = 0
    i_output = 1
    i_state = 1
    i_state_netcdf = 1
    time = 0d0
    progress_n_samp = 0
    progress_n_coag = 0
    progress_n_emit = 0
    progress_n_dil_in = 0
    progress_n_dil_out = 0
    progress_n_nuc = 0

    call check_time_multiple("t_max", run_part_opt%t_max, &
         "del_t", run_part_opt%del_t)
    call check_time_multiple("t_output", run_part_opt%t_output, &
         "del_t", run_part_opt%del_t)
    call check_time_multiple("t_progress", run_part_opt%t_progress, &
         "del_t", run_part_opt%del_t)

    if (run_part_opt%do_mosaic) then
       call mosaic_init(env_state, aero_data, run_part_opt%del_t, &
            run_part_opt%do_optical)
       if (run_part_opt%do_optical) then
          call mosaic_aero_optical_init(env_state, aero_data, &
            aero_state, gas_data, gas_state)
          call mosaic_optical_wavelengths(aero_data)
       end if
    end if

    if (run_part_opt%t_output > 0d0) then
       call output_state(run_part_opt%output_prefix, &
            run_part_opt%output_type, aero_data, aero_state, gas_data, &
            gas_state, env_state, i_state, time, run_part_opt%del_t, &
            run_part_opt%i_repeat, run_part_opt%record_removals, &
            run_part_opt%do_optical, run_part_opt%uuid)
       call aero_info_array_zero(aero_state%aero_info_array)
    end if

    call aero_state_rebalance(aero_state, aero_data, &
         run_part_opt%allow_doubling, &
         run_part_opt%allow_halving, initial_state_warning=.true.)

    t_start = env_state%elapsed_time
    last_output_time = time
    last_progress_time = time
    n_time = nint(run_part_opt%t_max / run_part_opt%del_t)

    global_n_part = aero_state_total_particles_all_procs(aero_state)
    if (rank == 0) then
       ! progress only printed from root process
       if (run_part_opt%i_repeat == 1) then
          t_wall_elapsed = 0d0
          t_wall_remain = 0d0
       else
          t_wall_now = system_clock_time()
          prop_done = real(run_part_opt%i_repeat - 1, kind=dp) &
               / real(run_part_opt%n_repeat, kind=dp)
          t_wall_elapsed = t_wall_now - run_part_opt%t_wall_start
          t_wall_remain = (1d0 - prop_done) / prop_done &
               * t_wall_elapsed
       end if
       call print_part_progress(run_part_opt%i_repeat, time, &
            global_n_part, 0, 0, 0, 0, 0, t_wall_elapsed, t_wall_remain)
    end if

    i_cur = 1
    i_next = n_time
    call run_part_timeblock(scenario, env_state, aero_data, aero_state, &
         gas_data, gas_state, run_part_opt, &
#ifdef PMC_USE_CAMP
         camp_core, photolysis, &
#endif
         i_cur, i_next, t_start, last_output_time, last_progress_time, &
         i_output, progress_n_samp, progress_n_coag, progress_n_emit, &
         progress_n_dil_in, progress_n_dil_out, progress_n_nuc)

    if (run_part_opt%do_mosaic) then
       call mosaic_cleanup()
    end if

  end subroutine run_part

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Print the current simulation progress to the screen.
  subroutine print_part_progress(i_repeat, t_sim_elapsed, n_part, n_coag, &
       n_emit, n_dil_in, n_dil_out, n_nuc, t_wall_elapsed, t_wall_remain)

    !> Repeat number of simulation.
    integer, intent(in) :: i_repeat
    !> Elapsed simulation time (s).
    real(kind=dp), intent(in) :: t_sim_elapsed
    !> Number of particles.
    integer, intent(in) :: n_part
    !> Number of coagulated particles since last progress printing.
    integer, intent(in) :: n_coag
    !> Number of emitted particles since last progress printing.
    integer, intent(in) :: n_emit
    !> Number of diluted-in particles since last progress printing.
    integer, intent(in) :: n_dil_in
    !> Number of diluted-out particles since last progress printing.
    integer, intent(in) :: n_dil_out
    !> Number of nucleated particles since last progress printing.
    integer, intent(in) :: n_nuc
    !> Elapsed wall time (s).
    real(kind=dp), intent(in) :: t_wall_elapsed
    !> Estimated remaining wall time (s).
    real(kind=dp), intent(in) :: t_wall_remain

    write(*,'(a6,a1,a6,a1,a7,a1,a7,a1,a7,a1,a8,a1,a9,a1,a7,a1,a6,a1,a6)') &
         "repeat", " ", "t_sim", " ", "n_part", " ", "n_coag", " ", &
         "n_emit", " ", "n_dil_in", " ", "n_dil_out", " ", "n_nuc", " ", &
         "t_wall", " ", "t_rem"
    write(*,'(a6,a1,a6,a1,a7,a1,a7,a1,a7,a1,a8,a1,a9,a1,a7,a1,a6,a1,a6)') &
         trim(integer_to_string_max_len(i_repeat, 6)), " ", &
         trim(time_to_string_max_len(t_sim_elapsed, 6)), " ", &
         trim(integer_to_string_max_len(n_part, 7)), " ", &
         trim(integer_to_string_max_len(n_coag, 7)), " ", &
         trim(integer_to_string_max_len(n_emit, 7)), " ", &
         trim(integer_to_string_max_len(n_dil_in, 7)), " ", &
         trim(integer_to_string_max_len(n_dil_out, 7)), " ", &
         trim(integer_to_string_max_len(n_nuc, 7)), " ", &
         trim(time_to_string_max_len(t_wall_elapsed, 6)), " ", &
         trim(time_to_string_max_len(t_wall_remain, 6))

  end subroutine print_part_progress

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Determines the number of bytes required to pack the given value.
  integer function pmc_mpi_pack_size_run_part_opt(val)

    !> Value to pack.
    type(run_part_opt_t), intent(in) :: val

    pmc_mpi_pack_size_run_part_opt = &
         pmc_mpi_pack_size_real(val%t_max) &
         + pmc_mpi_pack_size_real(val%t_output) &
         + pmc_mpi_pack_size_real(val%t_progress) &
         + pmc_mpi_pack_size_real(val%del_t) &
         + pmc_mpi_pack_size_string(val%output_prefix) &
         + pmc_mpi_pack_size_integer(val%coag_kernel_type) &
         + pmc_mpi_pack_size_integer(val%nucleate_type) &
         + pmc_mpi_pack_size_integer(val%nucleate_source) &
         + pmc_mpi_pack_size_integer(val%nucleate_weight_class) &
         + pmc_mpi_pack_size_real(val%nucleate_coeff) &
         + pmc_mpi_pack_size_real(val%nucleate_diam) &
         + pmc_mpi_pack_size_real(val%nucleate_growth_rate) &
         + pmc_mpi_pack_size_logical(val%do_coagulation) &
         + pmc_mpi_pack_size_logical(val%do_nucleation) &
         + pmc_mpi_pack_size_logical(val%do_immersion_freezing) &
         + pmc_mpi_pack_size_logical(val%do_scavenging) &
         + pmc_mpi_pack_size_scavenge(val%scavenge) &
         + pmc_mpi_pack_size_integer(val%immersion_freezing_scheme_type) &
         + pmc_mpi_pack_size_real(val%INAS_a) &
         + pmc_mpi_pack_size_real(val%INAS_b) &
         + pmc_mpi_pack_size_real(val%freezing_rate) &
         + pmc_mpi_pack_size_logical(val%do_freezing_naive) &
         + pmc_mpi_pack_size_logical(val%allow_doubling) &
         + pmc_mpi_pack_size_logical(val%allow_halving) &
         + pmc_mpi_pack_size_logical(val%do_condensation) &
         + pmc_mpi_pack_size_logical(val%do_mosaic) &
         + pmc_mpi_pack_size_logical(val%do_optical) &
         + pmc_mpi_pack_size_logical(val%do_select_weighting) &
         + pmc_mpi_pack_size_integer(val%weighting_type) &
         + pmc_mpi_pack_size_real(val%weighting_exponent) &
         + pmc_mpi_pack_size_integer(val%i_repeat) &
         + pmc_mpi_pack_size_integer(val%n_repeat) &
         + pmc_mpi_pack_size_real(val%t_wall_start) &
         + pmc_mpi_pack_size_logical(val%record_removals) &
         + pmc_mpi_pack_size_logical(val%do_parallel) &
         + pmc_mpi_pack_size_integer(val%output_type) &
         + pmc_mpi_pack_size_real(val%mix_timescale) &
         + pmc_mpi_pack_size_logical(val%gas_average) &
         + pmc_mpi_pack_size_logical(val%env_average) &
         + pmc_mpi_pack_size_integer(val%parallel_coag_type) &
         + pmc_mpi_pack_size_logical(val%do_camp_chem) &
         + pmc_mpi_pack_size_logical(val%do_tchem) &
         + pmc_mpi_pack_size_string(val%uuid)

  end function pmc_mpi_pack_size_run_part_opt

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Packs the given value into the buffer, advancing position.
  subroutine pmc_mpi_pack_run_part_opt(buffer, position, val)

    !> Memory buffer.
    character, intent(inout) :: buffer(:)
    !> Current buffer position.
    integer, intent(inout) :: position
    !> Value to pack.
    type(run_part_opt_t), intent(in) :: val

#ifdef PMC_USE_MPI
    integer :: prev_position

    prev_position = position
    call pmc_mpi_pack_real(buffer, position, val%t_max)
    call pmc_mpi_pack_real(buffer, position, val%t_output)
    call pmc_mpi_pack_real(buffer, position, val%t_progress)
    call pmc_mpi_pack_real(buffer, position, val%del_t)
    call pmc_mpi_pack_string(buffer, position, val%output_prefix)
    call pmc_mpi_pack_integer(buffer, position, val%coag_kernel_type)
    call pmc_mpi_pack_integer(buffer, position, val%nucleate_type)
    call pmc_mpi_pack_integer(buffer, position, val%nucleate_source)
    call pmc_mpi_pack_integer(buffer, position, val%nucleate_weight_class)
    call pmc_mpi_pack_real(buffer, position, val%nucleate_coeff)
    call pmc_mpi_pack_real(buffer, position, val%nucleate_diam)
    call pmc_mpi_pack_real(buffer, position, val%nucleate_growth_rate)
    call pmc_mpi_pack_logical(buffer, position, val%do_coagulation)
    call pmc_mpi_pack_logical(buffer, position, val%do_nucleation)
    call pmc_mpi_pack_logical(buffer, position, val%do_immersion_freezing)
    call pmc_mpi_pack_logical(buffer, position, val%do_scavenging)
    call pmc_mpi_pack_scavenge(buffer, position, val%scavenge)
    call pmc_mpi_pack_integer(buffer, position, &
            val%immersion_freezing_scheme_type)

    call pmc_mpi_pack_real(buffer, position, val%INAS_a)
    call pmc_mpi_pack_real(buffer, position, val%INAS_b)
    call pmc_mpi_pack_real(buffer, position, val%freezing_rate)
    call pmc_mpi_pack_logical(buffer, position, val%do_freezing_naive)
    call pmc_mpi_pack_logical(buffer, position, val%allow_doubling)
    call pmc_mpi_pack_logical(buffer, position, val%allow_halving)
    call pmc_mpi_pack_logical(buffer, position, val%do_condensation)
    call pmc_mpi_pack_logical(buffer, position, val%do_mosaic)
    call pmc_mpi_pack_logical(buffer, position, val%do_optical)
    call pmc_mpi_pack_logical(buffer, position, val%do_select_weighting)
    call pmc_mpi_pack_integer(buffer, position, val%weighting_type)
    call pmc_mpi_pack_real(buffer, position, val%weighting_exponent)
    call pmc_mpi_pack_integer(buffer, position, val%i_repeat)
    call pmc_mpi_pack_integer(buffer, position, val%n_repeat)
    call pmc_mpi_pack_real(buffer, position, val%t_wall_start)
    call pmc_mpi_pack_logical(buffer, position, val%record_removals)
    call pmc_mpi_pack_logical(buffer, position, val%do_parallel)
    call pmc_mpi_pack_integer(buffer, position, val%output_type)
    call pmc_mpi_pack_real(buffer, position, val%mix_timescale)
    call pmc_mpi_pack_logical(buffer, position, val%gas_average)
    call pmc_mpi_pack_logical(buffer, position, val%env_average)
    call pmc_mpi_pack_integer(buffer, position, val%parallel_coag_type)
    call pmc_mpi_pack_logical(buffer, position, val%do_camp_chem)
    call pmc_mpi_pack_logical(buffer, position, val%do_tchem)
    call pmc_mpi_pack_string(buffer, position, val%uuid)
    call assert(946070052, &
         position - prev_position <= pmc_mpi_pack_size_run_part_opt(val))
#endif

  end subroutine pmc_mpi_pack_run_part_opt

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Unpacks the given value from the buffer, advancing position.
  subroutine pmc_mpi_unpack_run_part_opt(buffer, position, val)

    !> Memory buffer.
    character, intent(inout) :: buffer(:)
    !> Current buffer position.
    integer, intent(inout) :: position
    !> Value to pack.
    type(run_part_opt_t), intent(inout) :: val

#ifdef PMC_USE_MPI
    integer :: prev_position

    prev_position = position
    call pmc_mpi_unpack_real(buffer, position, val%t_max)
    call pmc_mpi_unpack_real(buffer, position, val%t_output)
    call pmc_mpi_unpack_real(buffer, position, val%t_progress)
    call pmc_mpi_unpack_real(buffer, position, val%del_t)
    call pmc_mpi_unpack_string(buffer, position, val%output_prefix)
    call pmc_mpi_unpack_integer(buffer, position, val%coag_kernel_type)
    call pmc_mpi_unpack_integer(buffer, position, val%nucleate_type)
    call pmc_mpi_unpack_integer(buffer, position, val%nucleate_source)
    call pmc_mpi_unpack_integer(buffer, position, val%nucleate_weight_class)
    call pmc_mpi_unpack_real(buffer, position, val%nucleate_coeff)
    call pmc_mpi_unpack_real(buffer, position, val%nucleate_diam)
    call pmc_mpi_unpack_real(buffer, position, val%nucleate_growth_rate)
    call pmc_mpi_unpack_logical(buffer, position, val%do_coagulation)
    call pmc_mpi_unpack_logical(buffer, position, val%do_nucleation)
    call pmc_mpi_unpack_logical(buffer, position, val%do_immersion_freezing)
    call pmc_mpi_unpack_logical(buffer, position, val%do_scavenging)
    call pmc_mpi_unpack_scavenge(buffer, position, val%scavenge)
    call pmc_mpi_unpack_integer(buffer, position, val%immersion_freezing_scheme_type)
    call pmc_mpi_unpack_real(buffer, position, val%INAS_a)
    call pmc_mpi_unpack_real(buffer, position, val%INAS_b)
    call pmc_mpi_unpack_real(buffer, position, val%freezing_rate)
    call pmc_mpi_unpack_logical(buffer, position, val%do_freezing_naive)
    call pmc_mpi_unpack_logical(buffer, position, val%allow_doubling)
    call pmc_mpi_unpack_logical(buffer, position, val%allow_halving)
    call pmc_mpi_unpack_logical(buffer, position, val%do_condensation)
    call pmc_mpi_unpack_logical(buffer, position, val%do_mosaic)
    call pmc_mpi_unpack_logical(buffer, position, val%do_optical)
    call pmc_mpi_unpack_logical(buffer, position, val%do_select_weighting)
    call pmc_mpi_unpack_integer(buffer, position, val%weighting_type)
    call pmc_mpi_unpack_real(buffer, position, val%weighting_exponent)
    call pmc_mpi_unpack_integer(buffer, position, val%i_repeat)
    call pmc_mpi_unpack_integer(buffer, position, val%n_repeat)
    call pmc_mpi_unpack_real(buffer, position, val%t_wall_start)
    call pmc_mpi_unpack_logical(buffer, position, val%record_removals)
    call pmc_mpi_unpack_logical(buffer, position, val%do_parallel)
    call pmc_mpi_unpack_integer(buffer, position, val%output_type)
    call pmc_mpi_unpack_real(buffer, position, val%mix_timescale)
    call pmc_mpi_unpack_logical(buffer, position, val%gas_average)
    call pmc_mpi_unpack_logical(buffer, position, val%env_average)
    call pmc_mpi_unpack_integer(buffer, position, val%parallel_coag_type)
    call pmc_mpi_unpack_logical(buffer, position, val%do_camp_chem)
    call pmc_mpi_unpack_logical(buffer, position, val%do_tchem)
    call pmc_mpi_unpack_string(buffer, position, val%uuid)
    call assert(480118362, &
         position - prev_position <= pmc_mpi_pack_size_run_part_opt(val))
#endif

  end subroutine pmc_mpi_unpack_run_part_opt

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Read the specification for a run_part simulation from a spec file.
  subroutine spec_file_read_run_part(file, run_part_opt, aero_data, &
       aero_state_init, gas_data, gas_state_init, env_state_init, &
       aero_dist_init, scenario, &
#ifdef PMC_USE_CAMP
       camp_core, photolysis, aero_state, &
#endif
       n_part, rand_init, do_init_equilibrate, do_restart)

    !> Spec file.
    type(spec_file_t), intent(inout) :: file
    !> Monte Carlo options.
    type(run_part_opt_t), intent(inout) :: run_part_opt
    !> Aerosol data.
    type(aero_data_t), intent(inout) :: aero_data
    !> Initial aerosol state.
    type(aero_state_t), intent(inout) :: aero_state_init
    !> Gas data.
    type(gas_data_t), intent(inout) :: gas_data
    !> Initial gas state.
    type(gas_state_t), intent(inout) :: gas_state_init
    !> Initial environmental state.
    type(env_state_t), intent(inout) :: env_state_init
    !> Initial aerosol distribution.
    type(aero_dist_t), intent(inout) :: aero_dist_init
    !> Scenario data.
    type(scenario_t), intent(inout) :: scenario
#ifdef PMC_USE_CAMP
    !> CAMP core.
    type(camp_core_t), pointer :: camp_core
    !> Photolysis calculator.
    type(photolysis_t), pointer :: photolysis
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
#endif
    !> Ideal number of computational particles.
    real(kind=dp), intent(inout) :: n_part
    !> Random number generator seed.
    integer, intent(out) :: rand_init
    !> Whether to equilibrate.
    logical, intent(out) :: do_init_equilibrate
    !> Whether simulation is a restart.
    logical, intent(out) :: do_restart

    integer :: i_repeat, i_group
    logical :: read_aero_weight_classes
    character(len=PMC_MAX_FILENAME_LEN) :: restart_filename
    integer :: dummy_index, dummy_i_repeat
    real(kind=dp) :: dummy_time, dummy_del_t
    type(spec_line_t) :: line
    logical :: eof
    character(len=PMC_MAX_FILENAME_LEN) :: sub_filename
    type(spec_file_t) :: sub_file
    character(len=PMC_MAX_FILENAME_LEN) :: camp_config_filename, &
         tchem_gas_filename, tchem_aero_filename, tchem_numerics_filename
    integer :: n_grid_cells

    call spec_file_read_string(file, 'output_prefix', &
         run_part_opt%output_prefix)
    call spec_file_read_integer(file, 'n_repeat', run_part_opt%n_repeat)
    call spec_file_read_real(file, 'n_part', n_part)
    call spec_file_read_logical(file, 'restart', do_restart)
    if (do_restart) then
       call spec_file_read_string(file, 'restart_file', restart_filename)
       ! the weighting comes from the restart state, and the distributions
       ! in the input files do not name weight classes
       read_aero_weight_classes = .false.
    end if

    if (.not. do_restart) then
       call spec_file_read_logical(file, 'do_select_weighting', &
            run_part_opt%do_select_weighting)
       read_aero_weight_classes = .false.
       if (run_part_opt%do_select_weighting) then
          call spec_file_read_aero_state_weighting_type(file, &
               run_part_opt%weighting_type, run_part_opt%weighting_exponent)
          if (run_part_opt%weighting_type &
               >= AERO_STATE_WEIGHT_FLAT_SPECIFIED)then
             read_aero_weight_classes = .true.
          end if
       else
          run_part_opt%weighting_type = AERO_STATE_WEIGHT_NUMMASS_SOURCE
          run_part_opt%weighting_exponent = 0.0d0
       end if
    end if

    call spec_file_read_real(file, 't_max', run_part_opt%t_max)
    call spec_file_read_real(file, 'del_t', run_part_opt%del_t)
    call spec_file_read_real(file, 't_output', run_part_opt%t_output)
    call spec_file_read_real(file, 't_progress', run_part_opt%t_progress)

    call spec_file_read_logical(file, 'do_camp_chem', run_part_opt%do_camp_chem)
    if (run_part_opt%do_camp_chem) then
#ifdef PMC_USE_CAMP
       call spec_file_read_string(file, 'camp_config', camp_config_filename)
       camp_core => camp_core_t(camp_config_filename)
       call camp_core%initialize()
       photolysis => photolysis_t(camp_core)
#else
       call spec_file_die_msg(648994111, file, &
            'cannot do camp chem, CAMP support not compiled in')
#endif
    end if

    call spec_file_read_logical(file, 'do_tchem', run_part_opt%do_tchem)
    if (run_part_opt%do_tchem) then
#ifdef PMC_USE_TCHEM
       call spec_file_read_string(file, 'tchem_gas_config', &
            tchem_gas_filename)
       call spec_file_read_string(file, 'tchem_aero_config', &
            tchem_aero_filename)
       call spec_file_read_string(file, 'tchem_numerics_config', &
            tchem_numerics_filename)
#endif
    end if

    if (run_part_opt%do_tchem) then
#ifdef PMC_USE_TCHEM
       n_grid_cells = 1
       call pmc_tchem_initialize(tchem_gas_filename, tchem_aero_filename, &
            tchem_numerics_filename, gas_data, aero_data, n_grid_cells)
#endif
    end if

    if (do_restart) then
       call input_state(restart_filename, dummy_index, dummy_time, &
            dummy_del_t, dummy_i_repeat, run_part_opt%uuid, aero_data, &
            aero_state_init, gas_data, gas_state_init, env_state_init)
    end if

    if (.not. do_restart) then
       env_state_init%elapsed_time = 0d0

       if (.not. (run_part_opt%do_camp_chem .or. run_part_opt%do_tchem)) then
          call spec_file_read_string(file, 'gas_data', sub_filename)
          call spec_file_open(sub_filename, sub_file)
          call spec_file_read_gas_data(sub_file, gas_data)
          call spec_file_close(sub_file)
       else if (run_part_opt%do_camp_chem) then
#ifdef PMC_USE_CAMP
          call gas_data_initialize(gas_data, camp_core)
#endif
       end if
       call spec_file_read_string(file, 'gas_init', sub_filename)
       call spec_file_open(sub_filename, sub_file)
       call spec_file_read_gas_state(sub_file, gas_data, gas_state_init)
       call spec_file_close(sub_file)

       if (.not. run_part_opt%do_camp_chem) then
          call spec_file_read_string(file, 'aerosol_data', sub_filename)
          call spec_file_open(sub_filename, sub_file)
          call spec_file_read_aero_data(sub_file, aero_data)
          call spec_file_close(sub_file)
       ! FIXME: Temporary to run PartMC. Replace with initialization from TChem
       else if (run_part_opt%do_tchem) then
          call spec_file_read_string(file, 'aerosol_data', sub_filename)
          call spec_file_open(sub_filename, sub_file)
          call spec_file_read_aero_data(sub_file, aero_data)
          call spec_file_close(sub_file)
       else
#ifdef PMC_USE_CAMP
          call aero_data_initialize(aero_data, camp_core)
          call aero_state_initialize(aero_state, aero_data, camp_core)
#endif
       end if
       call spec_file_read_fractal(file, aero_data%fractal)

       call spec_file_read_string(file, 'aerosol_init', sub_filename)
       call spec_file_open(sub_filename, sub_file)
       call spec_file_read_aero_dist(sub_file, aero_data, &
            read_aero_weight_classes, aero_dist_init)
       call spec_file_close(sub_file)
    end if

    call spec_file_read_scenario(file, gas_data, aero_data, &
         read_aero_weight_classes, scenario)
    call spec_file_read_env_state(file, env_state_init)

    call spec_file_read_logical(file, 'do_coagulation', &
         run_part_opt%do_coagulation)
    if (run_part_opt%do_coagulation) then
       call spec_file_read_coag_kernel_type(file, run_part_opt%coag_kernel_type)
       if (run_part_opt%coag_kernel_type == COAG_KERNEL_TYPE_ADDITIVE) then
          call spec_file_read_real(file, 'additive_kernel_coeff', &
               env_state_init%additive_kernel_coefficient)
       end if
    else
       run_part_opt%coag_kernel_type = COAG_KERNEL_TYPE_INVALID
    end if

    call spec_file_read_logical(file, 'do_condensation', &
         run_part_opt%do_condensation)
#ifndef PMC_USE_SUNDIALS
    call assert_msg(121370218, &
         run_part_opt%do_condensation .eqv. .false., &
         "cannot use condensation, SUNDIALS support is not compiled in")
#endif
    do_init_equilibrate = .false.
    if (run_part_opt%do_condensation) then
       call spec_file_read_logical(file, 'do_init_equilibrate', &
            do_init_equilibrate)
    end if

    call spec_file_read_logical(file, 'do_mosaic', run_part_opt%do_mosaic)
    if (run_part_opt%do_mosaic .and. (.not. mosaic_support())) then
       call spec_file_die_msg(230495365, file, &
            'cannot use MOSAIC, support is not compiled in')
    end if
    if (run_part_opt%do_mosaic .and. run_part_opt%do_condensation) then
       call spec_file_die_msg(599877804, file, &
            'cannot use MOSAIC and condensation simultaneously')
    end if
    if (run_part_opt%do_mosaic) then
       call spec_file_read_logical(file, 'do_optical', &
            run_part_opt%do_optical)
    else
       run_part_opt%do_optical = .false.
    end if

    call spec_file_read_logical(file, 'do_nucleation', &
         run_part_opt%do_nucleation)
    if (run_part_opt%do_nucleation) then
       call spec_file_read_nucleate_type(file, aero_data, &
            run_part_opt%nucleate_type, run_part_opt%nucleate_source, &
            run_part_opt%nucleate_weight_class, run_part_opt%nucleate_coeff, &
            run_part_opt%nucleate_diam, run_part_opt%nucleate_growth_rate)
    else
       run_part_opt%nucleate_type = NUCLEATE_TYPE_INVALID
    end if
    call spec_file_read_logical(file, 'do_immersion_freezing', &
           run_part_opt%do_immersion_freezing)

    if (run_part_opt%do_immersion_freezing) then

       call spec_file_read_immersion_freezing_scheme_type(file, &
            run_part_opt%immersion_freezing_scheme_type)

       if (run_part_opt%immersion_freezing_scheme_type .eq. &
            IMMERSION_FREEZING_SCHEME_CONST) then
          call spec_file_read_real(file, 'freezing_rate', &
               run_part_opt%freezing_rate)
       end if

       if ((run_part_opt%immersion_freezing_scheme_type .eq. &
            IMMERSION_FREEZING_SCHEME_ABIFM) .or. &
            (run_part_opt%immersion_freezing_scheme_type .eq. &
            IMMERSION_FREEZING_SCHEME_CONST)) then
          call spec_file_read_logical(file, 'do_freezing_naive', &
               run_part_opt%do_freezing_naive)
       end if
          

       if (run_part_opt%immersion_freezing_scheme_type .eq.&
            IMMERSION_FREEZING_SCHEME_SINGULAR) then
          call spec_file_read_real(file, 'INAS_a', run_part_opt%INAS_a)
          call spec_file_read_real(file, 'INAS_b', run_part_opt%INAS_b)
       end if
       
    end if

    call spec_file_read_integer(file, 'rand_init', rand_init)
    call spec_file_read_logical(file, 'allow_doubling', &
         run_part_opt%allow_doubling)
    call spec_file_read_logical(file, 'allow_halving', &
         run_part_opt%allow_halving)
    call spec_file_read_logical(file, 'record_removals', &
         run_part_opt%record_removals)

    call spec_file_read_logical(file, 'do_parallel', run_part_opt%do_parallel)
    if (run_part_opt%do_parallel) then
#ifndef PMC_USE_MPI
       call spec_file_die_msg(929006383, file, &
            'cannot use parallel mode, support is not compiled in')
#endif
       call spec_file_read_output_type(file, run_part_opt%output_type)
       call spec_file_read_real(file, 'mix_timescale', &
            run_part_opt%mix_timescale)
       call spec_file_read_logical(file, 'gas_average', &
            run_part_opt%gas_average)
       call spec_file_read_logical(file, 'env_average', &
            run_part_opt%env_average)
       call spec_file_read_parallel_coag_type(file, &
            run_part_opt%parallel_coag_type)
    else
       run_part_opt%output_type = OUTPUT_TYPE_SINGLE
       run_part_opt%mix_timescale = 0d0
       run_part_opt%gas_average = .false.
       run_part_opt%env_average = .false.
       run_part_opt%parallel_coag_type = PARALLEL_COAG_TYPE_LOCAL
    end if

    ! do_scavenging is optional and must come last, so that spec files
    ! without it are read as before
    call spec_file_read_line(file, line, eof)
    if (eof) then
       run_part_opt%do_scavenging = .false.
    else
       call spec_file_check_line_name(file, line, 'do_scavenging')
       call spec_file_check_line_length(file, line, 1)
       run_part_opt%do_scavenging = spec_file_string_to_logical(file, &
            line%data(1))
    end if
    if (run_part_opt%do_scavenging) then
       call spec_file_read_scavenge(file, run_part_opt%scavenge)
    end if

    call spec_file_close(file)

  end subroutine spec_file_read_run_part

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Read the specification for a parallel coagulation type from a spec file.
  subroutine spec_file_read_parallel_coag_type(file, parallel_coag_type)

    !> Spec file.
    type(spec_file_t), intent(inout) :: file
    !> Kernel type.
    integer, intent(out) :: parallel_coag_type

    character(len=SPEC_LINE_MAX_VAR_LEN) :: parallel_coag_type_name

    !> \page input_format_parallel_coag Input File Format: Parallel Coagulation Type
    !!
    !! The output type is specified by the parameter:
    !!   - \b parallel_coag (string): type of parallel coagulation ---
    !!     must be one of: \c local for only within-process
    !!     coagulation or \c dist to have all processes perform
    !!     coagulation globally, requesting particles from other
    !!     processes as needed
    !!
    !! See also:
    !!   - \ref spec_file_format --- the input file text format

    call spec_file_read_string(file, 'parallel_coag', &
         parallel_coag_type_name)
    if (trim(parallel_coag_type_name) == 'local') then
       parallel_coag_type = PARALLEL_COAG_TYPE_LOCAL
    elseif (trim(parallel_coag_type_name) == 'dist') then
       parallel_coag_type = PARALLEL_COAG_TYPE_DIST
    else
       call spec_file_die_msg(494684716, file, &
            "Unknown parallel coagulation type: " &
            // trim(parallel_coag_type_name))
    end if

  end subroutine spec_file_read_parallel_coag_type

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Do a one particle-resolved Monte Carlo simulation timestep.
  subroutine run_part_timestep(scenario, env_state, aero_data, aero_state, &
       gas_data, gas_state, run_part_opt, &
#ifdef PMC_USE_CAMP
       camp_core, photolysis, &
#endif
       i_time, t_start, last_output_time, last_progress_time, i_output, &
       progress_n_samp, progress_n_coag, progress_n_emit, progress_n_dil_in, &
       progress_n_dil_out, progress_n_nuc)

    !> Environment state.
    type(scenario_t), intent(in) :: scenario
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
    !> Monte Carlo options.
    type(run_part_opt_t), intent(in) :: run_part_opt
#ifdef PMC_USE_CAMP
    !> CAMP chemistry core
    type(camp_core_t), pointer, intent(inout), optional :: camp_core
    !> Photolysis calculator
    type(photolysis_t), pointer, intent(inout), optional :: photolysis
#endif
    !> Current simulation time.
    integer, intent(in) :: i_time
    ! Start time of simulation.
    real(kind=dp), intent(in) :: t_start
    !> Last time output was written (s).
    real(kind=dp), intent(inout) :: last_output_time
    !> Last time progress was output to screen (s).
    real(kind=dp), intent(inout) :: last_progress_time
    !> Output timestep integer for output filename.
    integer, intent(inout) :: i_output
    !> Total number of samples tested.
    integer, intent(inout) :: progress_n_samp
    !> Number of coagulation events.
    integer, intent(inout) :: progress_n_coag
    !> Number of particles added by emission.
    integer, intent(inout) :: progress_n_emit
    !> Number of particles added by dilution.
    integer, intent(inout) :: progress_n_dil_in
    !> Number of particles removed by dilution.
    integer, intent(inout) :: progress_n_dil_out
    !> Number of particles added by nucleation.
    integer, intent(inout) :: progress_n_nuc

    real(kind=dp) :: prop_done
    integer :: n_samp, n_coag, n_emit, n_dil_in, n_dil_out, n_nuc, n_scav
    integer :: n_part_before
    integer :: global_n_part, global_n_samp, global_n_coag
    integer :: global_n_emit, global_n_dil_in, global_n_dil_out
    integer :: global_n_nuc
    logical :: do_output, do_state, do_state_netcdf, do_progress
    real(kind=dp) :: t_wall_now, t_wall_elapsed, t_wall_remain, time
    type(env_state_t) :: old_env_state
#ifdef PMC_USE_CAMP
    type(camp_state_t), pointer :: camp_state
    type(camp_state_t), pointer :: camp_pre_aero_state, camp_post_aero_state
    type(camp_env_state_t) :: camp_env_state
#endif
 
    time = i_time * run_part_opt%del_t
 
#ifdef PMC_USE_CAMP
    if (run_part_opt%do_camp_chem) then
       camp_env_state%temp = env_state%temp
       camp_env_state%pressure = env_state%pressure
       camp_state =>  camp_core%new_state_one_cell(camp_env_state)
       camp_pre_aero_state => camp_core%new_state_one_cell(camp_env_state)
       camp_post_aero_state => camp_core%new_state_one_cell(camp_env_state)
    end if
#endif

    old_env_state = env_state
    call scenario_update_env_state(scenario, env_state, time + t_start)

    if (run_part_opt%do_nucleation) then
       n_part_before = aero_state_total_particles(aero_state)
       call nucleate(run_part_opt%nucleate_type, &
            run_part_opt%nucleate_source, run_part_opt%nucleate_weight_class, &
            env_state, gas_data, aero_data, &
            aero_state, gas_state, run_part_opt%del_t, &
            run_part_opt%allow_doubling, run_part_opt%allow_halving, &
            run_part_opt%nucleate_coeff, run_part_opt%nucleate_diam, &
            run_part_opt%nucleate_growth_rate)
       n_nuc = aero_state_total_particles(aero_state) &
            - n_part_before
       progress_n_nuc = progress_n_nuc + n_nuc
    end if
    if (run_part_opt%do_immersion_freezing) then
       call ice_nucleation_immersion_freezing(aero_state, aero_data, env_state, &
            run_part_opt%del_t, run_part_opt%immersion_freezing_scheme_type, &
            run_part_opt%freezing_rate, run_part_opt%do_freezing_naive, &
            run_part_opt%INAS_a, run_part_opt%INAS_b)
       call ice_nucleation_melting(aero_state, aero_data, env_state)
    end if
    if (run_part_opt%do_coagulation) then
       if (run_part_opt%parallel_coag_type &
            == PARALLEL_COAG_TYPE_LOCAL) then
          call mc_coag(run_part_opt%coag_kernel_type, env_state, &
               aero_data, aero_state, run_part_opt%del_t, n_samp, n_coag)
       elseif (run_part_opt%parallel_coag_type &
            == PARALLEL_COAG_TYPE_DIST) then
          call mc_coag_dist(run_part_opt%coag_kernel_type, env_state, &
               aero_data, aero_state, run_part_opt%del_t, n_samp, n_coag)
       else
          call die_msg(323011762, "unknown parallel coagulation type: " &
               // trim(integer_to_string(run_part_opt%parallel_coag_type)))
       end if
       progress_n_samp = progress_n_samp + n_samp
       progress_n_coag = progress_n_coag + n_coag
    end if

#ifdef PMC_USE_SUNDIALS
    if (run_part_opt%do_condensation) then
       call condense_particles(aero_state, aero_data, old_env_state, &
            env_state, run_part_opt%del_t)
    end if
#endif

    call scenario_update_gas_state(scenario, run_part_opt%del_t, &
         env_state, old_env_state, gas_data, gas_state)
    call scenario_update_aero_state(scenario, run_part_opt%del_t, &
         env_state, old_env_state, aero_data, aero_state, n_emit, &
         n_dil_in, n_dil_out, run_part_opt%allow_doubling, &
         run_part_opt%allow_halving)
    progress_n_emit = progress_n_emit + n_emit
    progress_n_dil_in = progress_n_dil_in + n_dil_in
    progress_n_dil_out = progress_n_dil_out + n_dil_out

    ! Wet scavenging and in-cloud sulfate come after the other particle
    ! sources and losses, so that activation is judged on the current
    ! population, and before the gas and aerosol chemistry, so that the
    ! new sulfate and the depleted soluble gases are re-equilibrated
    ! (including ammonium uptake) in the same time step.
    if (run_part_opt%do_scavenging) then
       call scavenge_timestep(run_part_opt%scavenge, time, &
            run_part_opt%del_t, env_state, aero_data, aero_state, gas_data, &
            gas_state, n_scav)
    end if

    if (run_part_opt%do_camp_chem) then
#ifdef PMC_USE_CAMP
       call pmc_camp_interface_solve(camp_core, camp_state, &
            camp_pre_aero_state, camp_post_aero_state, env_state, &
            aero_data, aero_state, gas_data, gas_state, photolysis, &
            run_part_opt%del_t)
#endif
    end if

    if (run_part_opt%do_tchem) then
#ifdef PMC_USE_TCHEM
       call pmc_tchem_interface_solve(env_state, aero_data, aero_state, &
            gas_data, gas_state, run_part_opt%del_t)
#endif
    end if

    if (run_part_opt%do_mosaic) then
       call mosaic_timestep(env_state, aero_data, aero_state, gas_data, &
            gas_state, run_part_opt%do_optical, run_part_opt%uuid)
    end if

    if (run_part_opt%mix_timescale > 0d0) then
       call aero_state_mix(aero_state, run_part_opt%del_t, &
            run_part_opt%mix_timescale, aero_data)
    end if
    if (run_part_opt%gas_average) then
       call gas_state_mix(gas_state)
    end if
    if (run_part_opt%gas_average) then
       call env_state_mix(env_state)
    end if

    call aero_state_rebalance(aero_state, aero_data, &
         run_part_opt%allow_doubling, &
         run_part_opt%allow_halving, initial_state_warning=.false.)


    if (run_part_opt%t_output > 0d0) then
       call check_event(time, run_part_opt%del_t, run_part_opt%t_output, &
            last_output_time, do_output)
       if (do_output) then
          i_output = i_output + 1
          call output_state(run_part_opt%output_prefix, &
               run_part_opt%output_type, aero_data, aero_state, gas_data, &
               gas_state, env_state, i_output, time, run_part_opt%del_t, &
               run_part_opt%i_repeat, run_part_opt%record_removals, &
               run_part_opt%do_optical, run_part_opt%uuid)
          call aero_info_array_zero(aero_state%aero_info_array)
       end if
    end if

    if (.not. run_part_opt%record_removals) then
       ! If we are not recording removals then we can zero them as
       ! often as possible to minimize the cost of maintaining
       ! them.
       call aero_info_array_zero(aero_state%aero_info_array)
    end if

    if (run_part_opt%t_progress > 0d0) then
       call check_event(time, run_part_opt%del_t, &
            run_part_opt%t_progress, last_progress_time, do_progress)
       if (do_progress) then
          global_n_part = aero_state_total_particles_all_procs(aero_state)
          call pmc_mpi_reduce_sum_integer(progress_n_samp, global_n_samp)
          call pmc_mpi_reduce_sum_integer(progress_n_coag, global_n_coag)
          call pmc_mpi_reduce_sum_integer(progress_n_emit, global_n_emit)
          call pmc_mpi_reduce_sum_integer(progress_n_dil_in, &
               global_n_dil_in)
          call pmc_mpi_reduce_sum_integer(progress_n_dil_out, &
               global_n_dil_out)
          call pmc_mpi_reduce_sum_integer(progress_n_nuc, global_n_nuc)
          if (pmc_mpi_rank() == 0) then
             ! progress only printed from root process
             t_wall_now = system_clock_time()
             prop_done = (real(run_part_opt%i_repeat - 1, kind=dp) &
                  + time / run_part_opt%t_max) &
                  / real(run_part_opt%n_repeat, kind=dp)
             t_wall_elapsed = t_wall_now - run_part_opt%t_wall_start
             t_wall_remain = (1d0 - prop_done) / prop_done * t_wall_elapsed
             call print_part_progress(run_part_opt%i_repeat, time, &
                  global_n_part, global_n_coag, global_n_emit, &
                  global_n_dil_in, global_n_dil_out, global_n_nuc, &
                  t_wall_elapsed, t_wall_remain)
          end if
          ! reset counters so they show information since last
          ! progress display
          progress_n_samp = 0
          progress_n_coag = 0
          progress_n_emit = 0
          progress_n_dil_in = 0
          progress_n_dil_out = 0
          progress_n_nuc = 0
       end if
    end if

  end subroutine run_part_timestep

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Do a number of time steps of particle-reoslved Monte Carlo simulation.
  subroutine run_part_timeblock(scenario, env_state, aero_data, aero_state, &
       gas_data, gas_state, run_part_opt, &
#ifdef PMC_USE_CAMP
       camp_core, photolysis, &
#endif
       i_cur, i_next, t_start, last_output_time, last_progress_time, &
       i_output, progress_n_samp, progress_n_coag, progress_n_emit, &
       progress_n_dil_in, progress_n_dil_out, progress_n_nuc)

    !> Environment state.
    type(scenario_t), intent(in) :: scenario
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
    !> Monte Carlo options.
    type(run_part_opt_t), intent(in) :: run_part_opt
#ifdef PMC_USE_CAMP
    !> CAMP chemistry core
    type(camp_core_t), pointer, intent(inout), optional :: camp_core
    !> Photolysis calculator
    type(photolysis_t), pointer, intent(inout), optional :: photolysis
#endif
    !> Current simulation timestep.
    integer, intent(in) :: i_cur
    ! Start time of simulation.
    real(kind=dp), intent(in) :: t_start
    ! End timestep to simulate.
    integer, intent(in) :: i_next
    !> Last time output was written (s).
    real(kind=dp), intent(inout) :: last_output_time
    !> Last time progress was output to screen (s).
    real(kind=dp), intent(inout) :: last_progress_time
    !> Output timestep integer for output filename.
    integer, intent(inout) :: i_output
    !> Total number of samples tested.
    integer, intent(inout) :: progress_n_samp
    !> Number of coagulation events.
    integer, intent(inout) :: progress_n_coag
    !> Number of particles added by emission.
    integer, intent(inout) :: progress_n_emit
    !> Number of particles added by dilution.
    integer, intent(inout) :: progress_n_dil_in
    !> Number of particles removed by dilution.
    integer, intent(inout) :: progress_n_dil_out
    !> Number of particles added by nucleation.
    integer, intent(inout) :: progress_n_nuc

    integer :: i_time

    do i_time = i_cur,i_next
       call run_part_timestep(scenario, env_state, aero_data, aero_state, &
            gas_data, gas_state, run_part_opt, &
#ifdef PMC_USE_CAMP
            camp_core, photolysis, &
#endif
            i_time, t_start, last_output_time, last_progress_time, i_output, &
            progress_n_samp, progress_n_coag, progress_n_emit, &
            progress_n_dil_in, progress_n_dil_out, progress_n_nuc)
    end do

  end subroutine run_part_timeblock

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Read the specification for a run_part simulation from a spec file.
  subroutine pmc_mpi_broadcast_run_part(run_part_opt, aero_data, &
       aero_state_init, gas_data, gas_state_init, env_state_init, &
       aero_dist_init, scenario, &
#ifdef PMC_USE_CAMP
       camp_core, photolysis, aero_state, &
#endif
       n_part, rand_init, do_init_equilibrate, do_restart)

    !> Monte Carlo options.
    type(run_part_opt_t), intent(inout) :: run_part_opt
    !> Aerosol data.
    type(aero_data_t), intent(inout) :: aero_data
    !> Initial aerosol state.
    type(aero_state_t), intent(inout) :: aero_state_init
    !> Gas data.
    type(gas_data_t), intent(inout) :: gas_data
    !> Initial gas state.
    type(gas_state_t), intent(inout) :: gas_state_init
    !> Initial environmental state.
    type(env_state_t), intent(inout) :: env_state_init
    !> Initial aerosol distribution.
    type(aero_dist_t), intent(inout) :: aero_dist_init
    !> Scenario data.
    type(scenario_t), intent(inout) :: scenario
#ifdef PMC_USE_CAMP
    !> CAMP core.
    type(camp_core_t), pointer :: camp_core
    !> Photolysis calculator.
    type(photolysis_t), pointer :: photolysis
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
#endif
    !> Ideal number of computational particles.
    real(kind=dp), intent(inout) :: n_part
    !> Random number generator seed.
    integer, intent(inout) :: rand_init
    !> Whether to equilibrate.
    logical, intent(inout) :: do_init_equilibrate
    !> Whether simulation is a restart.
    logical, intent(inout) :: do_restart

    character, allocatable :: buffer(:)
    integer :: buffer_size, max_buffer_size
    integer :: position

#ifdef PMC_USE_MPI
    if (pmc_mpi_rank() == 0) then
       ! root process determines size
       max_buffer_size = 0
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_run_part_opt(run_part_opt)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_real(n_part)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_gas_data(gas_data)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_gas_state(gas_state_init)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_aero_data(aero_data)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_aero_dist(aero_dist_init)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_scenario(scenario)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_env_state(env_state_init)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_integer(rand_init)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_logical(do_restart)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_logical(do_init_equilibrate)
       max_buffer_size = max_buffer_size &
            + pmc_mpi_pack_size_aero_state(aero_state_init)

       allocate(buffer(max_buffer_size))

       position = 0
       call pmc_mpi_pack_run_part_opt(buffer, position, run_part_opt)
       call pmc_mpi_pack_real(buffer, position, n_part)
       call pmc_mpi_pack_gas_data(buffer, position, gas_data)
       call pmc_mpi_pack_gas_state(buffer, position, gas_state_init)
       call pmc_mpi_pack_aero_data(buffer, position, aero_data)
       call pmc_mpi_pack_aero_dist(buffer, position, aero_dist_init)
       call pmc_mpi_pack_scenario(buffer, position, scenario)
       call pmc_mpi_pack_env_state(buffer, position, env_state_init)
       call pmc_mpi_pack_integer(buffer, position, rand_init)
       call pmc_mpi_pack_logical(buffer, position, do_restart)
       call pmc_mpi_pack_logical(buffer, position, do_init_equilibrate)
       call pmc_mpi_pack_aero_state(buffer, position, aero_state_init)
       call assert(181905491, position <= max_buffer_size)
       buffer_size = position ! might be less than we allocated
    end if

    ! tell everyone the size
    call pmc_mpi_bcast_integer(buffer_size)

    if (pmc_mpi_rank() /= 0) then
       ! non-root processes allocate space
       allocate(buffer(buffer_size))
    end if

    ! broadcast data to everyone
    call pmc_mpi_bcast_packed(buffer)

    if (pmc_mpi_rank() /= 0) then
       ! non-root processes unpack data
       position = 0
       call pmc_mpi_unpack_run_part_opt(buffer, position, run_part_opt)
       call pmc_mpi_unpack_real(buffer, position, n_part)
       call pmc_mpi_unpack_gas_data(buffer, position, gas_data)
       call pmc_mpi_unpack_gas_state(buffer, position, gas_state_init)
       call pmc_mpi_unpack_aero_data(buffer, position, aero_data)
       call pmc_mpi_unpack_aero_dist(buffer, position, aero_dist_init)
       call pmc_mpi_unpack_scenario(buffer, position, scenario)
       call pmc_mpi_unpack_env_state(buffer, position, env_state_init)
       call pmc_mpi_unpack_integer(buffer, position, rand_init)
       call pmc_mpi_unpack_logical(buffer, position, do_restart)
       call pmc_mpi_unpack_logical(buffer, position, do_init_equilibrate)
       call pmc_mpi_unpack_aero_state(buffer, position, aero_state_init)
       call assert(143770146, position == buffer_size)
    end if

    ! free the buffer
    deallocate(buffer)
#endif

  end subroutine pmc_mpi_broadcast_run_part

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end module pmc_run_part
