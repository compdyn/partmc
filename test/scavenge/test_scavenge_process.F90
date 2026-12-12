! Copyright (C) 2026 Matthew West
! Licensed under the GNU General Public License version 2 or (at your
! option) any later version. See the file COPYING for details.

!> \file
!> The scavenging test processing program.

!> Check the outputs of the scavenging test runs against the expected
!> solutions; see the README.
program test_scavenge_process

  use pmc_output

  !> Number of output files of each run.
  integer, parameter :: n_out = 19
  !> Output interval (s).
  real(kind=dp), parameter :: t_output = 600d0
  !> Dry diameter that separates the large (activated) and small
  !> (non-activated) modes (m).
  real(kind=dp), parameter :: diam_split = 8d-8
  !> Cloud start and end times in scav_act.dat (s).
  real(kind=dp), parameter :: t_cloud_start = 1800d0, t_cloud_end = 7200d0
  !> Rates in the profiles (s^{-1}).
  real(kind=dp), parameter :: rate_act = 2d-4, rate_aq = 1d-4, &
       rate_gas = 1d-4
  !> Relative tolerance for deterministic quantities.
  real(kind=dp), parameter :: rel_tol = 1d-9

  logical :: ok

  call pmc_mpi_init()

  ok = .true.
  call check_act(ok)
  call check_none(ok)
  call check_aq(ok)
  call check_gas(ok)
  if (.not. ok) then
     call die_msg(424102602, "scavenging test failed")
  end if
  write(*,'(a)') 'scavenging test passed'

  call pmc_mpi_finalize()

contains

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Read output number \c i_out of the run with the given name.
  subroutine read_run(name, i_out, aero_data, aero_state, gas_data, &
       gas_state, env_state, time)

    !> Run name.
    character(len=*), intent(in) :: name
    !> Output number.
    integer, intent(in) :: i_out
    !> Aerosol data.
    type(aero_data_t), intent(inout) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(inout) :: aero_state
    !> Gas data.
    type(gas_data_t), intent(inout) :: gas_data
    !> Gas state.
    type(gas_state_t), intent(inout) :: gas_state
    !> Environment state.
    type(env_state_t), intent(inout) :: env_state
    !> Output time (s).
    real(kind=dp), intent(out) :: time

    character(len=PMC_MAX_FILENAME_LEN) :: filename
    character(len=PMC_UUID_LEN) :: uuid
    integer :: index, repeat
    real(kind=dp) :: del_t

    call make_filename(filename, "out/scavenge_" // name, ".nc", i_out, 1)
    call input_state(filename, index, time, del_t, repeat, uuid, &
         aero_data=aero_data, aero_state=aero_state, gas_data=gas_data, &
         gas_state=gas_state, env_state=env_state)

  end subroutine read_run

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Totals over the large and small modes: number concentrations,
  !> numbers of computational particles and SO4 volume concentrations.
  subroutine mode_totals(aero_data, aero_state, num_large, num_small, &
       n_large, n_small, so4_large, so4_small)

    !> Aerosol data.
    type(aero_data_t), intent(in) :: aero_data
    !> Aerosol state.
    type(aero_state_t), intent(in) :: aero_state
    !> Number concentrations (m^{-3}).
    real(kind=dp), intent(out) :: num_large, num_small
    !> Numbers of computational particles.
    integer, intent(out) :: n_large, n_small
    !> SO4 volume concentrations (m^3 m^{-3}).
    real(kind=dp), intent(out) :: so4_large, so4_small

    integer :: i_part, i_so4
    real(kind=dp) :: num_conc, so4_vol

    i_so4 = aero_data_spec_by_name(aero_data, "SO4")
    num_large = 0d0
    num_small = 0d0
    n_large = 0
    n_small = 0
    so4_large = 0d0
    so4_small = 0d0
    do i_part = 1,aero_state_n_part(aero_state)
       num_conc = aero_state_particle_num_conc(aero_state, &
            aero_state%apa%particle(i_part), aero_data)
       so4_vol = aero_state%apa%particle(i_part)%vol(i_so4)
       if (aero_particle_dry_diameter(aero_state%apa%particle(i_part), &
            aero_data) > diam_split) then
          num_large = num_large + num_conc
          n_large = n_large + 1
          so4_large = so4_large + num_conc * so4_vol
       else
          num_small = num_small + num_conc
          n_small = n_small + 1
          so4_small = so4_small + num_conc * so4_vol
       end if
    end do

  end subroutine mode_totals

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Whether \c a and \c b agree to the relative tolerance \c tol.
  logical function close_rel(a, b, tol)

    !> Values to compare.
    real(kind=dp), intent(in) :: a, b
    !> Relative tolerance.
    real(kind=dp), intent(in) :: tol

    close_rel = (abs(a - b) <= tol * max(abs(a), abs(b)))

  end function close_rel

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> Activated particles fall as exp(-rate_act t) during the cloud,
  !> within Monte Carlo noise, and the others are unchanged.
  subroutine check_act(ok)

    !> Whether all checks passed so far.
    logical, intent(inout) :: ok

    type(aero_data_t) :: aero_data
    type(aero_state_t) :: aero_state
    type(gas_data_t) :: gas_data
    type(gas_state_t) :: gas_state
    type(env_state_t) :: env_state
    real(kind=dp) :: time, num_large, num_small, so4_large, so4_small
    real(kind=dp) :: num_large_0, num_small_0, frac, expect, sigma
    integer :: i_out, n_large, n_small, n_large_0

    do i_out = 1,n_out
       call read_run("act", i_out, aero_data, aero_state, gas_data, &
            gas_state, env_state, time)
       call mode_totals(aero_data, aero_state, num_large, num_small, &
            n_large, n_small, so4_large, so4_small)
       if (i_out == 1) then
          num_large_0 = num_large
          num_small_0 = num_small
          n_large_0 = n_large
       end if
       frac = num_large / num_large_0
       expect = exp(-rate_act * (min(max(time, t_cloud_start), &
            t_cloud_end) - t_cloud_start))
       ! binomial standard deviation of the surviving fraction
       sigma = sqrt(expect * (1d0 - expect) / real(n_large_0, kind=dp))
       write(*,'(a,f8.0,4es14.6)') 'act: time, large fraction, expected, ' &
            // 'sigma, small fraction: ', time, frac, expect, sigma, &
            num_small / num_small_0
       if (abs(frac - expect) > 5d0 * sigma + rel_tol) then
          write(*,'(a)') 'act: activated particle number is wrong'
          ok = .false.
       end if
       if (.not. close_rel(num_small, num_small_0, rel_tol)) then
          write(*,'(a)') 'act: non-activated particle number changed'
          ok = .false.
       end if
    end do

  end subroutine check_act

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> With no cloud, nothing changes, and the run is the same as one
  !> without scavenging.
  subroutine check_none(ok)

    !> Whether all checks passed so far.
    logical, intent(inout) :: ok

    type(aero_data_t) :: aero_data
    type(aero_state_t) :: aero_state, aero_state_off
    type(gas_data_t) :: gas_data
    type(gas_state_t) :: gas_state, gas_state_off
    type(env_state_t) :: env_state
    real(kind=dp) :: time, num_large, num_small, so4_large, so4_small
    real(kind=dp) :: num_large_0, num_small_0, gas_0(6)
    integer :: i_out, i_part, n_large, n_small
    logical :: same

    do i_out = 1,n_out
       call read_run("none", i_out, aero_data, aero_state, gas_data, &
            gas_state, env_state, time)
       call read_run("off", i_out, aero_data, aero_state_off, gas_data, &
            gas_state_off, env_state, time)
       call mode_totals(aero_data, aero_state, num_large, num_small, &
            n_large, n_small, so4_large, so4_small)
       if (i_out == 1) then
          num_large_0 = num_large
          num_small_0 = num_small
          gas_0 = gas_state%mix_rat
       end if
       if ((.not. close_rel(num_large, num_large_0, rel_tol)) &
            .or. (.not. close_rel(num_small, num_small_0, rel_tol)) &
            .or. any(gas_state%mix_rat /= gas_0)) then
          write(*,'(a,f8.0)') 'none: state changed at time ', time
          ok = .false.
       end if
       same = (aero_state_n_part(aero_state) &
            == aero_state_n_part(aero_state_off)) &
            .and. all(gas_state%mix_rat == gas_state_off%mix_rat)
       if (same) then
          do i_part = 1,aero_state_n_part(aero_state)
             if (any(aero_state%apa%particle(i_part)%vol &
                  /= aero_state_off%apa%particle(i_part)%vol) &
                  .or. (aero_state_particle_num_conc(aero_state, &
                  aero_state%apa%particle(i_part), aero_data) &
                  /= aero_state_particle_num_conc(aero_state_off, &
                  aero_state_off%apa%particle(i_part), aero_data))) then
                same = .false.
                exit
             end if
          end do
       end if
       if (.not. same) then
          write(*,'(a,f8.0)') 'none: differs from the run without ' &
               // 'scavenging at time ', time
          ok = .false.
       end if
    end do
    write(*,'(a)') 'none: checked against the run without scavenging'

  end subroutine check_none

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> SO2 and H2O2 follow the H2O2-limited first-order solution, the new
  !> sulfate equals the SO2 lost and is shared equally by the activated
  !> particles only.
  subroutine check_aq(ok)

    !> Whether all checks passed so far.
    logical, intent(inout) :: ok

    type(aero_data_t) :: aero_data
    type(aero_state_t) :: aero_state
    type(gas_data_t) :: gas_data
    type(gas_state_t) :: gas_state
    type(env_state_t) :: env_state
    real(kind=dp) :: time, num_large, num_small, so4_large, so4_small
    real(kind=dp) :: so2_0, h2o2_0, so4_large_0, so4_small_0, so2, h2o2
    real(kind=dp) :: expect_so2, expect_so4, vol_min, vol_max, vol
    integer :: i_out, i_part, n_large, n_small, i_so2, i_h2o2, i_so4

    do i_out = 1,n_out
       call read_run("aq", i_out, aero_data, aero_state, gas_data, &
            gas_state, env_state, time)
       call mode_totals(aero_data, aero_state, num_large, num_small, &
            n_large, n_small, so4_large, so4_small)
       i_so2 = gas_data_spec_by_name(gas_data, "SO2")
       i_h2o2 = gas_data_spec_by_name(gas_data, "H2O2")
       i_so4 = aero_data_spec_by_name(aero_data, "SO4")
       so2 = gas_state%mix_rat(i_so2)
       h2o2 = gas_state%mix_rat(i_h2o2)
       if (i_out == 1) then
          so2_0 = so2
          h2o2_0 = h2o2
          so4_large_0 = so4_large
          so4_small_0 = so4_small
       end if
       expect_so2 = max(so2_0 * exp(-rate_aq * time), so2_0 - h2o2_0)
       ! SO4 volume concentration made from the SO2 lost
       expect_so4 = env_state_ppb_to_conc(env_state, so2_0 - so2) &
            / const%avagadro * aero_data%molec_weight(i_so4) &
            / aero_data%density(i_so4)
       write(*,'(a,f8.0,4es14.6)') 'aq: time, SO2, expected, H2O2, ' &
            // 'expected: ', time, so2, expect_so2, h2o2, &
            h2o2_0 - (so2_0 - so2)
       if ((abs(so2 - expect_so2) > rel_tol * so2_0) &
            .or. (abs(h2o2 - (h2o2_0 - (so2_0 - so2))) > rel_tol * so2_0) &
            .or. (h2o2 < 0d0)) then
          write(*,'(a)') 'aq: SO2 or H2O2 is wrong'
          ok = .false.
       end if
       if ((abs(so4_large - so4_large_0 - expect_so4) &
            > rel_tol * max(expect_so4, so4_large)) &
            .or. (.not. close_rel(so4_small, so4_small_0, rel_tol))) then
          write(*,'(a,2es14.6)') 'aq: new sulfate is wrong: ', &
               so4_large - so4_large_0, expect_so4
          ok = .false.
       end if
       vol_min = huge(1d0)
       vol_max = 0d0
       do i_part = 1,aero_state_n_part(aero_state)
          if (aero_particle_dry_diameter(aero_state%apa%particle(i_part), &
               aero_data) > diam_split) then
             vol = aero_state%apa%particle(i_part)%vol(i_so4)
             vol_min = min(vol_min, vol)
             vol_max = max(vol_max, vol)
          end if
       end do
       if (vol_max - vol_min > rel_tol * vol_max) then
          write(*,'(a,2es14.6)') 'aq: sulfate is not equal per activated ' &
               // 'particle: ', vol_min, vol_max
          ok = .false.
       end if
       if ((time > 0d0) .and. (vol_min <= 0d0)) then
          write(*,'(a)') 'aq: an activated particle has no sulfate'
          ok = .false.
       end if
    end do

  end subroutine check_aq

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !> The soluble gases fall as exp(-rate_gas t), the others and the
  !> particles are unchanged.
  subroutine check_gas(ok)

    !> Whether all checks passed so far.
    logical, intent(inout) :: ok

    type(aero_data_t) :: aero_data
    type(aero_state_t) :: aero_state
    type(gas_data_t) :: gas_data
    type(gas_state_t) :: gas_state
    type(env_state_t) :: env_state
    real(kind=dp) :: time, num_large, num_small, so4_large, so4_small
    real(kind=dp) :: num_large_0, num_small_0, so4_0, factor
    real(kind=dp), allocatable :: gas_0(:)
    integer :: i_out, i_gas, n_large, n_small
    logical :: soluble

    do i_out = 1,n_out
       call read_run("gas", i_out, aero_data, aero_state, gas_data, &
            gas_state, env_state, time)
       call mode_totals(aero_data, aero_state, num_large, num_small, &
            n_large, n_small, so4_large, so4_small)
       if (i_out == 1) then
          gas_0 = gas_state%mix_rat
          num_large_0 = num_large
          num_small_0 = num_small
          so4_0 = so4_large + so4_small
       end if
       do i_gas = 1,gas_data_n_spec(gas_data)
          soluble = any(gas_data%name(i_gas) == ["HNO3 ", "H2SO4", &
               "NH3  ", "H2O2 ", "SO2  "])
          if (soluble) then
             factor = exp(-rate_gas * time)
          else
             factor = 1d0
          end if
          if (.not. close_rel(gas_state%mix_rat(i_gas), &
               gas_0(i_gas) * factor, rel_tol)) then
             write(*,'(a,f8.0,a,a)') 'gas: wrong at time ', time, &
                  ' for ', trim(gas_data%name(i_gas))
             ok = .false.
          end if
       end do
       if ((.not. close_rel(num_large, num_large_0, rel_tol)) &
            .or. (.not. close_rel(num_small, num_small_0, rel_tol)) &
            .or. (.not. close_rel(so4_large + so4_small, so4_0, rel_tol))) &
            then
          write(*,'(a,f8.0)') 'gas: particles changed at time ', time
          ok = .false.
       end if
    end do
    write(*,'(a)') 'gas: checked soluble and other gases'

  end subroutine check_gas

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end program test_scavenge_process
