! Copyright (C) 2026 Matthew West
! Licensed under the GNU General Public License version 2 or (at your
! option) any later version. See the file COPYING for details.

!> \file
!> The population mode test processing program.

!> Check the runs that sample a stored population as an initial
!> condition (with a different weighting and a number scale) and as a
!> dilution background.
program test_population_process

  use pmc_output

  type(aero_data_t) :: aero_data
  type(aero_state_t) :: aero_state
  type(env_state_t) :: env_state
  real(kind=dp) :: n_src, m_src(4), n_init, m_init(4), n_back, m_back(4)
  real(kind=dp) :: n_d0, m_d0(4), f_in, lct_min, lct_max, t_final
  logical :: ok

  call pmc_mpi_init()
  ok = .true.

  ! the stored population
  call read_totals("out/pop_source_0001_00000002.nc", n_src, m_src)
  write(*,'(a,5g14.6)') 'source N, masses: ', n_src, m_src

  ! population as initial condition, number scale 0.5, power weighting
  call read_totals("out/pop_init_0001_00000001.nc", n_init, m_init, &
       lct_min, lct_max)
  write(*,'(a,5g14.6)') 'init   N, masses: ', n_init, m_init
  write(*,'(a,2g14.6)') 'init   least create time range: ', lct_min, lct_max
  call check_rel('init N', n_init, 0.5d0 * n_src, 2d-2)
  call check_rel('init mass A', m_init(1), 0.5d0 * m_src(1), 5d-2)
  call check_rel('init mass B', m_init(2), 0.5d0 * m_src(2), 5d-2)
  call check_rel('init mass C', m_init(3), 0.5d0 * m_src(3), 5d-2)
  if (m_init(4) /= 0d0) ok = .false.
  ! ages are preserved: the source particles were 600 s old
  if ((abs(lct_min + 600d0) > 1d-6) .or. (abs(lct_max + 600d0) > 1d-6)) &
       ok = .false.

  ! population as dilution background (rate 1e-4 / s for 7200 s)
  call read_totals("out/pop_back_0001_00000001.nc", n_d0, m_d0)
  call read_totals("out/pop_back_0001_00000002.nc", n_back, m_back, &
       lct_min, lct_max, exclude_source="dmode")
  t_final = 7200d0
  f_in = 1d0 - exp(-1d-4 * t_final)
  call read_totals("out/pop_back_0001_00000002.nc", n_back, m_back)
  write(*,'(a,5g14.6)') 'back   N, masses: ', n_back, m_back
  write(*,'(a,2g14.6)') 'back   pool create time range: ', lct_min, lct_max
  call check_rel('back N', n_back, n_d0 * (1d0 - f_in) + n_src * f_in, 3d-2)
  call check_rel('back mass A', m_back(1), m_src(1) * f_in, 5d-2)
  call check_rel('back mass B', m_back(2), m_src(2) * f_in, 5d-2)
  call check_rel('back mass C', m_back(3), m_src(3) * f_in, 5d-2)
  call check_rel('back mass D', m_back(4), m_d0(4) * (1d0 - f_in), 3d-2)
  if ((lct_min < -600d0 - 1d-6) .or. (lct_max > t_final - 600d0 + 1d-6)) &
       ok = .false.

  if (.not. ok) then
     call die_msg(906512174, "population mode test failed")
  end if
  write(*,'(a)') 'population mode test passed'

  call pmc_mpi_finalize()

contains

  !> Read a state and return its total number and species mass
  !> concentrations, and optionally the range of the least creation
  !> times of the particles without a component from a given source.
  subroutine read_totals(filename, num_conc, mass_conc, lct_min, lct_max, &
       exclude_source)

    character(len=*), intent(in) :: filename
    real(kind=dp), intent(out) :: num_conc, mass_conc(4)
    real(kind=dp), intent(out), optional :: lct_min, lct_max
    character(len=*), intent(in), optional :: exclude_source

    integer :: index, repeat, i_part, i_spec, i_src
    real(kind=dp) :: time, del_t
    real(kind=dp), allocatable :: num_concs(:)
    character(len=PMC_UUID_LEN) :: uuid
    logical :: use_part

    call input_state(filename, index, time, del_t, repeat, uuid, &
         aero_data=aero_data, aero_state=aero_state, env_state=env_state)
    num_concs = aero_state_num_concs(aero_state, aero_data)
    num_conc = sum(num_concs)
    mass_conc = 0d0
    do i_part = 1,aero_state_n_part(aero_state)
       mass_conc = mass_conc + num_concs(i_part) * aero_data%density &
            * aero_state%apa%particle(i_part)%vol
    end do
    if (present(lct_min)) then
       lct_min = huge(1d0)
       lct_max = -huge(1d0)
       do i_part = 1,aero_state_n_part(aero_state)
          use_part = .true.
          if (present(exclude_source)) then
             i_src = aero_data_source_by_name(aero_data, exclude_source)
             if (any(aero_state%apa%particle(i_part)%component%source_id &
                  == i_src)) use_part = .false.
          end if
          if (use_part) then
             lct_min = min(lct_min, &
                  aero_state%apa%particle(i_part)%least_create_time)
             lct_max = max(lct_max, &
                  aero_state%apa%particle(i_part)%least_create_time)
          end if
       end do
    end if

  end subroutine read_totals

  !> Check a value against its expected value with a relative tolerance.
  subroutine check_rel(name, value, expected, rel_tol)

    character(len=*), intent(in) :: name
    real(kind=dp), intent(in) :: value, expected, rel_tol

    write(*,'(a20,3g16.8)') name, value, expected, value / expected - 1d0
    if (abs(value / expected - 1d0) > rel_tol) ok = .false.

  end subroutine check_rel

end program test_population_process
