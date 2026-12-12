! Copyright (C) 2026 Matthew West
! Licensed under the GNU General Public License version 2 or (at your
! option) any later version. See the file COPYING for details.

!> \file
!> The Dirichlet composition test processing program.

!> Read the initial state and check the per-particle volume fractions
!> against the Dirichlet distribution given in aero_init_comp.dat.
program test_dirichlet_process

  use pmc_output

  character(len=PMC_MAX_FILENAME_LEN), parameter :: prefix &
       = "out/dirichlet"
  !> Dirichlet concentration parameter in aero_init_comp.dat.
  real(kind=dp), parameter :: alpha0 = 5d0
  !> Mass fractions in aero_init_comp.dat (species A, B, C, D).
  real(kind=dp), parameter :: mass_frac(4) = [0.2d0, 0.3d0, 0.5d0, 0d0]

  character(len=PMC_MAX_FILENAME_LEN) :: in_filename
  type(aero_data_t) :: aero_data
  type(aero_state_t) :: aero_state
  type(env_state_t) :: env_state
  integer :: index, repeat, i_part, n_part, i_spec
  real(kind=dp) :: time, del_t, v_tot
  real(kind=dp) :: vol_frac(4), mean_frac(4), var_frac(4), frac(4)
  real(kind=dp) :: expect_mean(4), expect_var(4), sum_sq(4), min_frac
  real(kind=dp) :: max_sum_err
  character(len=PMC_UUID_LEN) :: uuid
  logical :: ok

  call pmc_mpi_init()

  call make_filename(in_filename, prefix, ".nc", 1, 1)
  call input_state(in_filename, index, time, del_t, repeat, &
       uuid, aero_data=aero_data, aero_state=aero_state, &
       env_state=env_state)

  call assert(731526641, aero_data_n_spec(aero_data) == 4)
  vol_frac = mass_frac / aero_data%density
  vol_frac = vol_frac / sum(vol_frac)
  expect_mean = vol_frac
  expect_var = vol_frac * (1d0 - vol_frac) / (alpha0 + 1d0)

  n_part = aero_state_n_part(aero_state)
  mean_frac = 0d0
  sum_sq = 0d0
  min_frac = 1d0
  max_sum_err = 0d0
  do i_part = 1,n_part
     v_tot = sum(aero_state%apa%particle(i_part)%vol)
     frac = aero_state%apa%particle(i_part)%vol / v_tot
     min_frac = min(min_frac, minval(frac(1:3)))
     max_sum_err = max(max_sum_err, abs(sum(frac) - 1d0))
     call assert_msg(254083619, frac(4) == 0d0, &
          "species with zero proportion is present")
     mean_frac = mean_frac + frac
     sum_sq = sum_sq + frac**2
  end do
  mean_frac = mean_frac / real(n_part, kind=dp)
  var_frac = sum_sq / real(n_part, kind=dp) - mean_frac**2

  write(*,'(a,i8)') 'particles: ', n_part
  do i_spec = 1,4
     write(*,'(a,i2,4g16.8)') 'species, mean, expected, var, expected:', &
          i_spec, mean_frac(i_spec), expect_mean(i_spec), &
          var_frac(i_spec), expect_var(i_spec)
  end do

  ok = .true.
  if (n_part < 100000) ok = .false.
  if (min_frac <= 0d0) ok = .false.
  if (max_sum_err > 1d-12) ok = .false.
  do i_spec = 1,3
     if (abs(mean_frac(i_spec) - expect_mean(i_spec)) > 3d-3) ok = .false.
     if (abs(var_frac(i_spec) / expect_var(i_spec) - 1d0) > 3d-2) &
          ok = .false.
  end do
  if (.not. ok) then
     call die_msg(588104253, "Dirichlet composition test failed")
  end if
  write(*,'(a)') 'Dirichlet composition test passed'

  call pmc_mpi_finalize()

end program test_dirichlet_process
