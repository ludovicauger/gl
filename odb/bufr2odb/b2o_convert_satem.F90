subroutine b2o_convert_satem(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: iobs, jobs, k, m
integer(kind=b2o_int), parameter :: pwc_levels = 3
integer(kind=b2o_int), parameter :: t_levels = 15
integer(kind=b2o_int) :: rdbflag

character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_satem',0,zhook_handle)

call b2o_reserve(handle, 2 * t_levels + pwc_levels)

hdr => b2o_use_table(handle, "hdr")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001007)) then
    satid = b2o_get_int(handle, 001007)
    write(statid,'(i8)') satid
  end if

  rdbflag = 0
  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon, rdbflag)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_rdbflag) = rdbflag
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = -nvind
  hdr(iobs,i_numlev) = t_levels + pwc_levels

  ! start = 20
  ! inc = 4
  ! start = start + 5

  level_loop: do k = 1, t_levels

    ! Mean layer temperature

    jobs = jobs + 1

    m = 1 + 2 * (k-1) + 1

    body(jobs,j_varno) = g_t
    body(jobs,j_vertco_type) = g_pressure
    body(jobs,j_press) = b2o_get_real(handle, 007004, rank=m+1)
    body(jobs,j_press_rl) = b2o_get_real(handle, 007004, rank=m)
    body(jobs,j_obsvalue) = b2o_get_real(handle, 012001, rank=k)

    rdbflag = 0
    call b2o_get_rdbflag(handle, 007004, 27, rdbflag, rank=m)
    call b2o_get_rdbflag(handle, 012001, 12, rdbflag, rank=k)
    body(jobs,j_rdbflag) = rdbflag

    ! Thickness

    jobs = jobs + 1

    body(jobs,j_varno) = g_dz
    body(jobs,j_vertco_type) = g_pressure
    body(jobs,j_press) = b2o_get_real(handle, 007004, rank=m+1)
    body(jobs,j_press_rl) = b2o_get_real(handle, 007004, rank=m)
    body(jobs,j_obsvalue) = -nvind
    body(jobs,j_rdbflag) = 0

  end do level_loop

  level_loop1: do k = 1, pwc_levels

    ! Precipitable water

    jobs = jobs + 1

    m = 1 + 2 * t_levels + 2 * (k-1) + 1

    body(jobs,j_varno) = g_pwc
    body(jobs,j_vertco_type) = g_pressure
    body(jobs,j_press) = b2o_get_real(handle, 007004, rank=m+1)
    body(jobs,j_press_rl) = b2o_get_real(handle, 007004, rank=m)
    body(jobs,j_obsvalue) = b2o_get_real(handle, 013016, rank=k)

    rdbflag = 0
    call b2o_get_rdbflag(handle, 007004, 27, rdbflag, rank=m+1)
    call b2o_get_rdbflag(handle, 013016, 12, rdbflag, rank=k)
    body(jobs,j_rdbflag) = rdbflag

  end do level_loop1

end do subset_loop

if (lhook) call dr_hook('b2o_convert_satem',1,zhook_handle)

end subroutine b2o_convert_satem
