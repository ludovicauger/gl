subroutine b2o_convert_paob(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: conv(:,:)
real(kind=b2o_double), pointer :: conv_body(:,:)

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int) :: date, time
integer(kind=b2o_int), parameter :: n_variables=3
integer(kind=b2o_int) :: report_rdbflag, datum_rdbflag
integer(kind=b2o_int) :: iobs, jobs

character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_paob',0,zhook_handle)

call b2o_reserve(handle, n_variables)

hdr => b2o_use_table(handle, "hdr")
conv => b2o_use_table(handle, "conv")
conv_body => b2o_use_table(handle, "conv_body")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while(b2o_next_subset(handle))

  iobs = iobs + 1

  statid='PAOB'

  report_rdbflag = 0
  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon, report_rdbflag)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_rdbflag) = report_rdbflag
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = 1

  ! MSL pressure

  jobs = jobs + 1

  body(jobs,j_varno) = g_ps
  body(jobs,j_vertco_type) = g_gpheight
  body(jobs,j_press) = 0.0_b2o_double            ! sea surface
  body(jobs,j_press_rl) = -nvind
  body(jobs,j_obsvalue) = b2o_get_real(handle, 010051)

  ! Geopotential (reserved)

  jobs = jobs + 1

  body(jobs,j_varno) = g_z
  body(jobs,j_vertco_type) = g_gpheight
  body(jobs,j_press) = 0.0_b2o_double            ! sea surface
  body(jobs,j_press_rl) = -nvind
  body(jobs,j_obsvalue) = -nvind

  ! Virtual temperature

  jobs = jobs + 1

  body(jobs,j_varno) = g_vt
  if (b2o_is_present(handle, 007004)) then
    body(jobs,j_vertco_type) = g_pressure
    body(jobs,j_press) = b2o_get_real(handle, 007004, rank=1)
    body(jobs,j_press_rl) = b2o_get_real(handle, 007004, rank=2)
  else
    call b2o_log(handle, B2O_WARNING, "Pressure layer not found")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  datum_rdbflag = 0
  call b2o_get_rdbflag(handle, 012007, 27, datum_rdbflag)

  body(jobs,j_rdbflag) = datum_rdbflag
  body(jobs,j_obsvalue) = b2o_get_real(handle, 012007)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_paob',1,zhook_handle)

end subroutine b2o_convert_paob
