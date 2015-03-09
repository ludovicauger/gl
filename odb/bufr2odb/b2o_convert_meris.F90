subroutine b2o_convert_meris(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: sat(:,:)

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int), parameter :: variables = 2

character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_meris',0,zhook_handle)

call b2o_reserve(handle, variables)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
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

  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = nvind
  hdr(iobs,i_numlev) = 1
  hdr(iobs,i_sensor) = b2o_get_int(handle, 002019)

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = 174
  sat(iobs,k_zenith) = b2o_get_real(handle, 010080)
  sat(iobs,k_azimuth) = b2o_get_real(handle, 027080)
  sat(iobs,k_solar_zenith) = b2o_get_real(handle, 007025)
  sat(iobs,k_solar_azimuth) = b2o_get_real(handle, 005022)

  if (.not.b2o_is_present(handle, 007004)) then
    call b2o_log(handle, B2O_WARNING, "There is no pressure vertical coordinate")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  ! Cloud optical thickness

  jobs = jobs + 1

  body(jobs,j_varno) = g_cod
  body(jobs,j_vertco_type) = g_pressure
  body(jobs,j_press) = b2o_get_real(handle, 007004)
  body(jobs,j_press_rl) = -nvind
  body(jobs,j_obsvalue) = b2o_get_real(handle, 013093)
     
  ! Total column water vapour

  jobs = jobs + 1

  body(jobs,j_varno) = g_pwc
  body(jobs,j_vertco_type) = g_pressure
  body(jobs,j_press) = b2o_get_real(handle, 007004, rank=2)
  body(jobs,j_press_rl) = b2o_get_real(handle, 007004, rank=3)
  body(jobs,j_obsvalue) = b2o_get_real(handle, 013095)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_meris',1,zhook_handle)

end subroutine b2o_convert_meris


