subroutine b2o_convert_rain_rates(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: body(:,:)

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: n_variables
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: time_period
integer(kind=b2o_int) :: retrtype

character(len=8) :: station_id, radar_composite_name

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_rain_rates',0,zhook_handle)

n_variables=2

call b2o_reserve(handle, n_variables)

hdr => b2o_use_table(handle, "hdr")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  call b2o_get_string(handle, 001015, station_id)
  call b2o_get_string(handle, 001220, radar_composite_name)

  retrtype = ODB_MISSING_INT
  if (radar_composite_name == "STAGE IV") retrtype = 1
  if (radar_composite_name == "OPERA")    retrtype = 2

  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_distribtype) = 1 ! distribute on model grid
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_retrtype) = retrtype
  hdr(iobs,i_source) = transfer(radar_composite_name, to_double)
  hdr(iobs,i_statid) = transfer(station_id, to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = 1

  if (b2o_is_present(handle, 007001)) then
    hdr(iobs,i_stalt) = b2o_get_real(handle, 007001)
  else
    hdr(iobs,i_stalt) = 0.0_JPRB
  end if

  ! Radar rain rates in m/s

  jobs = jobs + 1

  body(jobs,j_varno) = g_prc
  body(jobs,j_vertco_type) = g_gpheight

  if (b2o_is_present(handle, 007001)) then
    body(jobs,j_press) = b2o_get_real(handle, 007001)
  else
    body(jobs,j_press) = 0.0_JPRB
  end if

  body(jobs,j_press_rl) = -nvind
  body(jobs,j_obsvalue) = b2o_get_real(handle, 021036)

  ! Add ln (RR(mm/h) + repslog) ; repslog = 1.0 

  jobs = jobs + 1

  body(jobs,j_varno) = g_lnprc
  body(jobs,j_vertco_type) = g_gpheight

  if (b2o_is_present(handle, 007001)) then
    body(jobs,j_press) = b2o_get_real(handle, 007001)
  else
    body(jobs,j_press) = 0.0_JPRB
  end if

  body(jobs,j_press_rl) = -nvind

  if (.not.b2o_is_missing(handle, 021036)) then
     body(jobs,j_obsvalue) = DLOG(b2o_get_real(handle, 021036) * 3.6_JPRB * 1.0e6_JPRB + 1._JPRB)
  else
     body(jobs,j_obsvalue) = -nvind
  end if

end do subset_loop

if (lhook) call dr_hook('b2o_convert_rain_rates',1,zhook_handle)

end subroutine b2o_convert_rain_rates
