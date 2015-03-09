subroutine b2o_convert_metar(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: conv(:,:)
real(kind=b2o_double), pointer :: conv_body(:,:)
real(kind=b2o_double), pointer :: body(:,:)

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: i_bias
integer(kind=b2o_int), parameter :: n_variables = 8
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: start
integer(kind=b2o_int) :: time_period

character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_metar',0,zhook_handle)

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

  i_bias = b2o_find_group(handle, 225000, index=4, value=40)

  call b2o_get_string(handle, 001063, statid)

  rdbflag = 0
  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon, rdbflag)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if
  call b2o_get_rdbflag(handle, 007001, 3, rdbflag)

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_rdbflag) = rdbflag
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = 1

  if (b2o_is_present(handle, 007001)) then
    hdr(iobs,i_stalt) = b2o_get_real(handle, 007001)
  else
    hdr(iobs,i_stalt) = 0.0_b2o_double
  end if

  conv(iobs,idx_conv%n_anemoht) = -nvind
  conv(iobs,idx_conv%n_station_type) = b2o_get_real(handle, 002001) ! type of station

  ! Station level pressure

  jobs = jobs + 1

  rdbflag = 0
  if (b2o_is_present(handle, 007001)) then
    body(jobs,j_press) = b2o_get_real(handle, 007001)
    call b2o_get_rdbflag(handle, 007001, 27, rdbflag)
  else
    body(jobs,j_press) = 0.0_b2o_double
  end if

  call b2o_get_rdbflag(handle, 010004, 12, rdbflag)

  body(jobs,j_varno) = g_ps
  body(jobs,j_vertco_type) = g_gpheight
  body(jobs,j_rdbflag) = rdbflag
  body(jobs,j_press_rl) = -nvind
  body(jobs,j_obsvalue) = b2o_get_real(handle, 010004)
  conv_body(jobs,idx_conv_body%n_ppcode) = 1

  if (i_bias /= 0) then
     body(jobs,j_biascorr) = b2o_get_real(handle, 010004, group=i_bias) ! add bias correction
  else
     body(jobs,j_biascorr) = -nvind
  end if

  ! Temperature, dew point and (reserved) relative humidity at 2m

  call set_variable(handle, 012001, g_t2m) 
  call set_variable(handle, 012003, g_td2m) 
  call set_variable(handle, 0, g_rh2m) 

  ! Wind direction, speed and (reserved) u/v components

  call set_variable(handle, 011001, g_dd)
  call set_variable(handle, 011002, g_ff)
  call set_variable(handle, 0, g_u10m) 
  call set_variable(handle, 0, g_v10m) 

end do subset_loop

if (lhook) call dr_hook('b2o_convert_metar',1,zhook_handle)

contains

subroutine set_variable(handle, descriptor, varno)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int) :: ppcode
    integer(kind=b2o_int) :: rdbflag
    real(kind=b2o_double) :: press
    real(kind=b2o_double) :: obsvalue
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook("b2o_convert_metar:set_variable", 0, hook_handle)

    ppcode = 0
    rdbflag = 0
    press = 0.0_b2o_double
    obsvalue = -nvind

    jobs = jobs + 1

    if (b2o_is_present(handle, 007001)) then
      call b2o_get_rdbflag(handle, 007001, 27, rdbflag)
      press = b2o_get_real(handle, 007001)
      ppcode = 1
    end if

    if (descriptor /= 0) then
        call b2o_get_rdbflag(handle, descriptor, 12, rdbflag)
        obsvalue = b2o_get_real(handle, descriptor)
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_gpheight
    body(jobs,j_press) = press
    body(jobs,j_rdbflag) = rdbflag
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = obsvalue
    conv_body(jobs,idx_conv_body%n_ppcode) = ppcode

    if (lhook) call dr_hook("b2o_convert_metar:set_variable", 1, hook_handle)

end subroutine

end subroutine b2o_convert_metar
