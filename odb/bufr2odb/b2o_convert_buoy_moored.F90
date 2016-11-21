subroutine b2o_convert_buoy_moored(handle, status)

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

integer(kind=b2o_int) :: ios
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: g_bias
integer(kind=b2o_int) :: descriptor
integer(kind=b2o_int) :: n_variables
integer(kind=b2o_int) :: iobs, jobs
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_buoy_moored',0,zhook_handle)

n_variables = 11

call b2o_reserve(handle, n_variables)

hdr => b2o_use_table(handle, "hdr")
conv => b2o_use_table(handle, "conv")
conv_body => b2o_use_table(handle, "conv_body")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  g_bias = b2o_find_group(handle, 225000, index=4, value=40, last=.true.)

  if (b2o_is_missing(handle, 001087)) then
     call b2o_log(handle, B2O_WARNING, "Buoy identifier not found")
     status = B2O_SKIP_MESSAGE
     exit subset_loop
  end if

  statid = ''
  write (statid, '(i7.7)', iostat=ios) b2o_get_int(handle, 001087)

  if (ios /= 0) then
    call b2o_log(handle, B2O_WARNING, "Failed writing buoy identifier")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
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
  hdr(iobs,i_numlev) = 1
  hdr(iobs,i_stalt) = 0_B2O_DOUBLE

  conv(iobs,idx_conv%n_anemoht) = b2o_get_real(handle, 007033, rank=2)

  ! Station level pressure, MSL pressure and (reserved) geopotential

  call set_variable(handle, 010004, g_ps, ppcode=1)
  call set_variable(handle, 010051, g_ps, ppcode=0)
  call set_variable(handle, 0, g_z)

  ! Temperature, dew point and (reserved) relative humidity at 2m

  call set_variable(handle, 012101, g_t2m)
  call set_variable(handle, 012103, g_td2m)
  call set_variable(handle, 0, g_rh2m)

  ! Wind direction, speed and (reserved) 10m u/v components

  call set_variable(handle, 011001, g_dd)
  call set_variable(handle, 011002, g_ff)
  call set_variable(handle, 0, g_u10m)
  call set_variable(handle, 0, g_v10m)

  ! Sea water temperature

  call set_variable(handle, 022049, g_tsts)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_buoy_moored',1,zhook_handle)

contains

subroutine set_variable(handle, descriptor, varno, ppcode)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int), intent(in), optional :: ppcode
    integer(kind=b2o_int) :: ppcode_
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook("b2o_convert_buoy_moored:set_variable", 0, hook_handle)

    jobs = jobs + 1

    ppcode_ = 0
    if (present(ppcode)) ppcode_ = ppcode

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_gpheight
    body(jobs,j_press) = 0_B2O_DOUBLE
    body(jobs,j_obsvalue) = b2o_get_real(handle, descriptor)
    body(jobs,j_biascorr) = b2o_get_real(handle, descriptor, group=g_bias)
    conv_body(jobs,idx_conv_body%n_ppcode) = ppcode_

    if (lhook) call dr_hook("b2o_convert_buoy_moored:set_variable", 1, hook_handle)

end subroutine

end subroutine b2o_convert_buoy_moored
