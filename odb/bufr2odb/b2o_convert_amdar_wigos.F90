subroutine b2o_convert_amdar_wigos(handle, status)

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
integer(kind=b2o_int) :: n_variables
integer(kind=b2o_int) :: iobs, jobs
real(kind=b2o_double) :: level

character(len=8) :: statid
character(len=64) :: message

real(kind=b2o_double) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_amdar_wigos',0,zhook_handle)

n_variables = 9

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

  ! Extract registration number or flight number

  call b2o_get_string(handle, 001008, statid)
  if (len_trim(statid) == 0) then
    call b2o_get_string(handle, 001006, statid)
  end if

  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid, to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = 1

  conv(iobs,idx_conv%n_flight_phase) = b2o_get_int(handle, 008009)

  level = b2o_get_real(handle, 007010)

  call convert(handle, 011001, g_dd)
  call convert(handle, 011002, g_ff)
  call convert(handle,      0, g_u)
  call convert(handle,      0, g_v)
  call convert(handle, 012101, g_t)
  call convert(handle, 013002, g_humidity_mixing_ratio)
  call convert(handle, 013003, g_rh)
  call convert(handle,      0, g_q)
  call convert(handle, 011037, g_turbulence_index)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_amdar_wigos',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double) :: obsvalue

    jobs = jobs + 1

    obsvalue = b2o_get_real(handle, descriptor)

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_gpheight
    body(jobs,j_press) = level ! from outer scope
    body(jobs,j_obsvalue) = obsvalue

end subroutine

end subroutine b2o_convert_amdar_wigos
