subroutine b2o_convert_temp(handle, status)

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

integer(kind=b2o_int) :: statid_aux, ios
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: last
integer(kind=b2o_int), parameter :: variables = 9
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs, k, g
integer(kind=b2o_int) :: levels
integer(kind=b2o_int) :: level_flags
character(len=16) :: statid
real(kind=b2o_double) :: v

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_temp',0,zhook_handle)

levels = b2o_get_int(handle, 031001)

if (levels <= 0 .or. levels == ODB_MISSING_INT) then
  call b2o_log(handle, B2O_WARNING, "Invalid number of levels")
  status = B2O_SKIP_MESSAGE
  if (lhook) call dr_hook("b2o_convert_temp", 1, zhook_handle)
  return
end if

call b2o_reserve(handle, variables * levels)

hdr => b2o_use_table(handle, "hdr")
conv => b2o_use_table(handle, "conv")
conv_body => b2o_use_table(handle, "conv_body")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001001)) then
!        Check for missing block and station number
    if (b2o_any_missing(handle, (/001001, 001002/))) then
      call b2o_log(handle, B2O_WARNING, "Missing block or station number")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    else if (b2o_get_real(handle, 001001) > 99. .or. b2o_get_real(handle, 001002) > 999.) then
      call b2o_log(handle, B2O_WARNING, "Block/station number greater than 99/999")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    end if
    statid_aux = b2o_get_int(handle, 001001) * 1000 + b2o_get_int(handle, 001002)
    write(statid,'(i5.5)',iostat=ios) statid_aux
    if (ios /= 0) then
      call b2o_log(handle, B2O_WARNING, "Invalid format of station identifier")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    end if
  else if (b2o_is_present(handle, 001011)) then ! ship temp
    call b2o_get_string(handle, 001011, statid)
  else if (b2o_is_present(handle, 001194)) then ! drop sonde
    call b2o_get_string(handle, 001194, statid)
  end if

  call b2o_log(handle, B2O_DEBUG, "Converting radiosonde '" // trim(statid) // "'")

  rdbflag=0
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
  hdr(iobs,i_stalt) = b2o_get_real(handle, 007001)
  hdr(iobs,i_numlev) = levels

  conv(iobs,idx_conv%n_anemoht) = ODB_MISSING_REAL
  conv(iobs,idx_conv%n_baroht) = ODB_MISSING_REAL
  conv(iobs,idx_conv%n_sonde_type) = b2o_get_real(handle, 002011)

  level_loop: do k = 1, levels

    level_flags = b2o_get_sounding_level(handle, rank=k)

    ! Geopotential

    v = b2o_get_real(handle, 010003, rank=k)
    g = b2o_find_group(handle, 223000)

    if (g == 3) then
      if (.not.b2o_is_missing(handle, 010003, rank=k, group=g)) then
        v = b2o_get_real(handle, 010003, rank=k, group=g)
      end if
    end if

    call convert(handle, 010003, g_z, obsvalue=v)

    ! Temperature, dew point and (reserved) relative and specific humidity

    call convert(handle, 012001, g_t)
    call convert(handle, 012003, g_td)
    call convert(handle, 0, g_rh)
    call convert(handle, 0, g_q)

    ! Wind direction, speed and (reserved) u/v components

    call convert(handle, 011001, g_dd)
    call convert(handle, 011002, g_ff)
    call convert(handle, 0, g_u)
    call convert(handle, 0, g_v)

  end do level_loop

end do subset_loop

if (lhook) call dr_hook('b2o_convert_temp',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno, obsvalue)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double), intent(in), optional :: obsvalue
    integer(kind=b2o_int) :: rdbflag
    real(kind=b2o_double) :: obsvalue_
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook("b2o_convert_temp:convert", 0, hook_handle)

    jobs = jobs + 1

    rdbflag = 0
    obsvalue_ = ODB_MISSING_REAL

    if (b2o_is_present(handle, 007004, rank=k)) then
        body(jobs,j_vertco_type) = g_pressure
        body(jobs,j_press) = b2o_get_real(handle, 007004, rank=k)
        call b2o_get_rdbflag(handle, 007004, 27, rdbflag, rank=k)
    end if

    if (descriptor /= 0) then
        call b2o_get_rdbflag(handle, descriptor, 12, rdbflag, rank=k)
        if (present(obsvalue)) then
            obsvalue_ = obsvalue
        else
            obsvalue_ = b2o_get_real(handle, descriptor, rank=k)
        end if
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_rdbflag) = rdbflag
    body(jobs,j_press_rl) = ODB_MISSING_REAL
    body(jobs,j_obsvalue) = obsvalue_
    conv_body(jobs,idx_conv_body%n_level) = level_flags ! from outer scope

    if (lhook) call dr_hook("b2o_convert_temp:convert", 1, hook_handle)

end subroutine

end subroutine b2o_convert_temp
