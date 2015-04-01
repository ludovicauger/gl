#include "b2o_debug.h"

subroutine b2o_convert_pilot(handle, status)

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
real(kind=b2o_double) :: lat2, lon2
real(kind=b2o_double) :: position_error_tolerance
real(kind=b2o_double) :: height_error_tolerance
real(kind=b2o_double) :: vertco

real(kind=b2o_double) :: stalt, stalt2
integer(kind=b2o_int) :: statid_aux, ios
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: last
integer(kind=b2o_int), parameter :: variables = 5
integer(kind=b2o_int) :: report_rdbflag, datum_rdbflag
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: levels
integer(kind=b2o_int) :: level_flags
integer(kind=b2o_int) :: d_vertco, vertco_type
integer(kind=b2o_int) :: d_levels
integer(kind=b2o_int) :: report_event1

character(len=16) :: statid
character(len=16) :: units

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_pilot',0,zhook_handle)

position_error_tolerance = handle%options%position_error_tolerance
height_error_tolerance = handle%options%height_error_tolerance

select case (handle%subtype)
case (91,92)   ; d_levels = 031001
case (112,113) ; d_levels = 031002
end select

levels = b2o_get_int(handle, d_levels)

if (levels <= 0 .or. levels == ODB_MISSING_INT) then
  call b2o_log(handle, B2O_WARNING, "Invalid number of levels")
  status = B2O_SKIP_MESSAGE
  if (lhook) call dr_hook("b2o_convert_pilot", 1, zhook_handle)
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
      call b2o_log(handle, B2O_WARNING, "Wrong station id")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    end if
  end if

  report_rdbflag = 0
  if (.not.b2o_get_datetime(handle, date, time)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  ! Some BUFR messages come with invalid location so we need a special
  ! treatment in those cases. We use supplementary latitude and longitude
  ! information provided at the end of the message (only available in
  ! local ECMWF templates).

  report_event1 = 0

  if (b2o_get_location(handle, lat, lon, report_rdbflag)) then
    if (b2o_get_location(handle, lat2, lon2, rank=2)) then
      if (any((/abs(lat-lat2), abs(lon-lon2)/) .gt. position_error_tolerance)) then
        call b2o_log(handle, B2O_DEBUG, "Station position incorrect: using rank=2 value")
        call b2o_set_bits(report_event1, 1, 22, 1)
        lat = lat2
        lon = lon2
      end if
    end if
  else if (b2o_get_location(handle, lat, lon, rank=2)) then
    call b2o_log(handle, B2O_DEBUG, "Station position missing: using rank=2 value")
    call b2o_set_bits(report_event1, 1, 22, 1)
  else
    call b2o_log(handle, B2O_WARNING, "Failed to convert location")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_rdbflag) = report_rdbflag
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = levels

  select case (handle%subtype)
  case (91,92) ; stalt = b2o_get_real(handle, 007001)
  case (113)   ; stalt = b2o_get_real(handle, 007030)
  case (112)

    stalt  = b2o_get_real(handle, 007030)
    stalt2 = b2o_get_real(handle, 007001)

    if (stalt == ODB_MISSING_REAL) then
      stalt = stalt2
      call b2o_set_bits(report_event1, 1, 21, 1)
      call b2o_log(handle, B2O_DEBUG, "Station altitude missing: using rank=2 value")
    else if (stalt2 /= ODB_MISSING_REAL) then
      if (abs(stalt-stalt2) > height_error_tolerance) then
        stalt = stalt2
        call b2o_set_bits(report_event1, 1, 21, 1)
        call b2o_log(handle, B2O_DEBUG, "Station altitude incorrect: using rank=2 value")
      end if
    end if

  end select

  hdr(iobs,i_stalt) = stalt
  hdr(iobs,i_report_event1) = report_event1

  conv(iobs,idx_conv%n_anemoht) = -nvind 
  conv(iobs,idx_conv%n_sonde_type) = b2o_get_real(handle, 002011)
  conv(iobs,idx_conv%n_baroht) = -nvind

  level_loop: do k = 1, levels

    ! Sounding level flags

    level_flags = b2o_get_sounding_level(handle, rank=k)

    ! Vertical coordinate (pressure or geopotential)

    if (b2o_which_present(handle, (/007004, 007009/), d_vertco, rank=k)) then

        select case (d_vertco)
        case(007004) ; vertco_type = g_pressure
        case(007009) ; vertco_type = g_gpheight
        case default
            call b2o_assert(.false.)
        end select

        datum_rdbflag = 0
        vertco = b2o_get_real(handle, d_vertco, rank=k)

        call b2o_get_rdbflag(handle, d_vertco, 27, datum_rdbflag, rank=k)
        call b2o_get_units(handle, d_vertco, units, rank=k)

        ! Convert geopotential height to geopotential

        if (trim(units) == "GPM" .and. vertco /= ODB_MISSING_REAL) then
            vertco = vertco * B2O_GRAVITY
        end if

    else
        call b2o_log(handle, B2O_ERROR, "Vertical coordinate descriptor not found")
        status = B2O_SKIP_MESSAGE
        exit level_loop
    end if

    ! Save geopotential (or missing value if not present)

    if (b2o_is_present(handle, 010003, rank=k)) then
        call convert(handle, 010003, g_z)
    else if (b2o_is_present(handle, 007009, rank=k)) then
        call convert(handle, 007009, g_z, scale_factor=B2O_GRAVITY)
    else
        call convert(handle, 0, g_z)
    end if

    ! Save wind direction, speed and (reserved) u/v components

    call convert(handle, 011001, g_dd)
    call convert(handle, 011002, g_ff)
    call convert(handle, 0, g_u)
    call convert(handle, 0, g_v)

  end do level_loop

end do subset_loop

if (lhook) call dr_hook('b2o_convert_pilot',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno, scale_factor)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double), intent(in), optional :: scale_factor
    integer(kind=b2o_int) :: rdbflag
    real(kind=b2o_double) :: obsvalue
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_convert_pilot:convert"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    jobs = jobs + 1

    rdbflag = datum_rdbflag ! from outer scope
    obsvalue = ODB_MISSING_REAL

    if (descriptor /= 0) then
        obsvalue = b2o_get_real(handle, descriptor, rank=k)
        if (present(scale_factor).and.(obsvalue /= ODB_MISSING_REAL)) then
            obsvalue = obsvalue * scale_factor
        end if
        call b2o_get_rdbflag(handle, descriptor, 12, rdbflag, rank=k)
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_rdbflag) = rdbflag
    body(jobs,j_vertco_type) = vertco_type ! from outer scope
    body(jobs,j_press) = vertco ! from outer scope
    body(jobs,j_press_rl) = ODB_MISSING_REAL
    body(jobs,j_obsvalue) = obsvalue
    conv_body(jobs,idx_conv_body%n_level) = level_flags ! from outer scope

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

end subroutine b2o_convert_pilot
