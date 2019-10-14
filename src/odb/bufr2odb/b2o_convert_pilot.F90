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
real(kind=b2o_double) :: pressure, geopotential

real(kind=b2o_double) :: stalt, stalt2
integer(kind=b2o_int), parameter :: n_variables = 5
integer(kind=b2o_int) :: report_rdbflag, datum_rdbflag
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: n_levels
integer(kind=b2o_int) :: level_flags
integer(kind=b2o_int) :: vertco_type
integer(kind=b2o_int) :: report_event1
integer(kind=b2o_int) :: significance

character(len=64) :: k_vertco, k_levels, k_significance

<<<<<<< HEAD
real(kind=b2o_hookt) :: ZHOOK_HANDLE
=======
logical :: is_tac

real(kind=b2o_double) :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_pilot',0,zhook_handle)

position_error_tolerance = handle%options%position_error_tolerance
height_error_tolerance = handle%options%height_error_tolerance

select case (handle%subtype)
case (91,92)
  k_levels = "delayedDescriptorReplicationFactor"
  k_significance = "verticalSoundingSignificance"
  is_tac = .true.
case (112,113)
  k_levels = "extendedDelayedDescriptorReplicationFactor"
  k_significance = "extendedVerticalSoundingSignificance"
  is_tac = .false.
end select

n_levels = b2o_get_int(handle, k_levels)

if (n_levels <= 0 .or. n_levels == ODB_MISSING_INT) then
  call b2o_log(handle, B2O_WARNING, "Invalid number of levels")
  status = B2O_SKIP_MESSAGE
  if (lhook) call dr_hook("b2o_convert_pilot", 1, zhook_handle)
  return
end if

call b2o_reserve(handle, n_variables * n_levels)

hdr => b2o_use_table(handle, "hdr")
conv => b2o_use_table(handle, "conv")
conv_body => b2o_use_table(handle, "conv_body")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  report_rdbflag = 0
  report_event1 = 0

  lat = b2o_get_lat(handle, report_rdbflag)
  lon = b2o_get_lon(handle, report_rdbflag)

  ! Some BUFR messages come with invalid location so we need a special
  ! treatment in those cases. We use supplementary latitude and longitude
  ! information provided at the end of the message (only available in
  ! local ECMWF templates).

  if (.not.is_tac) then
    lat2 = b2o_get_lat(handle, rank=2)
    lon2 = b2o_get_lon(handle, rank=2)
    if (any((/lat, lon/) .eq. ODB_MISSING_REAL)) then
      call b2o_log(handle, B2O_DEBUG, "Station position missing: using rank=2 value")
      report_event1 = b2o_set_bits(1, 22, 1, report_event1)
      lat = lat2
      lon = lon2
    else if (all((/lat2, lon2/) .ne. ODB_MISSING_REAL)) then
      if (any((/abs(lat-lat2), abs(lon-lon2)/) .gt. position_error_tolerance)) then
        call b2o_log(handle, B2O_DEBUG, "Station position incorrect: using rank=2 value")
        report_event1 = b2o_set_bits(1, 22, 1, report_event1)
        lat = lat2
        lon = lon2
      end if
    end if
  end if

  hdr(iobs,hdr_date) = b2o_get_date(handle)
  hdr(iobs,hdr_time) = b2o_get_time(handle)
  hdr(iobs,hdr_report_rdbflag) = report_rdbflag
  hdr(iobs,hdr_statid) = transfer(b2o_get_station_id(handle, status), to_double)
  if (status /= B2O_SUCCESS) exit subset_loop
  hdr(iobs,hdr_lat) = lat
  hdr(iobs,hdr_lon) = lon
  hdr(iobs,hdr_numlev) = n_levels

  select case (handle%subtype)
  case (91,92) ; stalt = b2o_get_real(handle, "heightOfStation")
  case (113)   ; stalt = b2o_get_real(handle, "heightOfStationGroundAboveMeanSeaLevel")
  case (112)

    stalt  = b2o_get_real(handle, "heightOfStationGroundAboveMeanSeaLevel")
    stalt2 = b2o_get_real_if_defined(handle, "heightOfStation")

    if (stalt == ODB_MISSING_REAL) then
      stalt = stalt2
      report_event1 = b2o_set_bits(1, 21, 1, report_event1)
      call b2o_log(handle, B2O_DEBUG, "Station altitude missing: using rank=2 value")
    else if (stalt2 /= ODB_MISSING_REAL) then
      if (abs(stalt-stalt2) > height_error_tolerance) then
        stalt = stalt2
        report_event1 = b2o_set_bits(1, 21, 1, report_event1)
        call b2o_log(handle, B2O_DEBUG, "Station altitude incorrect: using rank=2 value")
      end if
    end if

  end select

  hdr(iobs,hdr_stalt) = stalt
  hdr(iobs,hdr_report_event1) = report_event1

  conv(iobs,conv_sonde_type) = b2o_get_real(handle, "radiosondeType")

  ! Vertical coordinate (pressure or geopotential)

  if (.not.b2o_which_defined(handle, (/"pressure          ", "geopotentialHeight"/), k_vertco)) then
    call b2o_log(handle, B2O_ERROR, "Vertical coordinate not found")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  level_loop: do k = 1, n_levels

    vertco = b2o_get_real(handle, k_vertco, rank=k)
    datum_rdbflag = b2o_get_rdbflag(handle, k_vertco, 27, 0, rank=k)

    select case (k_vertco)
    case("pressure") ! template BUFR-309050, TAC-301001
      vertco_type = g_pressure
      pressure = vertco
      if (pressure == ODB_MISSING_REAL) then
        geopotential = b2o_get_real_if_defined(handle, "nonCoordinateGeopotential", rank=k)
        if (geopotential /= ODB_MISSING_REAL) then
          pressure = b2o_compute_pressure(geopotential / B2O_GRAVITY) * 100.d0
        end if
      end if
    case("geopotentialHeight") ! template BUFR-309051
      vertco_type = g_gpheight
      pressure = ODB_MISSING_REAL
      if (vertco /= ODB_MISSING_REAL) then
        pressure = b2o_compute_pressure(vertco) * 100.d0
        vertco = vertco * B2O_GRAVITY ! convert geopotential height to geopotential
      end if
    case default
      call b2o_assert(.false.)
    end select

    ! Sounding level flags

    significance = b2o_get_int(handle, k_significance, rank=k)
    select case (is_tac)
    case (.true.)  ; level_flags = b2o_flag_8001(pressure, significance)
    case (.false.) ; level_flags = b2o_flag_8042(pressure, significance)
    end select

    ! Geopotential (or missing value if not present)

    if (b2o_is_defined(handle, "nonCoordinateGeopotential", rank=k)) then
        call append("nonCoordinateGeopotential", g_z)
    else if (b2o_is_defined(handle, "geopotentialHeight", rank=k)) then
        call append("geopotentialHeight", g_z, scale_factor=B2O_GRAVITY)
    else
        call append("", g_z)
    end if

    ! Wind direction, speed and (reserved) u/v components

    call append("windDirection", g_dd)
    call append("windSpeed", g_ff)
    call append("", g_u)
    call append("", g_v)

  end do level_loop

end do subset_loop

if (lhook) call dr_hook('b2o_convert_pilot',1,zhook_handle)

contains

subroutine append(key, varno, scale_factor)

<<<<<<< HEAD
    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double), intent(in), optional :: scale_factor
    integer(kind=b2o_int) :: rdbflag
    real(kind=b2o_double) :: obsvalue
    real(kind=b2o_hookt) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_convert_pilot:convert"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)
=======
    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in) :: varno
    real(b2o_double), intent(in), optional :: scale_factor
    real(b2o_double) :: obsvalue
>>>>>>> mf-CY46T1_bf.02

    jobs = jobs + 1

    obsvalue = b2o_get_real(handle, key, rank=k)
    if (present(scale_factor).and.(obsvalue /= ODB_MISSING_REAL)) then
        obsvalue = obsvalue * scale_factor
    end if

    body(jobs,body_varno) = varno
    body(jobs,body_datum_rdbflag) = b2o_get_rdbflag(handle, key, 12, datum_rdbflag, rank=k)
    body(jobs,body_vertco_type) = vertco_type
    body(jobs,body_vertco_reference_1) = vertco
    body(jobs,body_obsvalue) = obsvalue
    conv_body(jobs,conv_body_level) = level_flags

end subroutine

end subroutine b2o_convert_pilot
