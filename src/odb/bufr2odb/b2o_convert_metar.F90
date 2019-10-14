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

real(kind=b2o_double) :: station_height

integer(kind=b2o_int), parameter :: n_variables = 8
integer(kind=b2o_int) :: report_rdbflag, datum_rdbflag
integer(kind=b2o_int) :: iobs, jobs

character(len=16) :: statid

<<<<<<< HEAD
real(kind=b2o_hookt) :: ZHOOK_HANDLE
=======
real(kind=b2o_double) :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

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

  call b2o_get_string(handle, "icaoLocationIndicator", statid)

  report_rdbflag = b2o_get_rdbflag(handle, "heightOfStation", 3, 0)

  hdr(iobs,hdr_date) = b2o_get_date(handle)
  hdr(iobs,hdr_time) = b2o_get_time(handle)
  hdr(iobs,hdr_lat) = b2o_get_lat(handle, report_rdbflag)
  hdr(iobs,hdr_lon) = b2o_get_lon(handle, report_rdbflag)
  hdr(iobs,hdr_report_rdbflag) = report_rdbflag
  hdr(iobs,hdr_statid) = transfer(statid,to_double)
  hdr(iobs,hdr_numlev) = 1

  station_height = b2o_get_real(handle, "heightOfStation")

  hdr(iobs,hdr_stalt) = station_height
  conv(iobs,conv_station_type) = b2o_get_real(handle, "stationType")

  datum_rdbflag = b2o_get_rdbflag(handle, "heightOfStation", 27, 0)

  ! Station level pressure

  call append("nonCoordinatePressure", g_ps)

  ! Temperature, dew point and (reserved) 2m relative humidity

  call append("airTemperature", g_t2m)
  call append("dewpointTemperature", g_td2m)
  call append("", g_rh2m)

  ! Wind direction, speed and (reserved) u/v components

  call append("windDirection", g_dd)
  call append("windSpeed", g_ff)
  call append("", g_u10m)
  call append("", g_v10m)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_metar',1,zhook_handle)

contains

<<<<<<< HEAD
subroutine set_variable(handle, descriptor, varno)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int) :: ppcode
    integer(kind=b2o_int) :: rdbflag
    real(kind=b2o_double) :: press
    real(kind=b2o_double) :: obsvalue
    real(kind=b2o_hookt) :: hook_handle
=======
subroutine append(key, varno)
>>>>>>> mf-CY46T1_bf.02

    character(len=*), intent(in) :: key
    integer(b2o_int), intent(in) :: varno

    jobs = jobs + 1

    body(jobs,body_varno) = varno
    body(jobs,body_vertco_type) = g_gpheight
    body(jobs,body_vertco_reference_1) = station_height
    body(jobs,body_datum_rdbflag) = b2o_get_rdbflag(handle, key, 12, datum_rdbflag)
    body(jobs,body_obsvalue) = b2o_get_real(handle, key)
    conv_body(jobs,conv_body_ppcode) = 1

    ! Pressure bias correction

    if (varno == g_ps) then
        if (b2o_is_defined(handle, "nonCoordinatePressure->differenceStatisticalValue")) then
            body(jobs,body_biascorr) = b2o_get_real(handle, "nonCoordinatePressure->differenceStatisticalValue", nesting=-1)
        end if
    end if

end subroutine

end subroutine b2o_convert_metar
