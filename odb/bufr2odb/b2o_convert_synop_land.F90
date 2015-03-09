subroutine b2o_convert_synop_land(handle, status)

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
real(kind=b2o_double) :: stalt, stalt2
real(kind=b2o_double) :: press
real(kind=b2o_double) :: position_error_tolerance
real(kind=b2o_double) :: height_error_tolerance
real(kind=b2o_double) :: z, p

integer(kind=b2o_int) :: iz
integer(kind=b2o_int) :: statid_aux, ios
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: i_bias
integer(kind=b2o_int) :: descriptor
integer(kind=b2o_int) :: d_stalt, d_z, d_t2m, d_td2m, d_dd, d_ff
integer(kind=b2o_int) :: varno
integer(kind=b2o_int) :: n_variables
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: ippcode
integer(kind=b2o_int) :: report_event1
real(kind=b2o_double) :: time_period
character(len=16) :: statid
character(len=24) :: units
logical :: is_high_station

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_synop_land',0,zhook_handle)

position_error_tolerance = handle%options%position_error_tolerance
height_error_tolerance = handle%options%height_error_tolerance

select case (handle%subtype)
case (178) ! 1-hourly SYNOP
    n_variables = 23 ! no low/middle/high clouds
case default
    n_variables = 26
end select

call b2o_reserve(handle, n_variables)

hdr => b2o_use_table(handle, "hdr")
conv => b2o_use_table(handle, "conv")
conv_body => b2o_use_table(handle, "conv_body")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  ! Resolve template dependent descriptors

  status = B2O_SUCCESS
  report_event1 = 0

  if (b2o_is_present(handle, 007030)) then ! new (BUFR) template

    d_stalt = 007030

    stalt  = b2o_get_real(handle, 007030)
    stalt2 = b2o_get_real(handle, 007001)

    if (stalt == ODB_MISSING_REAL .and. stalt2 /= ODB_MISSING_REAL) then
      d_stalt = 007001
      call b2o_set_bits(report_event1, 1, 21, 1)
      call b2o_log(handle, B2O_DEBUG, "Station altitude missing: using rank=2 value")
    else if (stalt2 /= ODB_MISSING_REAL) then
      if (abs(stalt-stalt2) > height_error_tolerance) then
        d_stalt = 007001
        call b2o_set_bits(report_event1, 1, 21, 1)
        call b2o_log(handle, B2O_DEBUG, "Station altitude incorrect: using rank=2 value")
      end if
    end if

  else if (b2o_is_present(handle, 007001)) then ! old (TAC) template
    d_stalt = 007001
  else
    call b2o_log(handle, B2O_ERROR, "Could not resolve 'stalt' descriptor")
    status = -1
  end if

  if (.not.b2o_which_present(handle, (/010003, 010009/), d_z)) then
    d_z = 010003 ! NOTE: in the old (TAC) template, geopotential is not always present
  end if

  if (.not.b2o_which_present(handle, (/012004, 012101/), d_t2m)) then
    call b2o_log(handle, B2O_ERROR, "Could not resolve 't2m' descriptor")
    status = -1
  end if

  if (.not.b2o_which_present(handle, (/012006, 012103/), d_td2m)) then
    call b2o_log(handle, B2O_ERROR, "Could not resolve 'td2m' descriptor")
    status = -1
  end if

  if (.not.b2o_which_present(handle, (/011011, 011001/), d_dd)) then
    call b2o_log(handle, B2O_ERROR, "Could not resolve 'dd' descriptor")
    status = -1
  end if

  if (.not.b2o_which_present(handle, (/011012, 011002/), d_ff)) then
    call b2o_log(handle, B2O_ERROR, "Could not resolve 'ff' descriptor")
    status = -1
  end if

  if (status /= B2O_SUCCESS) then
    if (lhook) call dr_hook('b2o_convert_synop_land', 1, zhook_handle)
    call b2o_exit(2)
  end if

  iobs = iobs + 1

  ! Find index to bias column

  i_bias = b2o_find_group(handle, 225000, index=4, value=40)

  statid = ' '
  if (b2o_any_missing(handle, (/001001, 001002/))) then
    call b2o_log(handle, B2O_WARNING, "Missing block and station number found")
     status = B2O_SKIP_MESSAGE
    exit subset_loop
  else if(b2o_get_real(handle, 001001) > 99. .or. b2o_get_real(handle, 001002) > 999.) then
    call b2o_log(handle, B2O_WARNING, "Block number greater than 99/999")
     status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  statid_aux = b2o_get_int(handle, 001001) * 1000 + b2o_get_int(handle, 001002)
  write(statid,'(i5.5)',iostat=ios) statid_aux
  if (ios /= 0) then
    call b2o_log(handle, B2O_WARNING, "Internal write error")
     status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  rdbflag = 0
  if (.not.b2o_get_datetime(handle, date, time)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  ! Some BUFR messages come with invalid location so we need a special
  ! treatment in those cases. We use supplementary latitude and longitude
  ! information provided at the end of the message (only available in
  ! local ECMWF templates).

  if (b2o_get_location(handle, lat, lon, rdbflag)) then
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
    call b2o_log(handle, B2O_WARNING, "Failed to extract location")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  ! Extract station altitude quality flag (only present in old TAC template)
  call b2o_get_rdbflag(handle, d_stalt, 3, rdbflag)

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_rdbflag) = rdbflag
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = 1
  hdr(iobs,i_stalt) = b2o_get_real(handle, d_stalt)
  hdr(iobs,i_report_event1) = report_event1

  conv(iobs,idx_conv%n_anemoht) = -nvind
  conv(iobs,idx_conv%n_baroht) = b2o_get_real(handle, 007031)
  conv(iobs,idx_conv%n_station_type) = b2o_get_real(handle, 002001)

  ! Station level pressure

  call set_variable(handle, 010004, g_ps, ppcode=1, has_bias=.true.)

  ! Distinguish between high-level stations (with reduced pressure) and
  ! low-level (with MSL pressure).

  select case (handle%subtype)
  case (1,3,9) ! old TAC template
    is_high_station = b2o_is_present(handle, 007004)
  case default ! new BUFR template
    is_high_station = .not.b2o_is_missing(handle, 007004)
  end select

  if (is_high_station) then

    ! High-level station 
    ! Pressure level to which pressure is reduced

    if (b2o_is_present(handle, d_stalt)) then
      z = b2o_get_real(handle, d_z)
      call b2o_get_units(handle, d_z, units)
      if (trim(units) == "GPM" .and. z /= ODB_MISSING_REAL) z = z * B2O_GRAVITY
      select case (nint(z / B2O_GRAVITY))
      case (500)   ; ippcode = 4
      case (1000)  ; ippcode = 5
      case (2000)  ; ippcode = 6
      case (3000)  ; ippcode = 7
      case (4000)  ; ippcode = 8
      case default ; ippcode = nvind
      end select
    else
      z = 0._B2O_DOUBLE
      ippcode = 0
    end if

    call set_variable(handle, 007004, g_ps, press=z, ppcode=ippcode) 

    ! Geopotential

    if (b2o_is_present(handle, d_stalt)) then
      p = b2o_get_real(handle, 007004)
      select case (nint(p))
      case (100000) ; ippcode=10
      case (92500)  ; ippcode=12
      case (85000)  ; ippcode=2
      case (70000)  ; ippcode=3
      case (50000)  ; ippcode=11
      case (90000)  ; ippcode=9
      case default  ; ippcode=nvind
      end select
    else
      p = b2o_get_real(handle, d_stalt)
      ippcode=0
    end if

    call set_variable(handle, d_z, g_z, vertco=g_pressure, press=p, ppcode=ippcode)

  else
    ! Low-level station 
    ! MSL pressure and (reserved) geopotential

    call set_variable(handle, 010051, g_ps, press=0.0_B2O_DOUBLE, ppcode=0, has_bias=.true.)
    call set_variable(handle, 0, g_z)

  end if

  ! Pressure tendency (3 hours)

  call set_variable(handle, 010061, g_ptend)

  ! Temperature, dew point and (reserved) relative humidity at 2m

  call set_variable(handle, d_t2m, g_t2m)
  call set_variable(handle, d_td2m, g_td2m)
  call set_variable(handle, 0, g_rh2m)

  ! Wind direction, speed and (reserved) u/v components at 10m

  call set_variable(handle, d_dd, g_dd)
  call set_variable(handle, d_ff, g_ff)
  call set_variable(handle, 0, g_u10m)
  call set_variable(handle, 0, g_v10m)

  ! Rain amount and time period

  descriptor = 0
  time_period = -nvind

  if (b2o_is_present(handle, 013019)) then
    descriptor = 013019
    time_period = 1
  else if (b2o_is_present(handle, 013020)) then
    descriptor = 013020
    time_period = 3
  else if (b2o_is_present(handle, 013021)) then
    descriptor = 013021
    time_period = 6
  else if (b2o_is_present(handle, 013022)) then
    descriptor = 013022
    time_period = 12
  else if (b2o_is_present(handle, 013023)) then
    descriptor = 013023
    time_period = 24
  end if

  if (descriptor == 0) then 
    if (b2o_is_present(handle, 013011)) then
      descriptor = 013011
      call b2o_get_units(handle, 013011, units, -1)
      time_period = b2o_get_real(handle, 013011, -1)
      if (time_period /= -nvind) then
        time_period = abs(time_period)
        if (trim(units) == "MIN" .or. trim(units) == "MINUTE") then
          time_period = time_period / 60 
        else if (trim(units) /= "H" .and. trim(units) /= "HOUR") then
          call b2o_log(handle, B2O_WARNING, "Unexpected time period units: " // trim(units))
          descriptor = 0
          time_period = -nvind
        end if
      end if
    else
      call b2o_log(handle, B2O_WARNING, "Rain amount not found in SYNOP message")
    end if
  end if

  call set_variable(handle, descriptor, g_rr) 
  call set_variable(handle, 0, g_trtr, obsvalue=time_period)

  ! Snow depth and (reserved) snow fall

  call set_variable(handle, 013013, g_sdepth)
  call set_variable(handle, 0, g_sfall)

  call set_variable(handle, 010063, g_cpt) ! Characteristics of pressure change
  call set_variable(handle, 020001, g_vv)  ! Visibility
  call set_variable(handle, 020003, g_ww)  ! Present weather
  call set_variable(handle, 020004, g_w)   ! Past weather 1
  call set_variable(handle, 020005, g_w2)  ! Past weather 2
  call set_variable(handle, 020010, g_n)   ! Cloud cover total
  call set_variable(handle, 020011, g_nn)  ! Cloud amount

  ! Cloud type
  ! Note: Ignore in case of 1-hourly SYNOP due to differences in BUFR template

  if (handle%subtype /= 178) then
    do iz = 0, 2
      if (iz == 0) varno = g_cl
      if (iz == 1) varno = g_cm
      if (iz == 2) varno = g_ch
      call set_variable(handle, 020012, varno, offset=iz)
    end do
  end if

  call set_variable(handle, 020013, g_nh) ! Cloud base height

end do subset_loop

if (lhook) call dr_hook('b2o_convert_synop_land',1,zhook_handle)

contains

subroutine set_variable(handle, descriptor, varno, obsvalue, vertco, press, ppcode, has_bias, offset)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double), intent(in), optional :: obsvalue
    integer(kind=b2o_int), intent(in), optional :: vertco
    real(kind=b2o_double), intent(in), optional :: press
    integer(kind=b2o_int), intent(in), optional :: ppcode
    integer(kind=b2o_int), intent(in), optional :: offset
    logical,  intent(in), optional :: has_bias
    integer(kind=b2o_int) :: vertco_
    integer(kind=b2o_int) :: ppcode_
    integer(kind=b2o_int) :: offset_
    integer(kind=b2o_int) :: rdbflag
    real(kind=b2o_double) :: press_
    real(kind=b2o_double) :: obsvalue_
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook("b2o_convert_synop_land:set_variable", 0, hook_handle)

    jobs = jobs + 1

    ppcode_ = 0
    offset_ = 0
    rdbflag = 0
    press_ = 0.d0
    obsvalue_ = -nvind
    vertco_ = g_gpheight

    if (b2o_is_present(handle, d_stalt)) then
      call b2o_get_rdbflag(handle, d_stalt, 27, rdbflag)
      press_ = b2o_get_real(handle, d_stalt)
      ppcode_ = 1
    end if

    if (present(press)) press_ = press
    if (present(ppcode)) ppcode_ = ppcode
    if (present(vertco)) vertco_ = vertco

    if (present(obsvalue)) then
        obsvalue_ = obsvalue
    else if (descriptor /= 0) then
        if (present(offset)) offset_ = offset
        call b2o_get_rdbflag(handle, descriptor, 12, rdbflag, offset_)
        obsvalue_ = b2o_get_real(handle, descriptor, offset_)
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = vertco_
    body(jobs,j_press) = press_
    body(jobs,j_rdbflag) = rdbflag
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = obsvalue_
    conv_body(jobs,idx_conv_body%n_ppcode) = ppcode_

    ! Bias correction

    if (present(has_bias)) then
        if (has_bias .and. i_bias /= 0) then
            body(jobs,j_biascorr) = b2o_get_real(handle, descriptor, group=i_bias)
        else
            body(jobs,j_biascorr) = -nvind
        end if
    end if

    if (lhook) call dr_hook("b2o_convert_synop_land:set_variable", 1, hook_handle)

end subroutine

end subroutine b2o_convert_synop_land
