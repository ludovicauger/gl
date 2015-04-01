subroutine b2o_convert_aircraft(handle, status)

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
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: n_variables
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: d_level, d_flight_phase
integer(kind=b2o_int) :: level_type
real(kind=b2o_double) :: level
character(len=8) :: statid
character(len=64) :: message

real(kind=b2o_double) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_aircraft',0,zhook_handle)

select case (handle%subtype)
case (146)   ; n_variables = 9  ! WIGOS AMDAR
case (148)   ; n_variables = 10 ! TAMDAR
case (149)   ; n_variables = 9  ! ACARS+MR
case default ; n_variables = 5  ! AIREP, ACARS, AMDAR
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

  iobs = iobs + 1

  ! Extract registration number or flight number
  call b2o_get_string(handle, 001008, statid)
  if (len_trim(statid) == 0) then
    call b2o_get_string(handle, 001006, statid)
  end if

  rdbflag = 0
  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon, rdbflag)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_rdbflag) = rdbflag
  hdr(iobs,i_statid) = transfer(statid, to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = 1
  conv(iobs,idx_conv%n_flight_phase) = ODB_MISSING_INT

  if (b2o_which_present(handle, (/008004, 008009/), d_flight_phase)) then
    conv(iobs,idx_conv%n_flight_phase) = b2o_get_int(handle, d_flight_phase)
  else
    call b2o_log(handle, B2O_WARNING, "Flight phase descriptor not found")
  end if

  if (handle%subtype == 148) then 
      ! In TAMDAR data we have both 007002 (altitude) and 007010 (flight level)
      ! descriptors. We use flight level for vertival coordinate.
      d_level = 007010
  else if (.not.b2o_which_present(handle, (/007002, 007004, 010004, 007010/), d_level)) then
      call b2o_log(handle, B2O_WARNING, "Flight level or pressure not found")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
  end if
  
  select case (d_level)
  case (007002,007010) ; level_type = g_gpheight
  case (007004,010004) ; level_type = g_pressure
  end select

  rdbflag = 0
  call b2o_get_rdbflag(handle, d_level, 27, rdbflag)
  level = b2o_get_real(handle, d_level)

  select case (handle%subtype)
  case (148) ! TAMDAR
    call convert_tamdar(handle,      0, g_z, rdbflag)
    call convert_tamdar(handle, 011001, g_dd, rdbflag)
    call convert_tamdar(handle, 011002, g_ff, rdbflag)
    call convert_tamdar(handle,      0, g_u, rdbflag)
    call convert_tamdar(handle,      0, g_v, rdbflag)
    call convert_tamdar(handle, 012001, g_t, rdbflag)
    call convert_tamdar(handle, 013009, g_rh, rdbflag)
    call convert_tamdar(handle,      0, g_q, rdbflag)
    call convert_tamdar(handle, 020041, g_airframe_icing, rdbflag)
    call convert_tamdar(handle, 011037, g_turbulence_index, rdbflag)
  case (149) ! ACARS+MR
    call convert_acars(handle, 011001, g_dd, rdbflag)
    call convert_acars(handle, 011002, g_ff, rdbflag)
    call convert_acars(handle,      0, g_u, rdbflag)
    call convert_acars(handle,      0, g_v, rdbflag)
    call convert_acars(handle, 012001, g_t, rdbflag)
    call convert_acars(handle, 013002, g_humidity_mixing_ratio, rdbflag)
    call convert_acars(handle, 013003, g_rh, rdbflag)
    call convert_acars(handle,      0, g_q, rdbflag)
    call convert_acars(handle, 020041, g_airframe_icing, rdbflag)
  case (146) ! WIGOS AMDAR
    call convert(handle, 011001, g_dd, rdbflag)
    call convert(handle, 011002, g_ff, rdbflag)
    call convert(handle,      0, g_u, rdbflag)
    call convert(handle,      0, g_v, rdbflag)
    call convert(handle, 012101, g_t, rdbflag)
    call convert(handle, 013002, g_humidity_mixing_ratio, rdbflag)
    call convert(handle, 013003, g_rh, rdbflag)
    call convert(handle,      0, g_q, rdbflag)
    call convert(handle, 011037, g_turbulence_index, rdbflag)
  case default ! AIREP, ACARS, AMDAR
    call convert(handle, 012001, g_t, rdbflag)
    call convert(handle, 011001, g_dd, rdbflag)
    call convert(handle, 011002, g_ff, rdbflag)
    call convert(handle,      0, g_u, rdbflag)
    call convert(handle,      0, g_v, rdbflag)
  end select

end do subset_loop

if (lhook) call dr_hook('b2o_convert_aircraft',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno, rdbflag)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int), value :: rdbflag
    real(kind=b2o_double) :: obsvalue

    jobs = jobs + 1
    obsvalue = ODB_MISSING_REAL

    if (descriptor /= 0) then
        call b2o_get_rdbflag(handle, descriptor, 12, rdbflag)
        obsvalue = b2o_get_real(handle, descriptor)
    end if

    call update_body(varno, obsvalue, rdbflag)

end subroutine

subroutine convert_tamdar(handle, descriptor, varno, rdbflag)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int), value :: rdbflag
    integer(kind=b2o_int) :: quality
    real(kind=b2o_double) :: obsvalue, uncertainty
    real(kind=b2o_double) :: height

    jobs = jobs + 1
    obsvalue = ODB_MISSING_REAL

    if (descriptor /= 0) then
        quality = b2o_get_int(handle, descriptor, -1)
        if (quality < 0 .or. quality > 3) quality = 3
        call b2o_set_bits(rdbflag, quality, 12, 2)
        obsvalue = b2o_get_real(handle, descriptor)
        ! Dismiss unreasonable relative humidity values (TODO: delegate to COPE)
        if (varno == g_rh .and. obsvalue /= ODB_MISSING_REAL) then
            if (0.d0 > obsvalue .or. obsvalue > 200.d0) then
                obsvalue = ODB_MISSING_REAL
            else
                obsvalue = obsvalue / 100.d0
            end if
        end if
    end if

    if (any(varno==(/g_rh, g_q/))) then

        uncertainty = b2o_get_real(handle, 013009, -1)

             if (uncertainty >= 0 .and. uncertainty <=  15) then; quality = 0
        else if (uncertainty > 15 .and. uncertainty <=  20) then; quality = 1
        else if (uncertainty > 20 .and. uncertainty <=  80) then; quality = 2
        else if (uncertainty > 80 .and. uncertainty <= 100) then; quality = 3
        else
            write(message,*) "Invalid uncertainty value: ", uncertainty
            call b2o_log(handle, B2O_WARNING, message)
            quality = 3
        end if

        call b2o_set_bits(rdbflag, quality, 12, 2)

    else if (varno == g_z) then ! Convert GPS height to geopotential
        if (.not.b2o_is_missing(handle, 007002)) then
            height = b2o_get_real(handle, 007002)
            obsvalue = b2o_compute_geopotential(height, hdr(iobs,i_lat))
        end if
    end if

    call update_body(varno, obsvalue, rdbflag)

end subroutine

subroutine convert_acars(handle, descriptor, varno, rdbflag)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int), value :: rdbflag
    real(kind=b2o_double) :: obsvalue

    jobs = jobs + 1
    obsvalue = ODB_MISSING_REAL

    if (descriptor /= 0) then
        call b2o_get_rdbflag(handle, descriptor, 12, rdbflag)
        obsvalue = b2o_get_real(handle, descriptor)
        ! Dismiss unreasonable relative humidity values (TODO: delegate to COPE)
        if (varno == g_rh .and. obsvalue /= ODB_MISSING_REAL) then
            if (0.d0 > obsvalue .or. obsvalue > 100.d0) then
                obsvalue = ODB_MISSING_REAL
            else
                obsvalue = obsvalue / 100.d0
            end if
        end if
    end if

    call update_body(varno, obsvalue, rdbflag)

end subroutine

subroutine update_body(varno, obsvalue, rdbflag)

    implicit none
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double), intent(in) :: obsvalue
    integer(kind=b2o_int), intent(in) :: rdbflag
    
    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = level_type
    body(jobs,j_press) = level
    body(jobs,j_rdbflag) = rdbflag
    body(jobs,j_press_rl) = ODB_MISSING_REAL
    body(jobs,j_obsvalue) = obsvalue

end subroutine

end subroutine b2o_convert_aircraft
