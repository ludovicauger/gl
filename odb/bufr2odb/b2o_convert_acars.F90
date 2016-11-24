subroutine b2o_convert_acars(handle, status)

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
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
real(kind=b2o_double) :: level

character(len=8) :: statid
character(len=64) :: message

real(kind=b2o_double) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_acars',0,zhook_handle)

select case (handle%subtype)
case (145) ; n_variables = 5 ! ACARS
case (149) ; n_variables = 9 ! ACARS+MR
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

  conv(iobs,idx_conv%n_flight_phase) = b2o_get_int(handle, 008004)

  rdbflag = 0
  call b2o_get_rdbflag(handle, 007004, 27, rdbflag)
  level = b2o_get_real(handle, 007004)

  select case (handle%subtype)
  case (145) ! ACARS
    call convert(handle, 012001, g_t, rdbflag)
    call convert(handle, 011001, g_dd, rdbflag)
    call convert(handle, 011002, g_ff, rdbflag)
    call convert(handle,      0, g_u, rdbflag)
    call convert(handle,      0, g_v, rdbflag)
  case (149) ! ACARS+MR
    call convert(handle, 011001, g_dd, rdbflag)
    call convert(handle, 011002, g_ff, rdbflag)
    call convert(handle,      0, g_u, rdbflag)
    call convert(handle,      0, g_v, rdbflag)
    call convert(handle, 012001, g_t, rdbflag)
    call convert(handle, 013002, g_humidity_mixing_ratio, rdbflag)
    call convert(handle, 013003, g_rh, rdbflag)
    call convert(handle,      0, g_q, rdbflag)
    call convert(handle, 020041, g_airframe_icing, rdbflag)
  end select

end do subset_loop

if (lhook) call dr_hook('b2o_convert_acars',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno, rdbflag)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int), value :: rdbflag
    real(kind=b2o_double) :: obsvalue

    jobs = jobs + 1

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

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_pressure
    body(jobs,j_press) = level ! from outer scope
    body(jobs,j_rdbflag) = rdbflag
    body(jobs,j_obsvalue) = obsvalue

end subroutine

end subroutine b2o_convert_acars
