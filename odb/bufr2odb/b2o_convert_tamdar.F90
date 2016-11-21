subroutine b2o_convert_tamdar(handle, status)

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

if (lhook) call dr_hook('b2o_convert_tamdar',0,zhook_handle)

n_variables = 10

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

  call b2o_get_string(handle, 001008, statid)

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

  conv(iobs,idx_conv%n_flight_phase) = b2o_get_int(handle, 008004)

  ! Use flight level (007002) as a vertical coordinate, not GPS altitude (007010).

  level = b2o_get_real(handle, 007002)

  call convert(handle,      0, g_z)
  call convert(handle, 011001, g_dd)
  call convert(handle, 011002, g_ff)
  call convert(handle,      0, g_u)
  call convert(handle,      0, g_v)
  call convert(handle, 012001, g_t)
  call convert(handle, 013009, g_rh)
  call convert(handle,      0, g_q)
  call convert(handle, 020041, g_airframe_icing)
  call convert(handle, 011037, g_turbulence_index)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_tamdar',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int) :: quality, rdbflag
    real(kind=b2o_double) :: obsvalue, uncertainty
    real(kind=b2o_double) :: height

    jobs = jobs + 1

    rdbflag  = 0
    obsvalue = b2o_get_real(handle, descriptor)

    if (descriptor /= 0) then
        quality = b2o_get_int(handle, descriptor, -1)
        if (quality < 0 .or. quality > 3) quality = 3
        call b2o_set_bits(rdbflag, quality, 12, 2)
    end if

    ! Dismiss unreasonable relative humidity values (TODO: delegate to COPE)
    if (varno == g_rh .and. obsvalue /= ODB_MISSING_REAL) then
        if (0.d0 > obsvalue .or. obsvalue > 200.d0) then
            obsvalue = ODB_MISSING_REAL
        else
            obsvalue = obsvalue / 100.d0
        end if
    end if

    if (any(varno==(/g_rh, g_q/))) then

        uncertainty = b2o_get_real(handle, 013009, offset=-1)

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
        if (.not.b2o_is_missing(handle, 007010)) then
            height = b2o_get_real(handle, 007010)
            obsvalue = b2o_compute_geopotential(height, hdr(iobs,i_lat))
        end if
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) =  g_gpheight
    body(jobs,j_press) = level ! from outer scope
    body(jobs,j_rdbflag) = rdbflag
    body(jobs,j_obsvalue) = obsvalue

end subroutine

end subroutine b2o_convert_tamdar
