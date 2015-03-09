subroutine b2o_convert_radio(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: gnssro(:,:)

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: n_levels
integer(kind=4) :: satinst
character(len=128) :: message
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_radio',0,zhook_handle)

satinst = b2o_get_int(handle, 002019)

select case (satinst)
case (102,103,202,287) ! radio occultation
  n_levels = b2o_get_int(handle, 031002)
case default
  write(message, "(a,i4.4)") "Unexpected satellite instrument: ", satinst
  call b2o_log(handle, B2O_ERROR, message)
  call b2o_exit(2)
end select

call b2o_reserve(handle, n_levels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
gnssro => b2o_use_table(handle, "gnssro")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001007)) then
    satid = b2o_get_int(handle, 001007)
    write(statid,'(i8)') satid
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
  hdr(iobs,i_stalt) = -nvind   ! b2o_get_real(handle, 007001)
  hdr(iobs,i_numlev) = n_levels
  hdr(iobs,i_sensor) = nvind
  hdr(iobs,i_retrtype) = b2o_get_int(handle, 033039)

  level_loop: do k=1,n_levels

    ! Use only bending angles which mean frequency is == 0

    if (b2o_get_int(handle, 002121, rank=k) /= 0) cycle level_loop

    ! Bending angle

    jobs = jobs + 1
    
    body(jobs,j_varno) = g_bend_angle
    body(jobs,j_vertco_type) = g_imp_param
    body(jobs,j_press) = b2o_get_real(handle, 007040, rank=k)
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 015037, rank=k)

  end do level_loop

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = satinst
  sat(iobs,k_azimuth) = b2o_get_int(handle, 005021)

  gnssro(iobs,idx_gnssro%g_radcurv) = b2o_get_int(handle, 010035)
  gnssro(iobs,idx_gnssro%g_undulation) = b2o_get_int(handle, 010036)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_radio',1,zhook_handle)

end subroutine b2o_convert_radio
