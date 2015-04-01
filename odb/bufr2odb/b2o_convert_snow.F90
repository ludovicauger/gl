subroutine b2o_convert_snow(handle, status)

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
integer(kind=b2o_int) :: istationTypeID,istationID
integer(kind=b2o_int), parameter :: n_variables=1
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: start
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_snow',0,zhook_handle)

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

  statid = ' '
  if (b2o_is_present(handle, 001102)) then
    istationTypeID = b2o_get_int(handle, 001102) / 10**6
    istationID = b2o_get_int(handle, 001102) - istationTypeID * 10**6
    WRITE(statid(1:3),'(I3.3)') b2o_get_int(handle, 001101)
    WRITE(statid(4:9),'(I6.6)') istationID ! country and national station id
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
  hdr(iobs,i_numlev) = 1

  if (b2o_is_present(handle, 007030)) then
    hdr(iobs,i_stalt) = b2o_get_real(handle, 007030)
  else
    hdr(iobs,i_stalt) = 0.0_b2o_double
  end if

  ! Total snow depth

  jobs = jobs + 1

  body(jobs,j_varno) = g_sdepth
  body(jobs,j_vertco_type) = g_gpheight
  body(jobs,j_press) = b2o_get_real(handle, 007030)
  body(jobs,j_press_rl) = -nvind
  body(jobs,j_obsvalue) = b2o_get_real(handle, 013013) ! total snow depth

end do subset_loop

if (lhook) call dr_hook('b2o_convert_snow',1,zhook_handle)

end subroutine b2o_convert_snow
