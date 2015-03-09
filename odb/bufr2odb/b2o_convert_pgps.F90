subroutine b2o_convert_pgps(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: conv(:,:)
real(kind=b2o_double), pointer :: conv_body(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int), parameter :: n_variables = 1
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: ppcode
integer(kind=b2o_int) :: hyphen
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_pgps',0,zhook_handle)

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

  call b2o_get_string(handle, 001015, statid)

  ! Remove hyphen from station ID

  hyphen = index(statid, '-')
  if  (hyphen /= 0) then
    statid(1:8) = statid(1:hyphen-1) // statid(hyphen+1:9)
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

  if (b2o_is_present(handle, 007001)) then
    hdr(iobs,i_stalt) = b2o_get_real(handle, 007001)
  else
    hdr(iobs,i_stalt) = 0.0_B2O_DOUBLE
  end if

  ! Atmospheric path delay in satellite signal

  jobs = jobs + 1

  if (b2o_is_present(handle, 007001)) then
    body(jobs,j_press) = b2o_get_real(handle, 007001)
    ppcode=1
  else
    body(jobs,j_press) = 0.0_B2O_DOUBLE
    ppcode=0
  end if

  body(jobs,j_varno) = g_apdss
  body(jobs,j_vertco_type) = g_gpheight
  body(jobs,j_vertco_type) = g_gpheight
  body(jobs,j_press_rl) = -nvind
  body(jobs,j_obsvalue) = b2o_get_real(handle, 015031)
  conv_body(jobs,idx_conv_body%n_ppcode) = ppcode

end do subset_loop

if (lhook) call dr_hook('b2o_convert_pgps',1,zhook_handle)

end subroutine b2o_convert_pgps
