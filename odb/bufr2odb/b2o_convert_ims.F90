subroutine b2o_convert_ims(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: body(:,:)

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: i,j
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int), save :: j_total_nesdis=0
integer(kind=b2o_int), save :: j_remaining_subset=0
integer(kind=b2o_int) :: i_subset

!-------------------------------------------------------------------------------------------------

integer(kind=b2o_int), parameter :: n_variables=2  ! snow_depth and binary snow cover
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: number_of_subsets
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_ims',0,zhook_handle)

number_of_subsets=0
do i=1, handle%ksec3(3)
  if (mod(j_total_nesdis+i-1,handle%thinning) /= 0) cycle
  number_of_subsets=number_of_subsets+1
enddo

if (number_of_subsets .eq.0) then
  j_total_nesdis=j_total_nesdis+handle%ksec3(3)
  j_remaining_subset=j_remaining_subset+handle%ksec3(3)
  status = B2O_SKIP_MESSAGE
  if (lhook) call dr_hook('b2o_convert_ims',1,zhook_handle)
  return
end if

call b2o_reserve(handle, n_variables, number_of_subsets)

hdr     => b2o_use_table(handle, "hdr")
body    => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")


iobs = 0
jobs = 0
i_subset=0
subset_loop: do while (b2o_next_subset(handle))

  i_subset = i_subset + 1

  if (mod(j_total_nesdis+i_subset-1,handle%thinning) /= 0) cycle

  iobs = iobs + 1

!     Create hdr
!     ---------

  statid='IMS'

  rdbflag=0
  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon, rdbflag)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_rdbflag) = rdbflag
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_stalt) = b2o_get_real(handle, 007007)
  hdr(iobs,i_numlev) = 1

  if (handle%ksec3(3) > 1) then
    hdr(iobs,i_subsetno) = i_subset
  else
    hdr(iobs,i_subsetno) = 0
  end if

  hdr(iobs,i_obstype) = 18
  hdr(iobs,i_codetype) = 18
  hdr(iobs,i_reportype) = 40001
  hdr(iobs,i_groupid) = 41

!      Binary snow cover
!      --------------------

  jobs = jobs + 1

  body(jobs,j_varno) = g_binary_snow_cover
  body(jobs,j_vertco_type) = g_gpheight
  body(jobs,j_press) = 0.0_b2o_double ! sea surface
  body(jobs,j_press_rl) = -nvind
  body(jobs,j_obsvalue) = b2o_get_real(handle, 020065)/100.0_b2o_double   ! binary snow cover

! Add snow depth variable (to be used in the surface analysis (when  binary snow cover is 0 only)

  jobs = jobs + 1

  body(jobs,j_varno) = g_sdepth 
  body(jobs,j_vertco_type) = g_gpheight
  body(jobs,j_rdbflag) = 0
  body(jobs,j_press) = 0.0_b2o_double ! sea surface
  body(jobs,j_press_rl) = -nvind
  if (b2o_get_real(handle, 020065) .eq. 0.0_b2o_double) then ! if no snow then snow_depth is 0.0 else we do not know (set to missing)
    body(jobs,j_obsvalue) = 0.0_b2o_double
  else
    body(jobs,j_obsvalue) = 0.05_b2o_double ! 100 % binary snow cover corresponds to a minimum of 0.05m of snow depth 
  end if

end do subset_loop

j_remaining_subset = handle%ksec3(3) - i_subset
j_total_nesdis=j_total_nesdis+ handle%ksec3(3)

if (lhook) call dr_hook('b2o_convert_ims',1,zhook_handle)

end subroutine b2o_convert_ims
