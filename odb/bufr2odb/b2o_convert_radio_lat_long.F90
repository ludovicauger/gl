subroutine b2o_convert_radio_lat_long(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: gnssro(:,:)

TYPE(b2o_table_t), POINTER :: body_table
TYPE(b2o_table_t), POINTER :: errstat_table

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: i,k
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: n_levels, n_levels_1
integer(kind=b2o_int) :: n_batches, n_in_batch
integer(kind=b2o_int) :: next_batch_mid_point
integer(kind=b2o_int) :: entry_number
integer(kind=4) :: satinst
character(len=128) :: message
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_radio_lat_long',0,zhook_handle)

satinst = b2o_get_int(handle, 002019)

n_in_batch = 11

select case (satinst)
case (102,103,202,287) ! radio occultation
  n_levels = n_in_batch
  n_levels_1 = b2o_get_int(handle, 031002)
case default
  write(message, "(a,i4.4)") "Unexpected satellite instrument: ", satinst
  call b2o_log(handle, B2O_ERROR, message)
  call b2o_exit(2)
end select

n_batches = (n_levels_1 / n_in_batch)
if (modulo(n_levels_1,n_in_batch) /= 0) n_batches = n_batches + 1

! Adjust subsets such that b2o_reserve allocates arrays to sizes we need
call b2o_reserve(handle, n_levels, subsets=handle%subsets*n_batches)

! Adjust the total number of entries in the message
handle%total_entries = n_levels_1

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
gnssro => b2o_use_table(handle, "gnssro")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

! Correct number of rows in body-like tables
body_table => b2o_table_lookup(handle%tables, "body")
body_table%rows = n_levels_1

errstat_table => b2o_table_lookup(handle%tables, "errstat")
errstat_table%rows = n_levels_1

i=0
iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  i = i + 1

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

  entry_number=0

  next_batch_mid_point = (1 + n_in_batch) / 2

  level_loop: do k=1,n_levels_1

    if (k==next_batch_mid_point)then

      iobs = iobs + 1
      
      hdr(iobs,i_subtype) = handle%subtype
      hdr(iobs,i_bufrtype) = handle%ksec1(6)
      hdr(iobs,i_date) = date
      hdr(iobs,i_time) = time
      hdr(iobs,i_statid) = transfer(statid,to_double)
      hdr(iobs,i_lat) = lat
      hdr(iobs,i_lon) = lon
      hdr(iobs,i_stalt) = -nvind   ! b2o_get_real(handle, 007001)
      hdr(iobs,i_numlev) = n_levels
      hdr(iobs,i_seqno) = i
      hdr(iobs,i_sensor) = nvind
      hdr(iobs,i_retrtype) = b2o_get_int(handle, 033039)

      if (handle%ksec3(3) > 1) then
        hdr(iobs,i_subsetno) = i
      else
        hdr(iobs,i_subsetno) = 0
      end if
    end if 

    ! Use only bending angles which mean frequency is == 0

    if (b2o_get_int(handle, 002121, rank=k) /= 0) cycle level_loop


    if (k==next_batch_mid_point) then

      if (.not.b2o_is_missing(handle, 005001, rank=k+1) .and. &
      & .not.b2o_is_missing(handle, 006001, rank=k+1)) then
        hdr(iobs,i_lat) = b2o_get_real(handle, 005001, rank=k+1)
        hdr(iobs,i_lon) = b2o_get_real(handle, 006001, rank=k+1)
      end if

    end if  

    ! Bending angle

    jobs = jobs + 1
    entry_number=entry_number+1

    body(jobs,j_varno) = g_bend_angle
    body(jobs,j_vertco_type) = g_imp_param
    body(jobs,j_press) = b2o_get_real(handle, 007040, rank=k)
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 015037, rank=k)
    body(jobs,j_entryno) = entry_number

    if (k==next_batch_mid_point)then

      sat(iobs,k_satid) = satid
      sat(iobs,k_satinst) = satinst
      sat(iobs,k_azimuth) = b2o_get_int(handle, 005021, rank=1)
    
      gnssro(iobs,idx_gnssro%g_radcurv) = b2o_get_int(handle, 010035, rank=1)
      gnssro(iobs,idx_gnssro%g_undulation) = b2o_get_int(handle, 010036, rank=1)

      ! Calculate next batch mid-point (MIN required for final batch in cases where final batch is smaller than half batch size)
      next_batch_mid_point = MIN(next_batch_mid_point + n_in_batch, n_levels_1) 

    endif

  end do level_loop

end do subset_loop

if (lhook) call dr_hook('b2o_convert_radio_lat_long',1,zhook_handle)

end subroutine b2o_convert_radio_lat_long
