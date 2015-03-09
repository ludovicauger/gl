#include "b2o_debug.h"

subroutine b2o_convert_gmi(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: rad(:,:)

integer(kind=b2o_int), dimension(4), parameter :: descriptors = (/002197, 002198, 002104, 012063/)
real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int) :: channel
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: number_of_variables
integer(kind=b2o_int) :: rdbflag
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: number_of_channels
integer(kind=b2o_int) :: scanpos, chan
integer(kind=b2o_int) :: k

character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_gmi',0,zhook_handle)

iobs=0
jobs=0

number_of_variables=1
number_of_channels=13

call b2o_reserve(handle, number_of_variables * number_of_channels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
rad => b2o_use_table(handle, "radiance")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

scanpos = 1

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001007)) then
    satid = b2o_nint(b2o_get_real(handle, 001007))
    write(statid,'(i8)') satid
  end if

  rdbflag=0
  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_distribtype) = 2 ! call grid_nearest but not redistribte on model grid
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_rdbflag) = rdbflag
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = b2o_get_real(handle, 005001,rank=2) ! First latitude is spacecraft latitude, so we need the second occurence
  hdr(iobs,i_lon) = b2o_get_real(handle, 006001,rank=2) ! Same for longitude
  hdr(iobs,i_stalt) = b2o_get_real(handle, 007002)
  hdr(iobs,i_numlev) = number_of_channels
  hdr(iobs,i_sensor) = 71

  chan = b2o_get_real(handle, 005042)
  if (chan <= 9) then ! This subset contains data for channels 1-9

    channel_loop: do channel=1,9

        jobs=jobs+1
        body(jobs,j_varno) = g_rawbt
        body(jobs,j_vertco_type) = g_tovs_cha
        body(jobs,j_press) = channel
        body(jobs,j_press_rl) = -nvind
        body(jobs,j_obsvalue) = b2o_get_real(handle, 012063, rank=channel)
        
    end do channel_loop
    
    ! Fill in rows for high frequency channels with missing data
    empty_channel_loop: do channel=10,13

        jobs = jobs+1
        body(jobs,j_varno) = g_rawbt
        body(jobs,j_vertco_type) = g_tovs_cha
        body(jobs,j_press) = channel
        body(jobs,j_press_rl) = -nvind
        body(jobs,j_obsvalue) = -nvind

    end do empty_channel_loop
  else ! This subset contains data for channels 10-13

    empty_channel_loop2: do channel=1,9

        jobs=jobs+1
        body(jobs,j_varno) = g_rawbt
        body(jobs,j_vertco_type) = g_tovs_cha
        body(jobs,j_press) = channel  
        body(jobs,j_press_rl) = -nvind
        body(jobs,j_obsvalue) = -nvind

    end do empty_channel_loop2
    
    ! Fill in rows for high frequency channels with missing data

    channel_loop2: do k=1,4

        jobs = jobs+1
        body(jobs,j_varno) = g_rawbt
        body(jobs,j_vertco_type) = g_tovs_cha
        body(jobs,j_press) = channel
        body(jobs,j_press_rl) = -nvind
        body(jobs,j_obsvalue) = b2o_get_real(handle, 012063, rank=k)
        channel=channel+1

    end do channel_loop2
  endif

  call b2o_assert(channel-1 == number_of_channels)

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = 519
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = b2o_get_real(handle, 008201)
  sat(iobs,k_solar_zenith) = -nvind
  sat(iobs,k_solar_azimuth) = -nvind

  if (b2o_is_missing(handle, 007024)) then
    call b2o_log(handle, B2O_WARNING, "b2o_convert_gmi: Zenith Angle not found")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  rad(iobs,idx_rad%r_scanline) = b2o_get_real(handle, 005041)
  rad(iobs,idx_rad%r_scanpos) = b2o_get_real(handle, 008201,rank=2) ! Need to find second instance of 8201 as first stores azimuth
  rad(iobs,idx_rad%r_orbit) = -nvind
  rad(iobs,idx_rad%r_typesurf) = -nvind 

end do subset_loop

if (lhook) call dr_hook('b2o_convert_gmi',1,zhook_handle)

end subroutine b2o_convert_gmi
