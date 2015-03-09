#include "b2o_debug.h"

subroutine b2o_convert_mwri_1d(handle, status)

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

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: satinst, sensor
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: channels
character(len=16) :: statid
character(len=64) :: message

integer(kind=4), parameter :: MWTS = 934
integer(kind=4), parameter :: MWHS = 936
integer(kind=4), parameter :: MWRI = 938

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_mwri_1d',0,zhook_handle)

satinst = b2o_get_int(handle, 002019)

select case (satinst)
case (MWTS) ; channels = 4
case (MWHS) ; channels = 5
case (MWRI) ; channels = 10
case default
  write(message, "(a,i0)") "Unsupported satellite instrument: ", satinst
  call b2o_log(handle, B2O_ERROR, message)
  call b2o_exit(2)
end select

call b2o_reserve(handle, channels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
rad => b2o_use_table(handle, "radiance")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001007)) then
    satid = b2o_get_int(handle, 001007)
    write(statid,'(i5.5)') satid
  end if

  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  hdr(iobs,i_distribtype) = 2 ! call grid_nearest but not redistribte on model grid
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = -nvind
  hdr(iobs,i_numlev) = channels

  select case (satinst)
  case (MWTS) ; sensor = 40
  case (MWHS) ; sensor = 41
  case (MWRI) ; sensor = 43
  end select
  hdr(iobs,i_sensor) = sensor

  channel_loop: do k = 1, channels

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt
    body(jobs,j_vertco_type) = g_tovs_cha
    body(jobs,j_press) = b2o_get_real(handle, 005042, rank=k)
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 012063, rank=k)

  end do channel_loop

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = nvind
  sat(iobs,k_zenith) = -nvind ! b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = -nvind  
  sat(iobs,k_solar_zenith) = -nvind  
  sat(iobs,k_solar_azimuth) = -nvind  

  rad(iobs,idx_rad%r_scanline) = b2o_get_real(handle, 005041)
  rad(iobs,idx_rad%r_scanpos) = b2o_get_real(handle, 005043)
  rad(iobs,idx_rad%r_orbit) = 10 ! b2o_get_real(handle, 005040)
  rad(iobs,idx_rad%r_typesurf) = b2o_get_real(handle, 007001)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_mwri_1d',1,zhook_handle)

end subroutine b2o_convert_mwri_1d
