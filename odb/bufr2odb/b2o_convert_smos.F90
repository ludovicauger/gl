subroutine b2o_convert_smos(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: smos(:,:)

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: variables
integer(kind=b2o_int) :: iobs, jobs
integer(kind=b2o_int) :: levels
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_smos',0,zhook_handle)

variables=1
levels=1

call b2o_reserve(handle, variables * levels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
smos => b2o_use_table(handle, "smos")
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

  hdr(iobs,i_distribtype) = 1 ! distribute on model grid
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = nvind
  hdr(iobs,i_numlev) = levels
  hdr(iobs,i_sensor) = 18

  ! Brightness temperature (real part)

  jobs = jobs + 1

  body(jobs,j_varno) = g_bt_real
  body(jobs,j_vertco_type) = g_gpheight
  body(jobs,j_press) = b2o_get_real(handle, 007012)
  body(jobs,j_press_rl) = -nvind
  body(jobs,j_obsvalue) = b2o_get_real(handle, 012080)
       
  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = b2o_get_int(handle, 002019)
  sat(iobs,k_zenith) = -nvind
  sat(iobs,k_azimuth) = b2o_get_real(handle, 025082) ! azimuth angle
  sat(iobs,k_solar_zenith) = -nvind
  sat(iobs,k_solar_azimuth) = -nvind

  smos(iobs,idx_smos%l_snapshot_id)      = b2o_get_real(handle, 001144) ! snapshot indentifier
  smos(iobs,idx_smos%l_grid_point_id)    = b2o_get_real(handle, 001124) ! grid point identifier
  smos(iobs,idx_smos%l_electron_count)   = b2o_get_real(handle, 015012) ! total electron count
  smos(iobs,idx_smos%l_sun_bt)           = b2o_get_real(handle, 012165) ! direct sun BT
  smos(iobs,idx_smos%l_snapshot_acc)     = b2o_get_real(handle, 012166) ! snapshot accuracy
  smos(iobs,idx_smos%l_rad_acc_pure)     = b2o_get_real(handle, 012167) ! radiometric accuracy (pure polarisation)
  smos(iobs,idx_smos%l_rad_acc_cross)    = b2o_get_real(handle, 012168) ! radiometric accuracy (cross polarisation)
  smos(iobs,idx_smos%l_footprint_axis_1) = b2o_get_real(handle, 027010) ! footprint axis 1
  smos(iobs,idx_smos%l_footprint_axis_2) = b2o_get_real(handle, 028010) ! footprint axis 2
  smos(iobs,idx_smos%l_polarisation)     = b2o_get_real(handle, 002099) ! polarisation
  smos(iobs,idx_smos%l_water_fraction)   = b2o_get_real(handle, 013048) ! water fraction
  smos(iobs,idx_smos%l_incidence_angle)  = b2o_get_real(handle, 025081) ! incident angle
  smos(iobs,idx_smos%l_faradey_rot_angle)= b2o_get_real(handle, 025083) ! faradey ratational angle
  smos(iobs,idx_smos%l_pixel_rot_angle)  = b2o_get_real(handle, 012082) ! pixel radiometric accuracy
  smos(iobs,idx_smos%l_info)             = b2o_get_real(handle, 025174) ! smos information flag
  smos(iobs,idx_smos%l_snapshot_quality) = b2o_get_real(handle, 033028) ! snapshot owerall quality

end do subset_loop

if (lhook) call dr_hook('b2o_convert_smos',1,zhook_handle)

end subroutine b2o_convert_smos
