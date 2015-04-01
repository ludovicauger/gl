subroutine b2o_convert_fy3(handle, status)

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
real(kind=b2o_double), pointer :: rad_body(:,:)

real(kind=b2o_double) :: lat, lon
real(kind=b2o_double) :: z_non_dt
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: i_nonlin_corr_version ! used for FY-3 non-linearity correction
integer(kind=b2o_int) :: instr_index 
integer(kind=b2o_int) :: i_ch
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: channels
integer(kind=b2o_int) :: satinst, sensor
character(len=8) :: s_satinst
character(len=16) :: statid

LOGICAL :: lallsky

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------                                                                                         
if (lhook) call dr_hook('b2o_convert_fy3',0,zhook_handle)

i_nonlin_corr_version=0
    
satinst = b2o_get_int(handle, 002019)
! Two entries defined for MWTS-2 - make sure only one is used.
if(satinst == 935)then
  satinst = 954
endif

select case (satinst)
case (933) ; channels=20 ! IRAS
case (934) ; channels=4  ! MWTS or MWAS
case (936) ; channels=5  ! MWHS
case (938) ; channels=10 ! MWRI
case (953) ; channels=15 ! MWHS2
case (954) ; channels=13 ! MWTS2
case default
  write(s_satinst, "(i4)") satinst
  call b2o_log(handle, B2O_ERROR, "Unexpected satellite instrument: " // trim(s_satinst))
  status = B2O_SKIP_MESSAGE
  if (lhook) call dr_hook('b2o_convert_fy3',1,zhook_handle)
  call b2o_exit(2)
end select

lallsky = handle%allsky
call b2o_reserve(handle, channels)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
rad => b2o_use_table(handle, "radiance")
rad_body => b2o_use_table(handle, "radiance_body")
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

  if (lallsky) then ! MWHS2 all-sky
    hdr(iobs,i_distribtype) = 2 ! call grid_nearest but not redistribte on model grid
  else
    hdr(iobs,i_distribtype) = 0   
  end if
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = b2o_get_real(handle, 007002)
  hdr(iobs,i_numlev) = channels

  select case (satinst)
  case (933) ; sensor = 42 ! IRAS
  case (934) ; sensor = 40 ! MWTS or MWAS
  case (936) ; sensor = 41 ! MWHS
  case (938) ; sensor = 43 ! MWRI
  case (953) ; sensor = 73 ! MWHS2
  case (954) ; sensor = 72 ! MWTS2
  case default ; sensor = nvind
  end select
  hdr(iobs,i_sensor) = sensor

  channel_loop: do k = 1, channels

    if (b2o_is_missing(handle, 005042) .or. k > channels) then
      exit channel_loop
    end if

    ! Brightness temperature

    jobs = jobs + 1

    body(jobs,j_varno) = g_rawbt
    body(jobs,j_vertco_type) = g_tovs_cha
    body(jobs,j_press) = b2o_get_real(handle, 005042, rank=k)
    body(jobs,j_press_rl) = -nvind

! initialise non-linearity correction first (set to zero)

    z_non_dt = 0.0_b2o_double

    If (satinst == 934) Then  ! IF (instr = MWTS) compute non-lin correction

      ! Set up inputs to FY3_Corrections, 
      ! channel no. and Tb already available in
      ! b2o_get_real(handle, 005042) & b2o_get_real(handle, 012063) respectively
      
      ! convert channels index to integer
      
      i_ch = b2o_get_int(handle, 005042, rank=k)

      select case (satid)
          case(520) ! FY-3A
           instr_index=1
          case(521) ! FY-3B
           instr_index=2
           i_nonlin_corr_version=1
          case default ! FY-3A
           instr_index=1
      end select

      ! now call routine to compute correction.

      Call FY3_Corrections(               &
      &           instr_index ,           & ! IN:  FY3A=1, FY3B=2
      &           i_ch,                   & ! IN:  channel number
      &           i_nonlin_corr_version,  & ! IN:  0 = no corrections
      &           b2o_get_real(handle, 012063, rank=k),         & ! IN:  observed TB.
      &           z_non_dt)                 ! OUT: correction to Tb

    End If

    if (.not.b2o_is_missing(handle, 012063, rank=k) .And. Abs(z_non_dt) < 100._b2o_double)Then
      body(jobs,j_obsvalue) = b2o_get_real(handle, 012063, rank=k) - z_non_dt
    Else
      body(jobs,j_obsvalue) = -nvind
    end if
    body(jobs,j_tbcorr) = z_non_dt

  end do channel_loop

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = satinst
  sat(iobs,k_zenith) = b2o_get_real(handle, 007024)
  sat(iobs,k_azimuth) = b2o_get_real(handle, 005021)

  if (b2o_is_missing(handle, 007025)) then
    call b2o_solar_zenith(hdr(iobs,i_date), hdr(iobs,i_time), lat, lon, sat(iobs,k_solar_zenith))
  else
    sat(iobs,k_solar_zenith) = b2o_get_real(handle, 007025)
  end if

  if (b2o_is_missing(handle, 005022)) then
    call b2o_solar_azimuth(hdr(iobs,i_date), hdr(iobs,i_time), lat, lon, sat(iobs,k_solar_azimuth))
  else
    sat(iobs,k_solar_azimuth) = b2o_get_real(handle, 005022)
  end if

  rad(iobs,idx_rad%r_scanline) = b2o_get_real(handle, 005041)
  rad(iobs,idx_rad%r_scanpos) = b2o_get_real(handle, 005043)
  rad(iobs,idx_rad%r_corr_version) = i_nonlin_corr_version
  rad(iobs,idx_rad%r_orbit) = nvind
  rad(iobs,idx_rad%r_typesurf) = nvind

end do subset_loop

if (lhook) call dr_hook('b2o_convert_fy3',1,zhook_handle)

end subroutine b2o_convert_FY3
