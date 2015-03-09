subroutine b2o_convert_ascat(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

type(b2o_table_t), pointer :: table
real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: scatt(:,:)
real(kind=b2o_double), pointer :: scatt_body(:,:)

integer(kind=b2o_int) :: ncols_body
integer(kind=b2o_int) :: ncols_scatt_body

real(kind=b2o_double) :: lat, lon
real(kind=b2o_double) :: bufrtype, subtype
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: iobs, jobs, k

integer(kind=b2o_int), parameter :: beams = 3
integer(kind=b2o_int), parameter :: soil_moistures = 2
integer(kind=b2o_int), parameter :: wind_vectors = 2
integer(kind=b2o_int), parameter :: variables = beams + soil_moistures + 2 * wind_vectors
integer(kind=b2o_int), parameter :: levels = beams + soil_moistures

character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

! External function

real(kind=b2o_double) :: DATASTREAM

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_ascat',0,zhook_handle)

call b2o_reserve(handle, variables)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
scatt => b2o_use_table(handle, "scatt")
scatt_body => b2o_use_table(handle, "scatt_body", table)
ncols_scatt_body = table%columns
body => b2o_use_table(handle, "body", table)
ncols_body = table%columns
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

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = -nvind
  hdr(iobs,i_numlev) = levels
  hdr(iobs,i_sensor) = 190

  beam_loop: do k = 1, beams

    call backscatter(handle, k)

  end do beam_loop

  call normalized_soil_moisture(handle, 4)

!         Add space for calibrated soil moisture
!         assuming that normalized soil moisture was read in last!

  jobs = jobs + 1

  body(jobs,1:ncols_body) = body(jobs-1,1:ncols_body)
  body(jobs,j_varno) = g_soilm
  body(jobs,j_obsvalue) = -nvind
  scatt_body(jobs,1:ncols_scatt_body) = scatt_body(jobs-1,1:ncols_scatt_body)
  scatt_body(jobs,idx_scatt_body%m_azimuth) = -nvind
  scatt_body(jobs,idx_scatt_body%m_incidence) = -nvind 

  do k = 1, wind_vectors

    call wind_vector(g_scatff)
    call wind_vector(g_scatdd)

  enddo

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = b2o_get_real(handle, 002019)
  sat(iobs,k_gen_centre) = b2o_get_real(handle, 001033)
  sat(iobs,k_gen_subcentre) = b2o_get_real(handle, 001034)
  bufrtype = handle%ksec1(6)
  subtype = handle%subtype
  sat(iobs,k_datastream) = datastream(bufrtype, subtype, &
   &   sat(iobs,k_gen_centre),sat(iobs,k_gen_subcentre),&
   &   sat(iobs,k_satid))
  sat(iobs, k_zenith) = -nvind
  sat(iobs, k_azimuth) = -nvind
  sat(iobs, k_solar_zenith) = -nvind
  sat(iobs, k_solar_azimuth) = -nvind

  scatt(iobs,idx_scatt%l_cellno) = b2o_get_real(handle, 006034)
  scatt(iobs,idx_scatt%l_prodflag) = 0.0_b2o_double

end do subset_loop

if (lhook) call dr_hook('b2o_convert_ascat',1,zhook_handle)

contains

subroutine backscatter(handle, k)

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: k

    jobs = jobs + 1

    body(jobs,j_varno) = g_scatss
    body(jobs,j_vertco_type) = g_scat_cha
    body(jobs,j_press) = k
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 021062, rank=k)

    scatt_body(jobs,idx_scatt_body%m_azimuth) = b2o_get_real(handle, 002134, rank=k)
    scatt_body(jobs,idx_scatt_body%m_incidence) = b2o_get_real(handle, 002111, rank=k) 
    scatt_body(jobs,idx_scatt_body%m_kp) = b2o_get_real(handle, 021063, rank=k)
    scatt_body(jobs,idx_scatt_body%m_kp_qf) = b2o_get_real(handle, 021158, rank=k)
    scatt_body(jobs,idx_scatt_body%m_sigma0_qf) = b2o_get_real(handle, 021159, rank=k)
    scatt_body(jobs,idx_scatt_body%m_land_fraction) = b2o_get_real(handle, 021166, rank=k)

    scatt_body(jobs,idx_scatt_body%m_sigma0_sm) = -nvind
    scatt_body(jobs,idx_scatt_body%m_soilmoist_sd) = -nvind
    scatt_body(jobs,idx_scatt_body%m_soilmoist_cf) = -nvind
    scatt_body(jobs,idx_scatt_body%m_soilmoist_pf) = -nvind
    scatt_body(jobs,idx_scatt_body%m_wetland_fraction) = -nvind
    scatt_body(jobs,idx_scatt_body%m_topo_complex) = -nvind

end subroutine

subroutine normalized_soil_moisture(handle, k)

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: k

    jobs = jobs + 1

    body(jobs,j_varno) = g_nsoilm
    body(jobs,j_vertco_type) = g_scat_cha
    body(jobs,j_press) = k
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 040001)

    scatt_body(jobs,idx_scatt_body%m_azimuth) = -nvind
    scatt_body(jobs,idx_scatt_body%m_incidence) = -nvind
    scatt_body(jobs,idx_scatt_body%m_kp) = -nvind
    scatt_body(jobs,idx_scatt_body%m_kp_qf) = -nvind
    scatt_body(jobs,idx_scatt_body%m_sigma0_qf) = -nvind
    scatt_body(jobs,idx_scatt_body%m_land_fraction) = -nvind

    scatt_body(jobs,idx_scatt_body%m_sigma0_sm) = b2o_get_real(handle, 021062, rank=k+2)
    scatt_body(jobs,idx_scatt_body%m_soilmoist_sd) = b2o_get_real(handle, 040002)
    scatt_body(jobs,idx_scatt_body%m_soilmoist_cf) = b2o_get_real(handle, 040005)
    scatt_body(jobs,idx_scatt_body%m_soilmoist_pf) = b2o_get_real(handle, 040006)
    scatt_body(jobs,idx_scatt_body%m_wetland_fraction) = b2o_get_real(handle, 040009)
    scatt_body(jobs,idx_scatt_body%m_topo_complex) = b2o_get_real(handle, 040010)

end subroutine

subroutine wind_vector(varno)

    implicit none
    integer(kind=b2o_int), intent(in) :: varno

    jobs = jobs + 1
    
    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_scat_cha
    body(jobs,j_press) = -nvind        
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = -nvind
    
    scatt_body(jobs,idx_scatt_body%m_azimuth) = -nvind 
    scatt_body(jobs,idx_scatt_body%m_incidence) = -nvind 
    scatt_body(jobs,idx_scatt_body%m_kp) = -nvind 
    scatt_body(jobs,idx_scatt_body%m_kp_qf) = -nvind
    scatt_body(jobs,idx_scatt_body%m_land_fraction) = -nvind
    scatt_body(jobs,idx_scatt_body%m_sigma0_qf) = -nvind
    scatt_body(jobs,idx_scatt_body%m_sigma0_sm) = -nvind
    scatt_body(jobs,idx_scatt_body%m_soilmoist_sd) = -nvind
    scatt_body(jobs,idx_scatt_body%m_soilmoist_pf) = -nvind
    scatt_body(jobs,idx_scatt_body%m_soilmoist_cf) = -nvind
    scatt_body(jobs,idx_scatt_body%m_wetland_fraction) = -nvind
    scatt_body(jobs,idx_scatt_body%m_topo_complex) = -nvind

end subroutine

end subroutine b2o_convert_ascat
