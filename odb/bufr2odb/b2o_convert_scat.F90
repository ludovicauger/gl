subroutine b2o_convert_scat(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: scatt(:,:)
real(kind=b2o_double), pointer :: scatt_body(:,:)

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int), parameter :: variables = 11
integer(kind=b2o_int), parameter :: beams = 3
character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_scat',0,zhook_handle)

call b2o_reserve(handle, variables)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
scatt => b2o_use_table(handle, "scatt")
scatt_body => b2o_use_table(handle, "scatt_body")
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

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = -nvind
  hdr(iobs,i_numlev) = beams
  hdr(iobs,i_sensor) = 150

  beam_loop: do k = 1, beams

    jobs = jobs + 1

    body(jobs,j_varno) = g_scatss
    body(jobs,j_vertco_type) = g_scat_cha
    body(jobs,j_press) = k
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = b2o_get_real(handle, 021192, rank=k)

    scatt_body(jobs,idx_scatt_body%m_azimuth) = b2o_get_real(handle, 002112, rank=k)
    scatt_body(jobs,idx_scatt_body%m_incidence) = b2o_get_real(handle, 002111, rank=k)
    scatt_body(jobs,idx_scatt_body%m_kp) = b2o_get_real(handle, 021193, rank=k)
    scatt_body(jobs,idx_scatt_body%m_mpc) = b2o_get_real(handle, 021195, rank=k)

  end do beam_loop

  call convert(handle, 011011, g_dd)
  call convert(handle, 011012, g_ff)
  call convert(handle, 0, g_u10m)
  call convert(handle, 0, g_v10m)
  call convert(handle, 0, g_scatff)
  call convert(handle, 0, g_scatdd)
  call convert(handle, 0, g_scatff)
  call convert(handle, 0, g_scatdd)

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = 142  ! AMI/Scatterometer ESA ERS 2 satellite
  sat(iobs,k_zenith) = -nvind
  sat(iobs,k_azimuth) = -nvind
  sat(iobs,k_solar_zenith) = -nvind
  sat(iobs,k_solar_azimuth) = -nvind

  scatt(iobs,idx_scatt%l_cellno) = -nvind
  scatt(iobs,idx_scatt%l_wvc_qf) = b2o_get_real(handle, 021197)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_scat',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double) :: obsvalue
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook("b2o_convert_scat:convert", 0, hook_handle)

    obsvalue = -nvind

    jobs = jobs + 1

    if (descriptor /= 0) then
        obsvalue = b2o_get_real(handle, descriptor)
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_scat_cha
    body(jobs,j_press) = -nvind
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = obsvalue

    scatt_body(jobs,idx_scatt_body%m_azimuth) = -nvind
    scatt_body(jobs,idx_scatt_body%m_incidence) = -nvind
    scatt_body(jobs,idx_scatt_body%m_kp) = -nvind

    if (lhook) call dr_hook("b2o_convert_scat:convert", 1, hook_handle)

end subroutine

end subroutine b2o_convert_scat
