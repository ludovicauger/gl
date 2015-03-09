subroutine b2o_convert_oscat(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: scatt(:,:)
real(kind=b2o_double), pointer :: scatt_body(:,:)

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int) :: satid, sensor
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: iobs, jobs, k

integer(kind=b2o_int), parameter :: variables = 4
integer(kind=b2o_int), parameter :: solutions = 4

character(len=16) :: statid

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_oscat',0,zhook_handle)

call b2o_reserve(handle, variables * solutions)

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
    if (satid == 421) sensor = 288
    if (satid == 801) sensor = 314
    if (satid == 502) sensor = 686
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
  hdr(iobs,i_numlev) = solutions
  hdr(iobs,i_sensor) = sensor

  solution_loop: do k = 1, solutions

    call convert(handle, 011011, g_dd, k)
    call convert(handle, 011012, g_ff, k)
    call convert(handle, 0, g_scatff, k)
    call convert(handle, 0, g_scatdd, k)

  end do solution_loop

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = sensor
  sat(iobs,k_zenith) = -nvind
  sat(iobs,k_azimuth) = -nvind
  sat(iobs,k_solar_zenith) = -nvind
  sat(iobs,k_solar_azimuth) = -nvind

  scatt(iobs,idx_scatt%l_cellno) = b2o_get_real(handle, 006034)
  scatt(iobs,idx_scatt%l_nretr_amb) = b2o_get_int(handle, 021101)
  scatt(iobs,idx_scatt%l_prodflag) = b2o_get_real(handle, 021109)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_oscat',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno, k)

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int), intent(in) :: k
    real(kind=b2o_double) :: obsvalue
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook("b2o_convert_oscat:convert", 0, hook_handle)

    jobs = jobs + 1
    obsvalue = -nvind

    if (descriptor /= 0) then
        obsvalue = b2o_get_real(handle, descriptor, rank=k)
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_scat_cha
    body(jobs,j_press) = k
    body(jobs,j_press_rl) = -nvind
    body(jobs,j_obsvalue) = obsvalue

    scatt_body(jobs,idx_scatt_body%m_invresid) = b2o_get_real(handle, 021104, rank=k)
    scatt_body(jobs,idx_scatt_body%m_azimuth) = -nvind
    scatt_body(jobs,idx_scatt_body%m_incidence) = -nvind 

    if (lhook) call dr_hook("b2o_convert_oscat:convert", 1, hook_handle)

end subroutine

end subroutine b2o_convert_oscat
