#include "b2o_debug.h"

subroutine b2o_convert_reo3(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: body(:,:)
real(kind=b2o_double), pointer :: sat(:,:)
real(kind=b2o_double), pointer :: resat(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)

real(kind=b2o_double) :: lat, lon
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: satid
integer(kind=b2o_int) :: satinst
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: n_reports, n_layers, n_variables
integer(kind=b2o_int) :: varno
character(len=16) :: statid
logical :: macc, macc_206
real(kind=b2o_double) :: press1, press2

real(kind=b2o_double) :: ZHOOK_HANDLE

integer, parameter :: GOMOS = 161
integer, parameter :: MIPAS = 172
integer, parameter :: MLS = 386

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_reo3',0,zhook_handle)

macc = handle%options%macc
macc_206 = handle%options%macc_206

satinst = b2o_get_int(handle, 002019)

select case (satinst)
case (GOMOS,MIPAS,MLS)
  n_variables = 3
case default
  n_variables = 1
end select

select case (handle%subtype)
case (205) ; varno = g_chem5 ! FIXME: deprecate subtype=205 once MACC/CAMS is fully tested [COPE-42]
case (206) ; varno = g_o3lay ! IFS ozone
case default
  call b2o_assert(.false.)
end select

if (macc.or.macc_206) then
  varno = g_chem5 ! MACC/CAMS ozone
end if

n_layers = b2o_get_int(handle, 010040)
n_reports = handle%subsets

if (macc_206) then
  n_reports = 2 * n_reports ! extra report with IFS ozone (varno=206)
end if

call b2o_reserve(handle, n_variables * n_layers, n_reports)

hdr => b2o_use_table(handle, "hdr")
sat => b2o_use_table(handle, "sat")
resat => b2o_use_table(handle, "resat")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  ! Either IFS ozone (varno=206), or MACC/CAMS ozone (varno=185)

  call convert_subset(varno, status)

  ! Extra report with IFS ozone (varno=206) for MACC/CAMS testing purposes

  if (macc_206) then
    call convert_subset(g_o3lay, status)
  end if

  if (status /= B2O_SUCCESS) exit subset_loop

end do subset_loop

if (lhook) call dr_hook('b2o_convert_reo3',1,zhook_handle)

contains

subroutine convert_subset(varno, status)

  implicit none
  integer(kind=b2o_int), intent(in) :: varno
  integer(kind=b2o_int), intent(inout) :: status
  real(kind=b2o_double) :: hook_handle

  if (lhook) call dr_hook('b2o_convert_reo3:convert_subset', 0, hook_handle)

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001007)) then
    satid = b2o_get_int(handle, 001007)
    write(statid,'(i8)') satid
  end if

  if (.not.b2o_get_datetime(handle, date, time) .or. &
    & .not.b2o_get_location(handle, lat, lon)) then
    status = B2O_SKIP_MESSAGE
  end if

  hdr(iobs,i_retrtype) = 0
  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_numlev) = n_layers
  hdr(iobs,i_sensor) = satinst

  if (handle%subtype == 206) then ! FIXME: this condition is not needed once subtype=205 is deprecated [COPE-42]
    hdr(iobs,i_instrument_type) = satinst
  end if

  layer_loop: do k = 1, n_layers

    press1 = b2o_get_real(handle, 007004, rank=2*(k-1)+1)
    press2 = b2o_get_real(handle, 007004, rank=2*(k-1)+2)

    call convert_if_present(handle, 015020, varno)
    call convert_if_present(handle, 012101, g_t)
    call convert_if_present(handle, 013098, g_pwc)

  end do layer_loop

  resat(iobs,idx_resat%l_instrument_type) = b2o_get_int(handle, 002019)
  resat(iobs,idx_resat%l_product_type) = b2o_get_int(handle, 002172)

  resat(iobs,idx_resat%l_lat_fovcorner_1) = b2o_get_real(handle, 027001, rank=1)
  resat(iobs,idx_resat%l_lat_fovcorner_2) = b2o_get_real(handle, 027001, rank=2)
  resat(iobs,idx_resat%l_lat_fovcorner_3) = b2o_get_real(handle, 027001, rank=3)
  resat(iobs,idx_resat%l_lat_fovcorner_4) = b2o_get_real(handle, 027001, rank=4)
  resat(iobs,idx_resat%l_lon_fovcorner_1) = b2o_get_real(handle, 028001, rank=1)
  resat(iobs,idx_resat%l_lon_fovcorner_2) = b2o_get_real(handle, 028001, rank=2)
  resat(iobs,idx_resat%l_lon_fovcorner_3) = b2o_get_real(handle, 028001, rank=3)
  resat(iobs,idx_resat%l_lon_fovcorner_4) = b2o_get_real(handle, 028001, rank=4)

  resat(iobs,idx_resat%l_solar_elevation) = b2o_get_real(handle, 007022)
  resat(iobs,idx_resat%l_fov) = b2o_get_real(handle, 005043)
  resat(iobs,idx_resat%l_cloud_cover) = b2o_get_real(handle, 020010)
  resat(iobs,idx_resat%l_cloud_top_press) = b2o_get_real(handle, 020016)
  resat(iobs,idx_resat%l_quality_retrieval) = b2o_get_int(handle, 033003)
  resat(iobs,idx_resat%l_number_layers) = n_layers

  sat(iobs,k_satid) = satid
  sat(iobs,k_satinst) = satinst

  if (lhook) call dr_hook('b2o_convert_reo3:convert_subset', 1, hook_handle)

end subroutine

subroutine convert_if_present(handle, descriptor, varno)

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor 
    integer(kind=b2o_int), intent(in) :: varno

    if (.not.b2o_is_present(handle, descriptor, rank=k)) return

    jobs = jobs + 1

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_pressure
    body(jobs,j_press) = press1
    body(jobs,j_press_rl) = press2
    body(jobs,j_obsvalue) = b2o_get_real(handle, descriptor, rank=k)
    body(jobs,j_nlayer) = k
    errstat(jobs, m_obs_error) = b2o_get_real(handle, descriptor, rank=k, group=2)

end subroutine

end subroutine b2o_convert_reo3
