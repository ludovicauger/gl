#include "b2o_debug.h"

subroutine b2o_convert_windprofiler(handle, status)

use b2o_internal

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double) :: to_double

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: conv(:,:)
real(kind=b2o_double), pointer :: conv_body(:,:)
real(kind=b2o_double), pointer :: body(:,:)

real(kind=b2o_double) :: lat, lon

integer(kind=b2o_int) :: statid_aux, ios
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: variables
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: levels
integer(kind=b2o_int) :: d_levels, d_height
character(len=16) :: statid
real(kind=b2o_double) :: height

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_windprofiler',0,zhook_handle)

select case (handle%subtype)
case (95)
    variables = 2
    levels = 43
case (96)
    variables = 4
    if (.not.b2o_which_present(handle, (/031001, 031002/), d_levels)) then
        call b2o_log(handle, B2O_WARNING, "Number of levels descriptor not found")
        status = B2O_SKIP_MESSAGE
        if (lhook) call dr_hook('b2o_convert_windprofiler',1,zhook_handle)
        return
    end if
    levels = b2o_get_int(handle, d_levels)
end select

if (levels <= 0 .or. levels == ODB_MISSING_INT) then
    call b2o_log(handle, B2O_WARNING, "Invalid number of levels")
    status = B2O_SKIP_MESSAGE
    if (lhook) call dr_hook('b2o_convert_windprofiler',1,zhook_handle)
    return
end if

call b2o_reserve(handle, variables * levels)

hdr => b2o_use_table(handle, "hdr")
conv => b2o_use_table(handle, "conv")
conv_body => b2o_use_table(handle, "conv_body")
body => b2o_use_table(handle, "body")
errstat => b2o_use_table(handle, "errstat")

iobs = 0
jobs = 0

subset_loop: do while (b2o_next_subset(handle))

  iobs = iobs + 1

  statid = ' '
  if (b2o_is_present(handle, 001001)) then
    if (b2o_any_missing(handle, (/001001, 001002/))) then
      call b2o_log(handle, B2O_WARNING, "Block or station number missing")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    else if(b2o_get_real(handle, 001001) > 99. .or. b2o_get_real(handle, 001002) > 999) then
      call b2o_log(handle, B2O_WARNING, "Block/station number greater than 99/999")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    end if 
    statid_aux = b2o_get_int(handle, 001001) * 1000 + b2o_get_int(handle, 001002)
    write (statid,'(i5.5)',iostat=ios) statid_aux
    if (ios /= 0) then
      call b2o_log(handle, B2O_WARNING, "Invalid format of station identifier")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    end if
  else
    call b2o_log(handle, B2O_WARNING, "Block number is missing")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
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
  hdr(iobs,i_stalt) = b2o_get_real(handle, 007001)
  hdr(iobs,i_numlev) = levels

  select case (handle%subtype)
  case (95)

  level_loop1: do k = 1, levels

    height = b2o_get_real(handle, 007006, rank=k)

    call convert(handle, 011003, g_u)
    call convert(handle, 011004, g_v)

  end do level_loop1

  case (96)

  if (.not.b2o_which_present(handle, (/007007, 010007/), d_height)) then
    call b2o_log(handle, B2O_WARNING, "Height descriptor not found")
    status = B2O_SKIP_MESSAGE
    if (lhook) call dr_hook('b2o_convert_windprofiler',1,zhook_handle)
    return
  end if

  level_loop2: do k = 1, levels

    height = b2o_get_real(handle, d_height, rank=k)

    call convert(handle, 011001, g_dd)
    call convert(handle, 011002, g_ff)
    call convert(handle, 0, g_u)
    call convert(handle, 0, g_v)

  end do level_loop2

  case default
    call b2o_assert(.false.)
  end select

end do subset_loop

if (lhook) call dr_hook('b2o_convert_windprofiler',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno)

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    integer(kind=b2o_int) :: m
    real(kind=b2o_double) :: obsvalue
    real(kind=b2o_double) :: datum_qcflag

    jobs = jobs + 1

    obsvalue = -nvind
    datum_qcflag = 0

    if (descriptor /= 0) then
        obsvalue = b2o_get_real(handle, descriptor, rank=k)
        m = 2 * (k-1) + 1
        if (b2o_is_present(handle, 031021, rank=m)) then
            datum_qcflag = b2o_get_int(handle, 031021, rank=m, offset=1)
        end if
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_gpheight
    body(jobs,j_press) = height
    body(jobs,j_obsvalue) = obsvalue
    conv_body(jobs,idx_conv_body%n_datum_qcflag) = datum_qcflag

end subroutine

end subroutine b2o_convert_windprofiler
