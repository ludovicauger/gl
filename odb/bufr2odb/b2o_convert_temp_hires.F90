#include <b2o_debug.h>

subroutine b2o_convert_temp_hires(handle, status)

use b2o_internal
use b2o_functional

implicit none
type(b2o_handle_t), intent(inout) :: handle
integer(kind=b2o_int), intent(inout) :: status

real(kind=b2o_double), parameter :: to_double = 0

real(kind=b2o_double), pointer :: hdr(:,:)
real(kind=b2o_double), pointer :: errstat(:,:)
real(kind=b2o_double), pointer :: conv(:,:)
real(kind=b2o_double), pointer :: conv_body(:,:)
real(kind=b2o_double), pointer :: body(:,:)

real(kind=b2o_double) :: lat, lon
real(kind=b2o_double) :: lat2, lon2
real(kind=b2o_double) :: stalt, stalt2
real(kind=b2o_double) :: position_error_tolerance
real(kind=b2o_double) :: height_error_tolerance
real(kind=b2o_double) :: press

integer(kind=b2o_int) :: statid_aux, ios
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: n_entries
integer(kind=b2o_int) :: n_variables
integer(kind=b2o_int) :: iobs, jobs, k
integer(kind=b2o_int) :: n_levels
integer(kind=b2o_int) :: significance
integer(kind=b2o_int) :: report_event1
integer(kind=b2o_int) :: n_max_levels

character(len=16) :: statid, s_levels

logical, allocatable :: mask(:)
real(kind=b2o_double), allocatable :: priorities(:)
real(kind=b2o_double), pointer :: pressures(:)

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_temp_hires',0,zhook_handle)

position_error_tolerance = handle%options%position_error_tolerance
height_error_tolerance = handle%options%height_error_tolerance

call get_environment_variable("B2O_TEMP_MAX_LEVELS", s_levels, status=ios)

if (ios == 0) then
  read(s_levels, *) n_max_levels
else
  n_max_levels = 5000
end if

n_variables = 9  
n_levels = b2o_get_int(handle, 031002)
n_entries = n_variables * n_levels

if (n_levels <= 0 .or. n_levels == ODB_MISSING_INT) then
  call b2o_log(handle, B2O_WARNING, "Invalid number of levels")
  status = B2O_SKIP_MESSAGE
  if (lhook) call dr_hook("b2o_convert_temp_hires", 1, zhook_handle)
  return
end if

call b2o_reserve(handle, n_entries)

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
!        Check for missing block and station number
  if (b2o_any_missing(handle, (/001001, 001002/))) then
    if (handle%subtype == 111) then
      call b2o_get_string(handle, 001011, statid)
    else
      call b2o_log(handle, B2O_WARNING, "Missing block or station number")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    end if
  else if (b2o_get_real(handle, 001001) > 99. .or. b2o_get_real(handle, 001002) > 999.) then
    call b2o_log(handle, B2O_WARNING, "Block/station number greater than 99/999")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  else
    statid_aux = b2o_get_int(handle, 001001) * 1000 + b2o_get_int(handle, 001002)
    write(statid,'(i5.5)',iostat=ios) statid_aux
    if (ios /= 0) then
      call b2o_log(handle, B2O_WARNING, "Invalid station identifier format")
      status = B2O_SKIP_MESSAGE
      exit subset_loop
    end if
  end if

  call b2o_log(handle, B2O_DEBUG, "Converting radiosonde '" // trim(statid) // "'")

  if (.not.b2o_get_datetime(handle, date, time)) then
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  ! Some BUFR messages come with invalid location so we need a special
  ! treatment in those cases. We use supplementary latitude and longitude
  ! information provided at the end of the message (only available in
  ! local ECMWF templates).

  report_event1 = 0

  if (b2o_get_location(handle, lat, lon)) then
    if (b2o_get_location(handle, lat2, lon2, rank=2)) then
      if (any((/abs(lat-lat2), abs(lon-lon2)/) .gt. position_error_tolerance)) then
        call b2o_log(handle, B2O_DEBUG, "Station position incorrect: using rank=2 value")
        call b2o_set_bits(report_event1, 1, 22, 1)
        lat = lat2
        lon = lon2
      end if
    end if
  else if (b2o_get_location(handle, lat, lon, rank=2)) then
    call b2o_log(handle, B2O_DEBUG, "Station position missing: using rank=2 value")
    call b2o_set_bits(report_event1, 1, 22, 1)
  else
    call b2o_log(handle, B2O_WARNING, "Failed to convert location")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

  stalt  = b2o_get_real(handle, 007007)
  stalt2 = b2o_get_real(handle, 007001)

  if (stalt == ODB_MISSING_REAL) then
    stalt = stalt2
    call b2o_log(handle, B2O_DEBUG, "Station altitude missing: using rank=2 value")
    call b2o_set_bits(report_event1, 1, 21, 1)
  else if (stalt2 /= ODB_MISSING_REAL) then
    if (abs(stalt-stalt2) > height_error_tolerance) then
      stalt = stalt2
      call b2o_set_bits(report_event1, 1, 21, 1)
      call b2o_log(handle, B2O_DEBUG, "Station altitude incorrect: using rank=2 value")
    end if
  end if

  hdr(iobs,i_date) = date
  hdr(iobs,i_time) = time
  hdr(iobs,i_statid) = transfer(statid,to_double)
  hdr(iobs,i_lat) = lat
  hdr(iobs,i_lon) = lon
  hdr(iobs,i_stalt) = stalt
  hdr(iobs,i_numlev) = n_levels
  hdr(iobs,i_report_event1) = report_event1

  conv(iobs,idx_conv%n_sonde_type) = b2o_get_real(handle, 002011)

  allocate(priorities(n_levels))
  allocate(mask(n_levels))

  level_loop: do k = 1, n_levels

    press = b2o_get_real(handle, 007004, rank=k)

    significance = b2o_f008042(press, b2o_get_int(handle, 008042, rank=k))

    priorities(k) = priority(significance)

    ! Wind direction, speed and (reserved) u/v components

    call convert(handle, 011001, g_dd)
    call convert(handle, 011002, g_ff)
    call convert(handle, 0, g_u)
    call convert(handle, 0, g_v)

    ! Geopotential

    call convert(handle, 010009, g_z)

    ! Temperature, dew point and (reserved) relative and specific humidity

    call convert(handle, 012101, g_t)
    call convert(handle, 012103, g_td)
    call convert(handle, 0, g_rh)
    call convert(handle, 0, g_q)

  end do level_loop

  pressures => body(1:n_entries:n_variables,j_press)

  mask = b2o_compose(thin, select_distinct, trim_top, sanitize, pressures)

  hdr(iobs,i_numlev) = b2o_pack(handle, spread(mask, 1, n_variables)) / n_variables

  deallocate(priorities)
  deallocate(mask)

end do subset_loop

if (lhook) call dr_hook('b2o_convert_temp_hires',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno)

    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double) :: obsvalue

    jobs = jobs + 1

    obsvalue = b2o_get_real(handle, descriptor, rank=k)

    ! Convert geopotential height to geopotential

    if (varno == g_z) then
        if (obsvalue /= ODB_MISSING_REAL) then
            obsvalue = B2O_GRAVITY * obsvalue
        end if
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_vertco_type) = g_pressure
    body(jobs,j_press) = press
    body(jobs,j_obsvalue) = obsvalue
    conv_body(jobs,idx_conv_body%n_level) = significance ! from outer scope

end subroutine

function priority(significance)

    ! Returns relative priority of the level given its significance flags

    integer(b2o_int), intent(in) :: significance
    real(b2o_double) :: priority
    integer(b2o_int) :: i

    integer(b2o_int), parameter :: max_w = 31, trop = 30, std_c = 28, std_a = 26
    integer(b2o_int), parameter :: surf = 25, sign_w = 24, sign_t = 23
    integer(b2o_int), parameter :: table(2,7) = reshape( &
      & (/sign_t, 1, sign_w, 1, trop, 2, max_w, 2, surf, 3, std_a, 3, std_c, 3/), (/2,7/))

    priority = 0

    do i = 1, size(table, 2)
        if (b2o_any_bits(significance, table(1,i), 1)) priority = table(2,i)
    end do

end function

function sanitize(array, global_mask) result(mask)

    ! Returns a mask with sanity checked levels.

    real(b2o_double), intent(in) :: array(:)
    logical, intent(in) :: global_mask(:)
    logical, dimension(size(array)) :: mask

    mask = (array > 0) .and. (array /= ODB_MISSING_REAL)

end function

function trim_top(array, global_mask) result(mask)

    ! Returns a mask with all levels above the top pressure being stripped.

    real(b2o_double), intent(in) :: array(:)
    logical, intent(in) :: global_mask(:)
    logical, dimension(size(array)) :: mask

    mask = array > 1000

end function

function select_distinct(array, global_mask) result(mask)

    real(b2o_double), intent(in) :: array(:)
    logical, intent(in) :: global_mask(:)
    logical, dimension(size(array)) :: mask
    character(len=16) :: s_levels, s_distinct_levels

    interface

    function select_distinct_helper(array, priorities) result(mask)
        use b2o_common
        real(b2o_double), intent(in) :: array(:)
        real(b2o_double), intent(in), dimension(size(array)) :: priorities
        logical, dimension(size(array)) :: mask
    end function

    end interface

    mask = select_distinct_helper(array, pack(priorities, global_mask))

    write(s_levels, "(i0)") n_levels
    write(s_distinct_levels, "(i0)") count(mask)
    call b2o_log(handle, B2O_DEBUG, "Found " // trim(s_distinct_levels) // &
        & " distinct levels out of the total " // trim(s_levels) // " levels")

end function

function thin(array, global_mask) result(mask)

    use b2o_thinning

    real(b2o_double), intent(in) :: array(:)
    logical, intent(in) :: global_mask(:)
    logical, dimension(size(array)) :: mask

    if (count(global_mask) <= n_max_levels) then
        mask = .true.
        return
    end if

    call b2o_log(handle, B2O_DEBUG, "Number of levels exceeded the maximum allowed limit")

    mask = b2o_non_adaptive_thinning(log(array), n_max_levels, pack(priorities, global_mask))

end function

end subroutine b2o_convert_temp_hires

function select_distinct_helper(array, priorities) result(mask)

    use b2o_common
    use b2o_functional

    real(b2o_double), intent(in) :: array(:)
    real(b2o_double), intent(in), dimension(size(array)) :: priorities
    logical, dimension(size(array)) :: mask

    mask = b2o_compose(b2o_mapcat(select_midpoint), b2o_partition_by(identity), array)

contains

pure function select_midpoint(array, a, b) result(mask)

    integer(b2o_int), intent(in) :: a, b
    real(b2o_double), intent(in), dimension(b-a+1) :: array
    logical, dimension(size(array)) :: mask
    integer(b2o_int) :: p

    mask = .false.

    if (any(priorities(a:b) > 0)) then
        p = maxloc(priorities(a:b), dim=1) ! highest priority point
    else
        p = 1 + (b - a) / 2 ! mid-point
    end if

    mask(p) = .true.

end function

pure function identity(x)

    real(b2o_double), intent(in) :: x
    real(b2o_double) :: identity

    identity = x

end function

end function select_distinct_helper
