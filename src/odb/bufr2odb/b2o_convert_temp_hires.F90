#include <b2o_debug.h>

subroutine b2o_convert_temp_hires(handle, status)

use b2o_internal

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

integer(kind=b2o_int) :: statid_aux, ios
integer(kind=b2o_int) :: date, time
integer(kind=b2o_int) :: n_entries
integer(kind=b2o_int) :: n_variables
integer(kind=b2o_int) :: iobs, jobs, k, n, i, f
integer(kind=b2o_int) :: n_levels, n_distinct_levels
integer(kind=b2o_int) :: level_flags
integer(kind=b2o_int) :: report_event1
integer(kind=b2o_int), parameter :: n_max_levels = 5000
integer(kind=b2o_int), parameter :: keep_flags(5) = (/25, 26, 28, 30, 31/)
integer(kind=b2o_int) :: present_flags(5)

character(len=16) :: statid, s_levels, s_distinct_levels

logical, allocatable :: distinct_mask(:), keep_mask(:)
real(kind=b2o_double), allocatable :: values(:)

type(b2o_table_t), pointer :: body_table, conv_body_table, errstat_table

real(kind=b2o_double) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------------------

if (lhook) call dr_hook('b2o_convert_temp_hires',0,zhook_handle)

position_error_tolerance = handle%options%position_error_tolerance
height_error_tolerance = handle%options%height_error_tolerance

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
conv_body => b2o_use_table(handle, "conv_body", conv_body_table)
body => b2o_use_table(handle, "body", body_table)
errstat => b2o_use_table(handle, "errstat", errstat_table)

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

  allocate(keep_mask(n_levels)) ! used to mark significant pressure levels
  keep_mask(:) = .false.

  level_loop: do k = 1, n_levels

    level_flags = b2o_get_sounding_level(handle, rank=k)

    do f = 1, size(keep_flags)
      call b2o_get_bits(level_flags, present_flags(f), keep_flags(f), 1)
    end do

    keep_mask(k) = any(present_flags > 0)

    ! Wind direction, speed and u/v components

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

  ! Select distinct levels taking midpoint

  allocate(values(n_levels))
  allocate(distinct_mask(n_levels))

  values(1:n_levels) = body(1:n_entries:n_variables,j_press)
  distinct_mask(1:n_levels) = .false. ! used to mark distinct levels

  k = 0
  do while (k < n_levels)

    n = 0
    do while (k < n_levels)
      k = k + 1
      n = n + 1
      if (values(min(k+1,n_levels)) /= values(k)) exit
    end do

    if (any(keep_mask(k-n+1:k))) then
      do i = (k-n+1), k
        if (keep_mask(i)) distinct_mask(i) = .true.
      end do
    else
      distinct_mask(k-(n/2)) = .true.
    end if

  end do

  if (.not.all(distinct_mask)) then

    ! Compact distinct levels

    n_distinct_levels = 0

    n = 1
    do k = 1, n_levels
      jobs = (k-1) * n_variables + 1
      if (distinct_mask(k)) then
        n_distinct_levels = n_distinct_levels + 1
        body(n:n+n_variables-1,:) = body(jobs:jobs+n_variables-1,:)
        conv_body(n:n+n_variables-1,:) = conv_body(jobs:jobs+n_variables-1,:)
        n = n + n_variables
      end if
    end do

    write(s_levels, "(i0)") n_levels
    write(s_distinct_levels, "(i0)") n_distinct_levels
    call b2o_log(handle, B2O_DEBUG, "Found " // trim(s_distinct_levels) // &
       & " distinct levels out of " // trim(s_levels))

    hdr(iobs,i_numlev) = n_distinct_levels
    n_entries = n_distinct_levels * n_variables

    ! Override the actual number of entries in this message

    handle%entries = n_entries
    handle%total_entries = handle%subsets * handle%entries

    ! Shrink sizes of all body-like tables to match the number of distinct levels

    call b2o_table_resize(body_table, n_entries, .false.)
    call b2o_table_resize(conv_body_table, n_entries, .false.)
    call b2o_table_resize(errstat_table, n_entries, .false.)

  end if

  deallocate(values)
  deallocate(distinct_mask)
  deallocate(keep_mask)

  if (hdr(iobs,i_numlev) > n_max_levels) then
    call b2o_log(handle, B2O_WARNING, "Number of levels exceeded the allowed limit")
    status = B2O_SKIP_MESSAGE
    exit subset_loop
  end if

end do subset_loop

if (lhook) call dr_hook('b2o_convert_temp_hires',1,zhook_handle)

contains

subroutine convert(handle, descriptor, varno)

    implicit none
    type(b2o_handle_t), intent(in) :: handle
    integer(kind=b2o_int), intent(in) :: descriptor
    integer(kind=b2o_int), intent(in) :: varno
    real(kind=b2o_double) :: press
    real(kind=b2o_double) :: obsvalue
    real(kind=b2o_double) :: hook_handle

    if (lhook) call dr_hook("b2o_convert_temp_hires:convert", 0, hook_handle)

    jobs = jobs + 1

    obsvalue = ODB_MISSING_REAL

    if (b2o_is_present(handle, 007004, rank=k)) then
        body(jobs,j_vertco_type) = g_pressure
        press = b2o_get_real(handle, 007004, rank=k)                                                                                                                                          
        ! Protect against zero pressure level.
        ! TODO: Needs to be externalized as part of COPE
        if (press < 10) press = -nvind
        body(jobs,j_press) = press
    end if

    if (descriptor /= 0) then
        obsvalue = b2o_get_real(handle, descriptor, rank=k)
        ! convert geopotential height to geopotential
        if (varno == g_z) then
            if (.not.b2o_is_missing(handle, descriptor, rank=k)) then
                obsvalue = B2O_GRAVITY * b2o_get_real(handle, descriptor, rank=k)
            end if
        end if
    end if

    body(jobs,j_varno) = varno
    body(jobs,j_obsvalue) = obsvalue
    conv_body(jobs,idx_conv_body%n_level) = level_flags ! from outer scope

    if (lhook) call dr_hook("b2o_convert_temp_hires:convert", 1, hook_handle)

end subroutine

end subroutine b2o_convert_temp_hires
