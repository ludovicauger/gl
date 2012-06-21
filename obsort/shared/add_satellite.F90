SUBROUTINE add_satellite(log_io,rname,num_sat,sat_id, nsat)


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


INTEGER(KIND=JPIM), intent(in)    :: log_io
REAL(KIND=JPRB), intent(in)       :: rname(:)
INTEGER(KIND=JPIM), intent(inout) :: num_sat
INTEGER(KIND=JPIM), intent(inout) :: sat_id(:)
INTEGER(KIND=JPIM), intent(inout) :: nsat(:)
! === END OF INTERFACE BLOCK ===
INTEGER(KIND=JPIM) :: j, max_statid_len, max_satellites
character(len=size(rname)) ch_statid
INTEGER(KIND=JPIM) :: statid
logical sat_found

max_statid_len = size(rname)
do j=1,max_statid_len
  ch_statid(j:j) = achar(int(rname(j)))
enddo
read(ch_statid,'(i8)') statid

sat_found = .FALSE.
max_satellites = size(sat_id)
do j=1,num_sat
  if (sat_id(j) == statid) then
    nsat(j) = nsat(j) + 1
    sat_found = .TRUE.
    exit                ! do j=1,num_sat
  endif
enddo

if (sat_found) return

num_sat = num_sat + 1
if (num_sat > max_satellites) then
  write(log_io,*)&
   &'ADD_SATELLITE: Exceeded max. no. of satellites=',&
   &max_satellites
  return
endif

sat_id(num_sat) = statid
nsat(num_sat) = 1

END SUBROUTINE add_satellite





