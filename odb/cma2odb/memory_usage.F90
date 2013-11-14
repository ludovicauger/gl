SUBROUTINE memory_usage(log_io, label, nitems, bytes_per_item)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)      :: log_io, nitems, bytes_per_item
character*(*), intent(in):: label
#ifndef CRAY
#define ihpstat util_ihpstat
#endif
! === END OF INTERFACE BLOCK ===
INTEGER(KIND=JPIM) :: ihpstat
external ihpstat

character*1 AD

INTEGER(KIND=JPIM) :: increment
INTEGER(KIND=JPIM) :: bytes_allocated, high_water_mark, system_high_water_mark
save bytes_allocated, high_water_mark, system_high_water_mark
!*    ^^^^ ! Note
data bytes_allocated, high_water_mark, system_high_water_mark/0, 0, 0/

if (nitems * bytes_per_item <  0) then
  AD='f'
elseif (bytes_per_item == 0.and. nitems > 0) then
  AD='p'
elseif (nitems * bytes_per_item == 0) then
  AD='-'
else
  AD ='a'
endif

increment       = nitems * bytes_per_item
bytes_allocated = bytes_allocated + increment
high_water_mark = max(high_water_mark,bytes_allocated)

system_high_water_mark = max(system_high_water_mark, ihpstat(1) * 8)

#ifdef VPP
if (AD /= '-') return
#endif

write(log_io,'(1x,a29,i11,a,i11,a,i11,a,i11,a)')&
     &trim(adjustl(label))//&
     &'('//AD//'):',&
     &increment,&
     &' alloc',&
     &bytes_allocated, &
     &' total', &
     &high_water_mark,' peak',&
     &system_high_water_mark,' sys'

#ifndef CRAY
#undef ihpstat
#endif

END SUBROUTINE memory_usage
