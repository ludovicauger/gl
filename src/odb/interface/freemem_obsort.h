INTERFACE
SUBROUTINE freemem_obsort(klog_io, cdtable_name)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)       :: klog_io
character*(*), intent(in) :: cdtable_name
END SUBROUTINE freemem_obsort
END INTERFACE
