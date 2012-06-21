SUBROUTINE getdb(cdretr, kversion, kret, &
                 kinfo, kinfolen, pinfo, kpinfolen, &
                 kset, ktslot, kpoolno, kobstype, kcodetype, ksensor)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

implicit none

character(len=*),   intent(in) :: cdretr
INTEGER(KIND=JPIM)      ,    intent(in) :: kversion
INTEGER(KIND=JPIM)      , intent(inout) :: kret
INTEGER(KIND=JPIM)         , intent(in) :: kinfolen, kpinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
REAL(KIND=JPRB)         , intent(inout) :: pinfo(kpinfolen)
INTEGER(KIND=JPIM)         , intent(in) :: kset, ktslot, kpoolno, kobstype, kcodetype, ksensor
END SUBROUTINE getdb
