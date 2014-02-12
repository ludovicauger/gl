INTERFACE
SUBROUTINE putdb(cdretr, kversion, kret, &
                  kinfo, kinfolen, pinfo, kpinfolen)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

implicit none

character(len=*),   intent(in) :: cdretr
INTEGER(KIND=JPIM)      ,    intent(in) :: kversion
INTEGER(KIND=JPIM)      , intent(inout) :: kret
INTEGER(KIND=JPIM)         , intent(in) :: kinfolen, kpinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
REAL(KIND=JPRB)         , intent(inout) :: pinfo(kpinfolen)
END SUBROUTINE putdb
END INTERFACE
