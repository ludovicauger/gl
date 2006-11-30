MODULE PARLVLY

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!*    PARLVLY - OBS. ERRORS VARIOUS PARAMETERS

!        D. VASILJEVIC    ECMWF    19/09/94

!     NAME                    MEANING
!     ----                    -------
!     JPMXSTLV    MAX. NO. OF STANDARD PRES. LEVELS

INTEGER(KIND=JPIM), PARAMETER :: JPMXSTLV=15
INTEGER(KIND=JPIM), PARAMETER :: JPMXLAYE=14

!-----------------------------------------------------------------------

END MODULE PARLVLY
