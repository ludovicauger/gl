MODULE PARDIA


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!*    PARDIA - DIAGNOSTICS PARAMETERS

!        D. VASILJEVIC    ECMWF    19/09/94


!     NAME                    MEANING
!     ----                    -------
!     JPMXSRLL    MAX. LEN. OF REPORT SKIPPING LIST
!     JPMXSPLL    MAX. LEN. OF PACKET SKIPPING LIST

INTEGER(KIND=JPIM), PARAMETER :: JPMXSRLL=25
INTEGER(KIND=JPIM), PARAMETER :: JPMXSPLL=10

!-----------------------------------------------------------------------

END MODULE PARDIA
