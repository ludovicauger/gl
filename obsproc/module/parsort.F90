MODULE PARSORT


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!*    PARSORT - SORT PARAMETERS

!        D. VASILJEVIC    ECMWF    19/09/94


!     NAME                    MEANING
!     ----                    -------

!     JPXSORTO    I    MAX. NO. OF REPORTS FOR SORT
!     JPXWORKL    I    MAX. LENGTH OF SORT WORK ARRAY

INTEGER(KIND=JPIM), PARAMETER :: JPXSORTO=100000
INTEGER(KIND=JPIM), PARAMETER :: JPXWORKL=65537

!-----------------------------------------------------------------------

END MODULE PARSORT
