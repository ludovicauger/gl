MODULE YOMSORT


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE



!*     YOMSORT - SORTING PARAMETERS

!        D. VASILJEVIC   ECMWF     15/9/94


!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     NMODE       I     SORTING MODE
!     NWORKL      I     WORK ARRAY LEN.
!     NRECLN      I     RECORD LEN.
!     NKEYLN      I     KEY LEN.
!     NRADIX      I     RADIX
!     NMXSORTO    I     MAX. NO. FOR SORT

INTEGER(KIND=JPIM) :: NMODE
INTEGER(KIND=JPIM) :: NWORKL
INTEGER(KIND=JPIM) :: NRECLN
INTEGER(KIND=JPIM) :: NKEYLN
INTEGER(KIND=JPIM) :: NRADIX
INTEGER(KIND=JPIM) :: NMXSORTO

!-----------------------------------------------------------------------

END MODULE YOMSORT
