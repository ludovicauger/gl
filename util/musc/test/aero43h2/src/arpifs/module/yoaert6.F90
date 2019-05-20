MODULE YOAERT6

USE PARKIND1  ,ONLY : JPIM ,JPRB

IMPLICIT NONE

SAVE

! ------------------------------------------------------------------------------
! GLOBAL STORAGE FOR AEROSOL OPTICAL PROPERTIES USED BY AERO_RT6:

      REAL(KIND=JPRB)                 :: ZBETA(6,2)
      REAL(KIND=JPRB)                 :: ZSSA(6,2)
      REAL(KIND=JPRB)                 :: ZG(6,2)
      REAL(KIND=JPRB)                 :: Z550FACT(6)
      REAL(KIND=JPRB)                 :: ZRH(8)
      REAL(KIND=JPRB)                 :: ZBETAB(8,3,2)
      REAL(KIND=JPRB)                 :: Z550FACB(8,3)
      REAL(KIND=JPRB)                 :: ZGB(8,3,2)
      REAL(KIND=JPRB)                 :: ZSSAB(8,3,2)

END MODULE YOAERT6
