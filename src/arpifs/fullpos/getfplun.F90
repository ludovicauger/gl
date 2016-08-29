SUBROUTINE GETFPLUN(KUNIT)

!**** *GETFPLUN*  - GET FULLPOS LOGICAL UNIT NUMBERS

!     PURPOSE.
!     --------
!           To get the logical unit numbers reserved to Fullpos files (as many
!           as possible subdomains)

!**   INTERFACE.
!     ----------
!       *CALL* *GETFPLUN(KUNIT)*

!        EXPLICIT ARGUMENTS
!        --------------------
!            KUNIT  : logical unit numbers

!        IMPLICIT ARGUMENTS
!        --------------------
!         See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*
!        ORIGINAL : 25-Feb-2016  from ini3wrfp

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE PARFPOS  , ONLY : JPOSDOM
USE YOMLUN   , ONLY : NULFP01  ,NULFP02  ,NULFP03 ,NULFP04  ,NULFP05  ,NULFP06  ,NULFP07  ,&
 & NULFP08 ,NULFP09  ,NULFP10  ,NULFP11  ,NULFP12 ,NULFP13  ,NULFP14  ,NULFP15  

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),  INTENT(OUT) :: KUNIT(:) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IULFP(JPOSDOM)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GETFPLUN',0,ZHOOK_HANDLE)

IF (SIZE(KUNIT) > JPOSDOM) THEN
  CALL ABOR1('GETFPLUN : KUNIT TOO BIG')
ELSE
  IULFP(01)=NULFP01
  IULFP(02)=NULFP02
  IULFP(03)=NULFP03
  IULFP(04)=NULFP04
  IULFP(05)=NULFP05
  IULFP(06)=NULFP06
  IULFP(07)=NULFP07
  IULFP(08)=NULFP08
  IULFP(09)=NULFP09
  IULFP(10)=NULFP10
  IULFP(11)=NULFP11
  IULFP(12)=NULFP12
  IULFP(13)=NULFP13
  IULFP(14)=NULFP14
  IULFP(15)=NULFP15
  KUNIT(:)=IULFP(1:SIZE(KUNIT))
ENDIF

IF (LHOOK) CALL DR_HOOK('GETFPLUN',1,ZHOOK_HANDLE)

END SUBROUTINE GETFPLUN
