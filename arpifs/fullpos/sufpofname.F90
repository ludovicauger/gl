SUBROUTINE SUFPOFNAME(YDRIP,CDFPFN,KSTEP,LDSFX,KDIGITS)

!**** *SUFPOFNAME*  - PREPARE TO OPEN A SET OF FILES ARPEGE/ALADIN FOR
!                   POST-PROCESSING PURPOSE

!     PURPOSE.
!     --------
!           To compute the variables needed before opening files for 
!           post-processing purpose

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPOFNAME(CDFPFN)*

!        EXPLICIT ARGUMENTS
!        --------------------
!            CDFPFN : complete filename
!            KSTEP  : step stamp. If not present then the output file is stamped 'INIT'
!            LDSFX  : use an extension '.sfx'
!            KDIGITS: number of digits used for the time stamp. 
!                     If negative the KDIGITS is used as abs(KDIGITS) without
!                     the character "+" preceeding it. This facility enables to
!                     make file names like boundary files in some sense.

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
!        ORIGINAL : 25-Feb-2016 from ini3wrfp

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE YOMRIP   , ONLY : TRIP
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMFPOP  , ONLY : CFPFN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TRIP)         ,INTENT(INOUT):: YDRIP
CHARACTER(LEN=*),   INTENT(OUT) :: CDFPFN(:) 
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL :: KSTEP
LOGICAL,            INTENT(IN), OPTIONAL :: LDSFX
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL :: KDIGITS

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JD, IDIGITS, IST
CHARACTER(LEN=16)  :: CLINC ! output filename increment
! LLINC=.T. = compute the increment like a time step ("+XXXX")
! LLINC=.F. = compute the increment like a number ("XXXX")
LOGICAL :: LLINC 

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "get_clinc.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPOFNAME',0,ZHOOK_HANDLE)

IF (SIZE(CDFPFN) > SIZE(CFPFN)) CALL ABOR1('SUFPOFNAME:SIZE(CDFPFN) TOO BIG')

IF (PRESENT(KDIGITS)) THEN
  LLINC=(KDIGITS > 0)
  IDIGITS=ABS(KDIGITS)
ELSE
  LLINC=.TRUE.
  IDIGITS=3
ENDIF

IF (PRESENT(KSTEP)) THEN
  IF (LLINC) THEN
    IST=IDIGITS-1
    CALL GET_CLINC(YDRIP,CLINC,KSTEP,KST=IST)
    DO JD=1,SIZE(CDFPFN)
      IF (LEN_TRIM(CFPFN(JD))+1+LEN_TRIM(CLINC) > LEN(CDFPFN(JD))) CALL ABOR1('SUFPOFNAME:LEN(CDFPFN) TOO SHORT')
      CDFPFN(JD)=TRIM(CFPFN(JD))//'+'//TRIM(CLINC)
    ENDDO
  ELSE
    IST=LEN(CLINC)-IDIGITS+1
    WRITE(CLINC,'(I16.16)') KSTEP
    DO JD=1,SIZE(CDFPFN)
      IF (LEN_TRIM(CFPFN(JD))+ IDIGITS > LEN(CDFPFN(JD))) CALL ABOR1('SUFPOFNAME:LEN(CDFPFN) TOO SHORT')
      CDFPFN(JD)=TRIM(CFPFN(JD))//TRIM(CLINC(IST:))
    ENDDO
  ENDIF
ELSE
  DO JD=1,SIZE(CDFPFN)
    IF (LEN_TRIM(CFPFN(JD))+4 > LEN(CDFPFN(JD))) CALL ABOR1('SUFPOFNAME:LEN(CDFPFN) TOO SHORT')
    CDFPFN(JD)=TRIM(CFPFN(JD))//'INIT'
  ENDDO
ENDIF

IF (PRESENT(LDSFX)) THEN
  IF (LDSFX) THEN
    DO JD=1,SIZE(CDFPFN)
      IF (LEN_TRIM(CDFPFN(JD))+4 > LEN(CDFPFN(JD))) CALL ABOR1('SUFPOFNAME:LEN(CDFPFN) TOO SHORT')
      CDFPFN(JD)=TRIM(CDFPFN(JD))//'.sfx'
    ENDDO
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SUFPOFNAME',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPOFNAME
