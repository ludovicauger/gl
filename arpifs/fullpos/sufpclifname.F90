SUBROUTINE SUFPCLIFNAME(CDFPFN,CDEXT,KDATE)

!**** *SUFPCLIFNAME*  - SET THE OUTPUT CLIMATOLOGY FILENAMES FOR  POST-PROCESSING

!     PURPOSE.
!     --------
!           To compute the output climatology filenames with flexibility

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS
!        --------------------
!            CDFPFN : complete filename
!            CDEXT  : use an extension
!            KDATE  : date used for the files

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

!     MODIFICATIONS.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMOPH0  , ONLY : CFNCLIMOUT, CCLIMINC
USE YOMFPC   , ONLY : CFPDOM, LFPMOIS
USE YOMARG   , ONLY : NUDATE
USE YOMRIP0  , ONLY : NINDAT

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=*), INTENT(OUT) :: CDFPFN(:) 
CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: CDEXT
INTEGER(KIND=JPIM), INTENT(OUT), OPTIONAL :: KDATE(:)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JD, IMONTH
CHARACTER(LEN=16) :: CLEXT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

#include "fcttim.func.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPCLIFNAME',0,ZHOOK_HANDLE)

IF (PRESENT(CDEXT)) THEN
  IF (LEN_TRIM(CDEXT) > LEN(CLEXT)) THEN
    CALL ABOR1('SUFPCLIFNAME INTERNAL ERROR : CLEXT TOO SHORT')
  ELSE
    CLEXT=TRIM(CDEXT)
  ENDIF
ELSE
  CLEXT=' '
ENDIF

IF (PRESENT(KDATE)) THEN
  IF (SIZE(KDATE) /= SIZE(CDFPFN)) THEN
    CALL ABOR1('SUFPCLIFNAME ERROR : SIZE(KDATE) /= SIZE(CDFPFN) ')
  ENDIF
ENDIF

IF (SIZE(CDFPFN) > SIZE(CFPDOM)) THEN
  CALL ABOR1('SUFPCLIFNAME ERROR : SIZE(CDFPFN) > SIZE(CFPDOM) ')
ELSE
  DO JD=1,SIZE(CDFPFN)
    IF (CCLIMINC /= ' ') THEN
      IF (LEN(CDFPFN(JD)) < LEN_TRIM(CFNCLIMOUT)+LEN_TRIM(CLEXT)+LEN_TRIM(CFPDOM(JD))+LEN_TRIM(CCLIMINC)+2) THEN
        CALL ABOR1('SUFPCLIFNAME INTERNAL ERROR : CDFPFN TOO SHORT')
      ELSE
        IF (LFPMOIS) THEN
        ! Date of the starting file (no need to change the climatology file)
          IMONTH = NMM(NUDATE)
        ELSE
        ! Date of the model (more accurate, but needs to update the climatology file)
          IMONTH = NMM(NINDAT)
        ENDIF
        WRITE(UNIT=CDFPFN(JD),FMT='(A,I2.2)') &
         & TRIM(CFNCLIMOUT)//TRIM(CLEXT)//TRIM(CFPDOM(JD))//TRIM(CCLIMINC),IMONTH 
      ENDIF
    ELSE
      IF (LEN(CDFPFN(JD)) < LEN_TRIM(CFNCLIMOUT)+LEN_TRIM(CLEXT)+LEN_TRIM(CFPDOM(JD))) THEN
        CALL ABOR1('SUFPCLIFNAME INTERNAL ERROR : CDFPFN TOO SHORT')
      ELSE
        CDFPFN(JD)=TRIM(CFNCLIMOUT)//TRIM(CLEXT)//TRIM(CFPDOM(JD))
      ENDIF
    ENDIF
    IF (PRESENT(KDATE)) THEN
      IF (LFPMOIS) THEN
      ! Date of the starting file (no need to change the climatology file)
        KDATE(JD)=NUDATE
      ELSE
      ! Date of the model (more accurate, but needs to update the climatology file)
        KDATE(JD)=NINDAT
      ENDIF
    ENDIF
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('SUFPCLIFNAME',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPCLIFNAME
