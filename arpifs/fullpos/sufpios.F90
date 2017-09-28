SUBROUTINE SUFPIOS(KFPDOM,CDFPDOM)

!**** *SUFPIOS* - SET UP FULLPOS I/O SCHEME

!     Purpose.   TO SET UP COMMMON BLOCK YOMFPIOS WHICH CONTAINS   -
!     --------   PARAMETERS FOR USING THE MIO PACKAGE ON WORK
!                FILES. OPENS WORK FILES.
!                SET UP CONTROL ARRAYS AND LENGHTS OF BUFFERS
!                IF NO WORKFILES

!**   Interface.
!     ----------
!        *CALL* *SUFPIOS*

!        Explicit arguments :
!        --------------------
!           KFPDOM : number of output domains
!           CDFPDOM : names of the output domains

!        Implicit arguments :
!        --------------------
!         See modules above.

!     Method.
!     -------

!     Externals.
!     ----------
!       SUFPSC2B.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     Modifications.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 09-Dec-2015 NFPWRITE
!      R. El Khatib : 09-Dec-2015 NFPADDING
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : CNMEXP, LARPEGEF, NCONF
USE YOMFPC   , ONLY : NFPSURFEX, CFPDIR
USE YOMOPH0  , ONLY : LBCINC, CFNCLIMOUT, CFPEXTSFX
USE YOMFPIOS , ONLY : CFPFN, NFPXFLD, NFPWRITE, NFPDIGITS, CFPCLIFNAME, LFPPGDFWR, LFPHISFWR, CFPSFXFNAME

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KFPDOM
CHARACTER(LEN=*), INTENT(IN) :: CDFPDOM(KFPDOM)

INTEGER(KIND=JPIM) :: J, ISTAT, ILASTCHAR

! Sorry Doctor fort these variables, but actually namphmse should not be read : what we need
! are variables specific to fullpos I/Os. For now namphmse is read for continuity with the older namelists
LOGICAL ::  LFTZERO, LPGDFWR, LHISFWR
REAL (KIND=JPRB) ::  XZSEPS
INTEGER(KIND=JPIM) :: NSURFEXCTL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "posnam.intfb.h"
#include "posname.intfb.h"

#include "namfpios.nam.h"
#include "namphmse.nam.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPIOS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    I/O PARAMETERS UNDER USER CONTROL.
!              ----------------------------------

NFPXFLD=-999
NFPWRITE=1
IF (LARPEGEF) THEN
  IF (NCONF==903.AND..NOT.LBCINC) THEN
    NFPDIGITS=-3
  ELSE
    NFPDIGITS=4
  ENDIF
ELSE
  NFPDIGITS=6
ENDIF
DO J=1, KFPDOM
  CFPFN(J)=TRIM(CFPDIR)//CNMEXP(1:4)//CDFPDOM(J)
  ! traditional clim filename on target geometry
  CFPCLIFNAME(J)=TRIM(CFNCLIMOUT)//TRIM(CDFPDOM(J))
ENDDO
! Surfex clim filename on target geometry
ILASTCHAR=LEN_TRIM(CFNCLIMOUT)
DO J=1, KFPDOM
  CFPSFXFNAME(J)=CFNCLIMOUT(1:ILASTCHAR-1)//TRIM(CFPEXTSFX)//CFNCLIMOUT(ILASTCHAR:ILASTCHAR)//TRIM(CDFPDOM(J))
ENDDO


!*       2   READ NAMELIST.

CALL POSNAM(NULNAM,'NAMFPIOS')
READ(NULNAM,NAMFPIOS)

IF (NFPSURFEX == 1) THEN
  LPGDFWR=.FALSE.
  LHISFWR=.TRUE.
  ! posname for transition because I wish we could move later these variables to yomfpios
  CALL POSNAME(NULNAM,'NAMPHMSE',ISTAT)
  IF (ISTAT == 0) THEN
    READ (NULNAM, NAMPHMSE)
  ENDIF
  LFPPGDFWR=LPGDFWR
  LFPHISFWR=LHISFWR
ENDIF


!*       4.  PRINT OUT FINAL VALUES

WRITE(UNIT=NULOUT,FMT='(A)') ' '
WRITE(NULOUT,'('' SUFPIOS PRINTS OUT'')')
WRITE(NULOUT,'('' NFPXFLD = '',I6,'' NFPWRITE = '',I2, '' NFPDIGITS = '',I3)') NFPXFLD,NFPWRITE,NFPDIGITS
IF (NFPSURFEX == 1) THEN
  WRITE (NULOUT, '(''LFPPGDFWR = '',L2,'' LFPHISFWR = '',L2)') LFPPGDFWR, LFPHISFWR
ENDIF
DO J=1,KFPDOM
  WRITE(NULOUT,FMT='('' OUTUT FILENAME ROOT FOR DOMAIN '',A, '' : '',A)') TRIM(CDFPDOM(J)),TRIM(CFPFN(J))
  WRITE(NULOUT,FMT='('' CLIMATOLOGY FILENAME ON TARGET GEOMETRY FOR DOMAIN '',A, '' : '',A)') &
     & TRIM(CDFPDOM(J)), TRIM(CFPCLIFNAME(J))
  IF (NFPSURFEX > 0) THEN
    WRITE(NULOUT,FMT='('' SURFEX CLIMATOLOGY FILENAME ON TARGET GEOMETRY FOR DOMAIN '',A, '' : '',A)') &
     & TRIM(CDFPDOM(J)), TRIM(CFPSFXFNAME(J))
  ENDIF
ENDDO


IF (LHOOK) CALL DR_HOOK('SUFPIOS',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPIOS
