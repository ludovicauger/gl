SUBROUTINE INI2WRFP(CDCONF,LDYN,LDCOSP,KFIELDS,KFPDOM,KOFF,CDPREF,&
 & CDSUFF,KLEV,KBITS,KMASK,KGRIBL,KCPLBITS,KCPLSIZE) 

!**** *INI2WRFP*  - PREPARE TO WRITE OUT THE HORIZONTALLY POST-PROCESSED 
!                   FIELDS TO ARPEGE/ALADIN FILES -FIELD-DEPENDANT VARIABLES

!     PURPOSE.
!     --------
!           To compute variables which depend of the fields themselves, 
!           prior to writing out to post-processed files

!**   INTERFACE.
!     ----------
!       *CALL* *INI2WRFP(...)

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF  : configuration of work
!        LDYN    : .TRUE. if dynamic fields ; else physical fields
!        LDCOSP  : .TRUE. if spectral fields ; else gridpoint fields
!        KFIELDS : number of fields
!        KFPDOM  : number of subdomains
!        KOFF    : Field offset to get absolute field pointer
!        CDPREF  : prefix of field names
!        CDSUFF  : suffix of field names
!        KLEV    : field level to be written out on file
!        KBITS   : number of bits for coding
!        KMASK   : binary mask ; =0 to skip the field (no write out) ; else =1

!        IMPLICIT ARGUMENTS
!        ------------------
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
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 98-12-17 from wrhfpsm/dm and wrsfpsm/dm

!     MODIFICATIONS
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      R. El Khatib : 03-05-27 Enable Pressure level below 1000 hPa despite *FA*
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      P.Marguinaud : 10-10-2013 : Add extra arguments
!      P.Marguinaud : 01-10-2013 : Make KMASK optional
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMAFN   , ONLY : TFP_DYNDS,GFP_PHYDS
USE YOMFPC   , ONLY : NFPGRIB
USE YOMFP4L  , ONLY : NFLDFPL  ,NFPSFLDG ,NDOMFPL  ,NINDFPL  ,&
 & LFPSRFL  ,LFPSSRFG ,RLEVFPL  ,RFPSLEVG  
USE PTRFP4   , ONLY : YRQGFP

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPDOM
CHARACTER         ,INTENT(IN)    :: CDCONF*1
LOGICAL           ,INTENT(IN)    :: LDYN
LOGICAL           ,INTENT(IN)    :: LDCOSP
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF
CHARACTER(LEN=*)  ,INTENT(INOUT) :: CDPREF(KFIELDS)
CHARACTER(LEN=*)  ,INTENT(OUT)   :: CDSUFF(KFIELDS)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KFIELDS)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KBITS(KFIELDS)
INTEGER(KIND=JPIM),INTENT(OUT),OPTIONAL :: KMASK(KFIELDS,KFPDOM)
INTEGER(KIND=JPIM),INTENT(OUT),OPTIONAL :: KGRIBL(KFIELDS)
INTEGER(KIND=JPIM),INTENT(OUT),OPTIONAL :: KCPLBITS(KFIELDS)
INTEGER(KIND=JPIM),INTENT(OUT),OPTIONAL :: KCPLSIZE(KFIELDS)
!     ZUNIT   : unit for level value that will be written out on files

!     IFLDR  : relative field pointer 
!     IFLDA  : absolute field pointer 
!     JFL    : local field pointer

!     NFPSFLDG : field pointers for concatenated spectral arrays
!     RFPSLEVG : level pointers for concatenated spectral arrays

REAL(KIND=JPRB) :: ZUNIT

INTEGER(KIND=JPIM) :: ID, IFLDA, IFLDR, JD, JFL
INTEGER(KIND=JPIM) :: IIL
INTEGER(KIND=JPIM) :: IGRIBL(KFIELDS)
INTEGER(KIND=JPIM) :: ICPLBITS(KFIELDS)
INTEGER(KIND=JPIM) :: ICPLSIZE(KFIELDS)
INTEGER(KIND=JPIM) :: IMASK(KFIELDS,KFPDOM)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

IF (LHOOK) CALL DR_HOOK('INI2WRFP',0,ZHOOK_HANDLE)
IF (LEN(CDPREF) < 7) CALL ABOR1('INI2WRFP : CDPREF TOO SHORT')

IGRIBL   = NFPGRIB
ICPLBITS = -1
ICPLSIZE = -1

IF (LDYN) THEN
  IF (CDCONF == 'E') THEN
    CDPREF(:)='P'
    ZUNIT=1.0_JPRB
  ELSEIF (CDCONF == 'U') THEN
    CDPREF(:)='H'
    ZUNIT=1.0_JPRB
  ELSEIF (CDCONF == 'Y') THEN
    CDPREF(:)='V'
!   Potential vorticity levels are written in deci-PVU :
    ZUNIT=10000000._JPRB
  ELSEIF (CDCONF == 'M') THEN
    CDPREF(:)='T'
    ZUNIT=1.0_JPRB
  ELSEIF (CDCONF == 'Z') THEN
    CDPREF(:)='S'
    ZUNIT=1.0_JPRB
  ELSEIF (CDCONF == 'K') THEN
    CDPREF(:)='K'
    ZUNIT=1.0_JPRB
  ELSEIF (CDCONF == 'H') THEN
    CDPREF(:)='F'
    ZUNIT=1.0_JPRB
  ELSE
    CALL ABOR1(' INI2WRFP : UNKNOWN CONFIGURATION')
  ENDIF
ENDIF

!*       2. SETUP PARAMETERS FOR PACKING AND FIELD NAME CONSTRUCTION
!           --------------------------------------------------------

IMASK(:,:)=0
DO JFL=1,KFIELDS
  IFLDR=KOFF+JFL
  IF (CDCONF=='I') THEN
!   Not ready for upper air physical post-processing
    DO JD=1,YRQGFP%IDOM(1,IFLDR)
      ID=YRQGFP%IDMP(JD,1,IFLDR)
      IMASK(JFL,ID)=1
    ENDDO
    IFLDA=YRQGFP%ICOD(IFLDR)
    KBITS(JFL)=GFP_PHYDS(IFLDA)%IBITS
    KLEV(JFL)=0
    CDPREF(JFL)=GFP_PHYDS(IFLDA)%CLNAME(1:4)
    CDSUFF(JFL)=GFP_PHYDS(IFLDA)%CLNAME(5:)
  ELSEIF(LDCOSP) THEN
    IFLDA=NFPSFLDG(IFLDR)
    KBITS(JFL)=TFP_DYNDS(IFLDA)%IBITS
    IMASK(:,:)=1
    IF (LFPSSRFG(IFLDR)) THEN
      CDPREF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:4)
      KLEV(JFL)=0
      CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(5:16)
    ELSE
      KLEV(JFL)=NINT(RFPSLEVG(IFLDR)*ZUNIT)
      CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:12)
      SELECT CASE (CDCONF)
      CASE ('E')
!         This enables pressure level below 1000 hPa in spite of *FA* limit.
!         level value is then written on 4 digits instead of 3
        IF (KLEV(JFL) > 100000) THEN
          CDPREF(JFL)(2:)=' '
          WRITE(CDPREF(JFL)(2:7),'(I6)') KLEV(JFL)
        ENDIF
      CASE ('K')
!         Iso- surface can be compute either from the bottom (B) or from the top (T)
        CDPREF(JFL)(2:)=' '
        CDPREF(JFL)(2:2)='B'
        IF (KLEV(JFL) < 0) THEN
          CDPREF(JFL)(2:2)='T'
          KLEV(JFL)=-NINT(RFPSLEVG(IFLDR)*ZUNIT)
        ENDIF
      END SELECT
    ENDIF
  ELSE
    DO JD=1,NDOMFPL(IFLDR)
      ID=NINDFPL(JD,IFLDR)
      IMASK(JFL,ID)=1
    ENDDO
    IFLDA=NFLDFPL(IFLDR)
    KBITS(JFL)=TFP_DYNDS(IFLDA)%IBITS
    IF (LFPSRFL(IFLDR)) THEN
      CDPREF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:4)
      KLEV(JFL)=0
      CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(5:16)
    ELSE
      KLEV(JFL)=NINT(RLEVFPL(IFLDR)*ZUNIT)
      CDSUFF(JFL)=TFP_DYNDS(IFLDA)%CLNAME(1:12)
      SELECT CASE (CDCONF)
      CASE ('E')
!         This enables pressure level below 1000 hPa in spite of *FA* limit.
!         level value is then written on 4 digits instead of 3
        IF (KLEV(JFL) > 100000) THEN
          CDPREF(JFL)(2:)=' '
          WRITE(CDPREF(JFL)(2:7),'(I6)') KLEV(JFL)
        ENDIF
      CASE ('K')
!         Iso- surface can be computed either from the bottom (B) or from the top (T)
        CDPREF(JFL)(2:)=' '
        CDPREF(JFL)(2:2)='B'
        IF (KLEV(JFL) < 0) THEN
          CDPREF(JFL)(2:2)='T'
          KLEV(JFL)=-NINT(RLEVFPL(IFLDR)*ZUNIT)
        ENDIF
      END SELECT
    ENDIF
! Hollow fields
    DO IIL = 1, SIZE (TFP_DYNDS(IFLDA)%ILEVHOLI)
      IF ((KLEV (JFL) >= TFP_DYNDS(IFLDA)%ILEVHOLI (IIL)) &
  & .AND. (KLEV (JFL) <= TFP_DYNDS(IFLDA)%ILEVHOLF (IIL))) THEN
        IGRIBL   (JFL) = 4_JPIM
        ICPLSIZE (JFL) = TFP_DYNDS(IFLDA)%ICPLSIZE
        ICPLBITS (JFL) = TFP_DYNDS(IFLDA)%ICPLBITS
      ENDIF
    ENDDO
  ENDIF
ENDDO

WHERE (ICPLBITS < 0) 
  ICPLBITS = KBITS
END WHERE

IF (PRESENT (KMASK ))   KMASK    = IMASK 
IF (PRESENT (KGRIBL))   KGRIBL   = IGRIBL
IF (PRESENT (KCPLSIZE)) KCPLSIZE = ICPLSIZE
IF (PRESENT (KCPLBITS)) KCPLBITS = ICPLBITS

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('INI2WRFP',1,ZHOOK_HANDLE)
END SUBROUTINE INI2WRFP
