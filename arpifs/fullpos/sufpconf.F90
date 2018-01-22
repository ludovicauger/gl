SUBROUTINE SUFPCONF(KFPCONF,YDFPFIELDS,KFPDOM,KFPXLV,LDHPOS,KFLEVG,CDSCAN,LDLOWPASS,CDVFP,CDHFP,CDLFP,CDWFP, &
 & KFPGT1,KFPAUXB,KFPSPD,KFPSPB,KFPVEC,KFPSCA,KFPGT0B,KFPDYNB,KFPVECG,KFPSCAG, &
 & KFPIVEC,KFPISCA,KFPIVECG,KFPISCAG,KFPUVMN,KAFPOS)

!**** *SUFPCONF*  - INITIALIZE FULL-POS CONFIGURATION LETTERS FOR STEPO

!     PURPOSE.
!     --------
!        Initialise for each scan the configuration letters for vertical
!        post-processing, horizontal post-processing and for IOPACK.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPCONF*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KFPCONF : configuration of the post-processing
!        KFPDOM : number of subdomains
!        LDHPOS: .TRUE. if horizontal interpolations
!                 (but not necessarily change of spectral truncation)
!        CDSCAN : Scan kind (kind of vertical level)
!        LDLOWPASS  : .T. if any low-pass filter active
!        CDVFP : Configuration for vertical post-processing
!        CDHFP : Configuration for horizontal post-processing
!        CDLFP : Configuration for lagged post-processing
!        CDWFP : Configuration for IOPACK

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!           NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 21-Aug 2012 LDHPOS
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El Khatib 20-Nov-2015 simplify the configuration of I/O
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TYPE_FPFIELDS, ONLY : TFPFIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KFPCONF
TYPE (TFPFIELDS), INTENT(IN)   :: YDFPFIELDS
INTEGER(KIND=JPIM),INTENT(IN)  :: KFPDOM
INTEGER(KIND=JPIM),INTENT(IN)  :: KFPXLV
LOGICAL           ,INTENT(IN)  :: LDHPOS
INTEGER(KIND=JPIM),INTENT(IN)  :: KFLEVG
CHARACTER(LEN=1)  ,INTENT(IN)  :: CDSCAN
LOGICAL           ,INTENT(IN)  :: LDLOWPASS
CHARACTER(LEN=1)  ,INTENT(OUT) :: CDVFP
CHARACTER(LEN=1)  ,INTENT(OUT) :: CDHFP
CHARACTER(LEN=1)  ,INTENT(OUT) :: CDLFP
CHARACTER(LEN=1)  ,INTENT(OUT) :: CDWFP
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPGT1
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPAUXB
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPSPD
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPSPB
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPVEC
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPSCA
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPGT0B
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPDYNB
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPVECG
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPSCAG
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPIVEC
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPISCA
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPIVECG
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPISCAG
INTEGER(KIND=JPIM),INTENT(OUT) :: KFPUVMN
INTEGER(KIND=JPIM),INTENT(OUT) :: KAFPOS

LOGICAL :: LLOWPASS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suvfpos.intfb.h"

#include "abor1.intfb.h"
!     ------------------------------------------------------------------

!*       1.    SCAN FOR EACH LEVEL TYPE
!              ------------------------

IF (LHOOK) CALL DR_HOOK('SUFPCONF',0,ZHOOK_HANDLE)

IF (CDSCAN == 'B') THEN
!        Post-processing on P levels :
  CDVFP='B'
  IF (.NOT.LDHPOS) THEN
    CDHFP='0'
  ELSE
    CDHFP='A'
  ENDIF
  CDLFP='0'
ELSEIF (CDSCAN == 'H') THEN
!        Post-processing on H levels :
  IF (.NOT.LDHPOS) THEN
    CDVFP='H'
    CDHFP='0'
    CDLFP='0'
  ELSE
    CDVFP='M'
    CDHFP='I'
    CDLFP='Z'
  ENDIF
ELSEIF (CDSCAN == 'V') THEN
!        Post-processing on PV levels :
  CDVFP='V'
  IF (.NOT.LDHPOS) THEN
    CDHFP='0'
  ELSE
    CDHFP='A'
  ENDIF
  CDLFP='0'
ELSEIF (CDSCAN == 'T') THEN
!        Post-processing on TH levels :
  CDVFP='T'
  IF (.NOT.LDHPOS) THEN
    CDHFP='0'
  ELSE
    CDHFP='A'
  ENDIF
  CDLFP='0'
ELSEIF (CDSCAN == 'S') THEN
!        Post-processing on eta levels :
  IF (.NOT.LDHPOS) THEN
    CDVFP='S'
    CDHFP='0'
    CDLFP='0'
  ELSE
    CDVFP='M'
    CDHFP='I'
    CDLFP='E'
  ENDIF
ELSEIF (CDSCAN == 'K') THEN
!        Post-processing on T levels :
  IF (.NOT.LDHPOS) THEN
    CDVFP='K'
    CDHFP='0'
    CDLFP='0'
  ELSE
    CDVFP='M'
    CDHFP='I'
    CDLFP='D'
  ENDIF
ELSEIF (CDSCAN == 'F') THEN
!        Post-processing on Flight levels :
  IF (.NOT.LDHPOS) THEN
    CDVFP='F'
    CDHFP='0'
    CDLFP='0'
  ELSE
    CDVFP='M'
    CDHFP='I'
    CDLFP='L'
  ENDIF
ELSE
  CALL ABOR1 ('UNKNOWN VERTICAL LEVEL TYPE OF POST-PROCESSING !')
ENDIF
IF (CDSCAN == 'B') THEN
  CDWFP='P'
ELSE
  CDWFP=CDSCAN
ENDIF

IF (CDLFP == '0') THEN
  ! Normal scan
  CALL SUVFPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDVFP,LDLOWPASS,KFPGT1,KFPAUXB,KFPSPD,KFPSPB,KFPVEC,KFPSCA,&
   & KFPGT0B,KFPDYNB,KFPVECG,KFPSCAG,KFPIVEC,KFPISCA,KFPIVECG,KFPISCAG,KFPUVMN)
  KAFPOS=0
ELSE
  ! First, find out if lagged vertical pp is effective :
  LLOWPASS=.FALSE.
  CALL SUVFPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDLFP,LLOWPASS,KFPGT1,KFPAUXB,KFPSPD,KFPSPB,KFPVEC,KFPSCA,&
   & KFPGT0B,KFPDYNB,KFPVECG,KFPSCAG,KFPIVEC,KFPISCA,KFPIVECG,KFPISCAG,KFPUVMN)
  IF (KFPDYNB > 0) THEN
  ! Scan starts on model fields
    CALL SUVFPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDVFP,LDLOWPASS,KFPGT1,KFPAUXB,KFPSPD,KFPSPB,KFPVEC,KFPSCA,&
     & KFPGT0B,KFPDYNB,KFPVECG,KFPSCAG,KFPIVEC,KFPISCA,KFPIVECG,KFPISCAG,KFPUVMN)
    KAFPOS=KFPDYNB
  ENDIF
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPCONF',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPCONF
