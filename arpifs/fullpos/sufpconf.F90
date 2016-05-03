SUBROUTINE SUFPCONF(KSCAN,CDVFP,CDHFP,CDLFP,CDWFP,LDHPOS)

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
!        KSCAN : Scan index                                (input)
!        CDVFP : Configuration for vertical post-processing
!        CDHFP : Configuration for horizontal post-processing
!        CDLFP : Configuration for lagged post-processing
!        CDWFP : Configuration for IOPACK
!        LDHPOS: .TRUE. if horizontal interpolations
!                 (but not necessarily change of spectral truncation)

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

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSCAN
CHARACTER(LEN=1)  ,INTENT(OUT)   :: CDVFP
CHARACTER(LEN=1)  ,INTENT(OUT)   :: CDHFP
CHARACTER(LEN=1)  ,INTENT(OUT)   :: CDLFP
CHARACTER(LEN=1)  ,INTENT(OUT)   :: CDWFP
LOGICAL           ,INTENT(IN)    :: LDHPOS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
!     ------------------------------------------------------------------

!*       1.    SCAN FOR EACH LEVEL TYPE
!              ------------------------

IF (LHOOK) CALL DR_HOOK('SUFPCONF',0,ZHOOK_HANDLE)
IF (KSCAN == 1) THEN
!        Post-processing on P levels :
  CDVFP='B'
  IF (.NOT.LDHPOS) THEN
    CDHFP='0'
  ELSE
    CDHFP='A'
  ENDIF
  CDLFP='0'
  CDWFP='P'
ELSEIF (KSCAN == 2) THEN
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
  CDWFP='H'
ELSEIF (KSCAN == 3) THEN
!        Post-processing on PV levels :
  CDVFP='V'
  IF (.NOT.LDHPOS) THEN
    CDHFP='0'
  ELSE
    CDHFP='A'
  ENDIF
  CDLFP='0'
  CDWFP='V'
ELSEIF (KSCAN == 4) THEN
!        Post-processing on TH levels :
  CDVFP='T'
  IF (.NOT.LDHPOS) THEN
    CDHFP='0'
  ELSE
    CDHFP='A'
  ENDIF
  CDLFP='0'
  CDWFP='T'
ELSEIF (KSCAN == 5) THEN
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
  CDWFP='S'
ELSEIF (KSCAN == 6) THEN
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
  CDWFP='K'
ELSEIF (KSCAN == 7) THEN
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
  CDWFP='F'
ELSE
  CALL ABOR1 ('UNKNOWN VERTICAL LEVEL TYPE OF POST-PROCESSING !')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPCONF',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPCONF
