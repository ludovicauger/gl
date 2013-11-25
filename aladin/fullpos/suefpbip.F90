SUBROUTINE SUEFPBIP(KFIELDS,CDCONF,LDBIP)

!**** *SUEFPBIP: Set up the list of fields to be biperiodicised

!     Purpose.
!     --------
!          To set up the list of fields to be biperiodicised in order
!          to avoid useless computations.

!**   Interface.
!     ----------
!        *CALL* *SUEFPBIP(KFIELDS,CDCONF,LDBIP)*

!     Explicit arguments :
!     --------------------
!        KFIELDS : Number of fields in row
!        CDCONF - Configuration of work :
!                 'A' : dynamic fields / gp fields only
!                 'F' : dynamic fields / fitted fields only
!                 'B' : dynamic fields / all of them
!                 'G' : auxilary surface fields
!                 'P' : surface fields
!        LDBIP  : .TRUE. if the field should be biperiodicised

!     Implicit arguments :  See modules below
!     --------------------

!     Method.
!     -------
!        Use the subroutines for post-processing of physical fields.

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Ryad El Khatib
!      Original : 99-02-17 from G. Radnoti

!     Modifications.
!     --------------
!      R. El Khatib : 01-03-26 change IKIND to prevent unexpected abort
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad: 31-01-2007 Cleaning + adapt calls to FPCLIPHY and FPNILPHY
!      R. El Khatib 27-Sep-2013 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PTRFPB2  , ONLY : NFPVT0
USE YOMRFPDS , ONLY : NRFPOS
USE YOMFPC   , ONLY : NFPCLI
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN  ,NFPTRDYN
USE YOMAFN   , ONLY : TFP_FIS

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
LOGICAL           ,INTENT(OUT)   :: LDBIP(KFIELDS) 

!     ------------------------------------------------------------------

LOGICAL :: LLINTER
LOGICAL :: LLCLI(KFIELDS), LLNIL(KFIELDS)

INTEGER(KIND=JPIM) :: IEND, IPROMA, IST, JF, IJ, IPTR, JL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fpcliphy.intfb.h"
#include "fpnilphy.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEFPBIP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    SETUP DUMMY COMPUTATION ROWS
!              ----------------------------

IPROMA=1
IST=1
IEND=1

LDBIP (:)=.TRUE.

!     ------------------------------------------------------------------

!        2.    DECIDE WHICH FIELDS TO BIPERIODICISE
!              ------------------------------------

SELECT CASE (CDCONF)
CASE ('A')
  IPTR=0
  DO JF=1,NFPOSDYN
    IJ=NFPTRDYN(JF)
    IF(QFPTYPE%ISF(IJ) == 0) THEN
      DO JL=1,QFPTYPE%ILEV(IJ)
        IPTR=IPTR+1
        IF (IJ==TFP_FIS%ICOD) THEN
!         Do not biperiodicize the spectral surface geopotential because
!         it is either the climatology or the spectrally fitted
!         interpolated orography at this stage
          LDBIP(IPTR)=.FALSE.
        ENDIF
      ENDDO
    ENDIF
  ENDDO
  IF (IPTR /= KFIELDS) CALL ABOR1('PREFPBIPOS : INTERNAL ERROR IN IPTR')
CASE ('F')
  IPTR=0
  DO JF=1,NFPOSDYN
    IJ=NFPTRDYN(JF)
    IF (QFPTYPE%ISF(IJ) >= 1) THEN
      DO JL=1,QFPTYPE%ILEV(IJ)
        IPTR=IPTR+1
        IF (IJ==TFP_FIS%ICOD) THEN
!         Do not biperiodicize the spectral surface geopotential because
!         it is either the originally spectral climatology field or the 
!         spectrally fitted interpolated orography at this stage
          LDBIP(IPTR)=.FALSE.
        ENDIF
      ENDDO
    ENDIF
  ENDDO
  IF (IPTR /= KFIELDS) CALL ABOR1('PREFPBIPOS : INTERNAL ERROR IN IPTR')
CASE ('B')
! Biperiodicization can be applied on all fields (surface geopotential is
! gridpoint)
CASE ('G')
  LLCLI (:)=.FALSE.
  IF (NFPCLI > 0) THEN
    CALL FPCLIPHY(KFIELDS,IST,IEND,IPROMA,NRFPOS,LDCLI=LLCLI)
  ENDIF
  LLNIL (:)=.FALSE.
! ?? ldaux=.f. = on y passe ??
  IF (NFPVT0 > 0) THEN
    LLINTER=.FALSE.
    CALL FPNILPHY(KFIELDS,IST,IEND,IPROMA,NFPVT0,LLINTER,LDNIL=LLNIL)
  ENDIF
  DO JF=1,KFIELDS
    LDBIP(JF)=.NOT.(LLNIL(JF).OR.LLCLI(JF))
  ENDDO
CASE ('P')
  LLCLI (:)=.FALSE.
  IF (NFPCLI > 0) THEN
    CALL FPCLIPHY(KFIELDS,IST,IEND,IPROMA,NRFPOS,LDCLI=LLCLI)
  ENDIF
  LLNIL (:)=.FALSE.
! ?? ldaux=.t. = on n'y passe pas ??
!!  IF (.NOT.LDAUX .AND. NFPVT0 > 0) THEN
!!    LLINTER=.FALSE.
!!    CALL FPNILPHY(KFIELDS,IST,IEND,IPROMA,NFPVT0,LLINTER,LDNIL=LLNIL)
!!  ENDIF
  DO JF=1,KFIELDS
    LDBIP(JF)=.NOT.(LLNIL(JF).OR.LLCLI(JF))
  ENDDO
CASE DEFAULT
  CALL ABOR1('SUEFPBIP : UNKNOWN CONFIGURATION')
END SELECT

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEFPBIP',1,ZHOOK_HANDLE)
END SUBROUTINE SUEFPBIP
