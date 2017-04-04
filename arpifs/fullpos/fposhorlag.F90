SUBROUTINE FPOSHORLAG(YDEPHY,YDPHY,YDPHY1,PFP,CDCONF,PAUX)

!**** *FPOSHORLAG*  - HORIZONTAL POST-PROCESSING - Lagged part

!     PURPOSE.
!     --------
!        PERFORM THE CORRECTIONS AFTER HORIZONTAL INTERPOLATIONS

!        Computations are DM-local if distributed memory.

!**   INTERFACE.
!     ----------
!       *CALL* *FPOSHORLAG*

!        EXPLICIT ARGUMENTS
!        --------------------

!     All dummy arguments are input ones.

!     PFP    : post-processed fields 
!     CDCONF : configuration of work
!              A : vertically interpolated fields
!              P : surface physical fields & fluxes
!              I : model fields
!              G : auxilary surface gridpoint fields
!     PAUX   : auxilary fields 

!        IMPLICIT ARGUMENTS
!        ------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 24-09-2012 from FPOSHOR

!     MODIFICATIONS.
!     --------------
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping, memory savings
!      R. El Khatib 27-Sep-2013 Cleaning
!      R. El Khatib 28-Jul-2016 Recode LWIDER_DOM
!     ------------------------------------------------------------------

USE YOMPHY1  , ONLY : TPHY1
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND
USE YOMRFPDS , ONLY : NRFPOS   ,MFPGMO   ,MFPGNXO  ,MFPGNYO
USE YOMFPC   , ONLY : NFPCLI   ,NFPINPHY, NFPLAKE
USE PTRFPB2  , ONLY : NFPVT0
USE YOMFPG   , ONLY : LFPOSHOR
USE YOMRFPB  , ONLY : RFPBUF
USE YOMFPDIM , ONLY : NFPBFOUT
USE YOMPHY   , ONLY : TPHY
USE YOEPHY   , ONLY : TEPHY

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEPHY)       ,INTENT(INOUT) :: YDEPHY
TYPE(TPHY)        ,INTENT(INOUT) :: YDPHY
TYPE(TPHY1)       ,INTENT(INOUT) :: YDPHY1
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFP(NFPROMA,NFPBFOUT,NFPBLOCS)
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(INOUT), OPTIONAL :: PAUX(:,:,:)

!     ------------------------------------------------------------------

!     * output climatology and geometry:
REAL(KIND=JPRB) :: ZNORDM(NFPROMA),ZNORDL(NFPROMA),Z1SGM2(NFPROMA),ZAUX(0,0)

INTEGER(KIND=JPIM) :: IEND, IST, JBLOC, JFP

LOGICAL :: LLAUX    ! auxilary row available
LOGICAL :: LLINTER  ! .TRUE. if actual interpolation on physical fields

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "fpcliphy.intfb.h"
#include "fpcordyn.intfb.h"
#include "fpcorphy.intfb.h"
#include "fpgeo.intfb.h"
#include "fpnilphy.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPOSHORLAG',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CALL GSTATS(1911,0)

!     ------------------------------------------------------------------

!*       1. CORRECTION OF INTERPOLATED/BIPERIODICIZED DATA 
!           ----------------------------------------------

DO JBLOC=1,NFPBLOCS

  IST =NFPSTART(JBLOC)
  IEND=NFPEND(JBLOC)

  IF (NRFPOS > 0) THEN
    IF (MFPGMO > 0) THEN
      DO JFP=IST,IEND
        Z1SGM2(JFP)=1.0_JPRB/(RFPBUF(JFP,MFPGMO,JBLOC)**2)
      ENDDO
    ENDIF
    IF (MFPGNXO > 0.AND.MFPGNYO > 0) THEN
      DO JFP=IST,IEND
        ZNORDM(JFP)=RFPBUF(JFP,MFPGNYO,JBLOC)
        ZNORDL(JFP)=RFPBUF(JFP,MFPGNXO,JBLOC)
      ENDDO
    ENDIF
  ENDIF

  IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN

    IF (LFPOSHOR) THEN
      ! Corrections afer interpolations : 
      CALL FPCORDYN(NFPBFOUT,IST,IEND,PFP(:,:,JBLOC),NFPROMA)
      ! Go to output geometry : 
      CALL FPGEO(IST,IEND,NFPROMA,ZNORDL,ZNORDM,Z1SGM2,NFPBFOUT,PFP(:,:,JBLOC),CDCONF)
    ENDIF

  ELSE

    ! Overwrite constant fields with climatology : 
    IF (NFPCLI > 0) THEN
      CALL FPCLIPHY(NFPBFOUT,IST,IEND,NFPROMA,NRFPOS,PCLI=RFPBUF(:,:,JBLOC),PROW=PFP(:,:,JBLOC))
    ENDIF

    LLAUX = CDCONF=='P' .AND. NFPVT0 > 0 .AND. (PRESENT(PAUX))

    ! Compute pronostic fields : 
    IF (LFPOSHOR) THEN
      ! Compute fields that cannot be interpolated : 
      LLINTER=NFPINPHY > 0
      IF (LLAUX) THEN
        CALL FPNILPHY(NFPBFOUT,IST,IEND,NFPROMA,NFPVT0,LLINTER,PAUX=PAUX(:,:,JBLOC),&
         & PROW=PFP(:,:,JBLOC))
      ELSE
        CALL FPNILPHY(NFPBFOUT,IST,IEND,NFPROMA,NFPVT0,LLINTER,PROW=PFP(:,:,JBLOC))
      ENDIF
    ENDIF

    ! Corrections after interpolations or climatology usage : 
    IF ((LFPOSHOR.OR.NFPCLI > 0) .AND. (YDEPHY%LEPHYS.OR.YDPHY%LMPHYS)) THEN
      IF (LLAUX) THEN
        CALL FPCORPHY(YDEPHY,YDPHY,YDPHY1,JBLOC,IST,IEND,NFPROMA,NFPBFOUT,NFPLAKE,PFP(:,:,JBLOC),NFPVT0,PAUX(:,:,JBLOC),NRFPOS,&
         & RFPBUF(:,:,JBLOC),LLAUX)
      ELSE
        CALL FPCORPHY(YDEPHY,YDPHY,YDPHY1,JBLOC,IST,IEND,NFPROMA,NFPBFOUT,NFPLAKE,PFP(:,:,JBLOC),NFPVT0,ZAUX,NRFPOS,&
         & RFPBUF(:,:,JBLOC),LLAUX)
      ENDIF
    ENDIF

    ! Go to output geometry
    IF (LFPOSHOR) THEN
      CALL FPGEO(IST,IEND,NFPROMA,ZNORDL,ZNORDM,Z1SGM2,NFPBFOUT,PFP(:,:,JBLOC),CDCONF)
    ENDIF

  ENDIF

ENDDO

CALL GSTATS(1911,1)

!-----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPOSHORLAG',1,ZHOOK_HANDLE)
END SUBROUTINE FPOSHORLAG
