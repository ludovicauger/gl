SUBROUTINE FPOSHORLAG(YDFPGEO,YDEPHY,YDPHY,YDPHY1,PFP,CDCONF,LDFPOSHOR,KFPCLI,KFPLAKE,KWIC,PAUX)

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
!     LDFPOSHOR : .TRUE. if actual horizontal interpolations
!              A : vertically interpolated fields
!              P : surface physical fields & fluxes
!              I : model fields
!              G : auxilary surface gridpoint fields
!     KFPCLI : level of climatology usage
!     KFPLAKE: isolated lake/island treatment
!     KWIC   : isolated lake/island indicator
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

USE YOMFPGEO, ONLY : TFPGEO
USE YOMRFPDS , ONLY : NFPVSO
USE YOMFPC   , ONLY : NFPINPHY
USE PTRFPB2  , ONLY : NFPVT0
USE YOMRFPB  , ONLY : RFPBUF
USE YOMFPDIM , ONLY : NFPBFOUT
USE YOMPHY   , ONLY : TPHY
USE YOEPHY   , ONLY : TEPHY

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (TFPGEO),  INTENT(IN) :: YDFPGEO
TYPE(TEPHY)       ,INTENT(IN) :: YDEPHY
TYPE(TPHY)        ,INTENT(IN) :: YDPHY
TYPE(TPHY1)       ,INTENT(IN) :: YDPHY1
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFP(YDFPGEO%NFPROMA,NFPBFOUT,YDFPGEO%NFPBLOCS)
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LDFPOSHOR
INTEGER(KIND=JPIM),INTENT(IN) :: KFPCLI
INTEGER(KIND=JPIM),INTENT(IN) :: KFPLAKE
INTEGER(KIND=JPIM),INTENT(IN), OPTIONAL :: KWIC(:,:)
REAL(KIND=JPRB)   ,INTENT(IN), OPTIONAL :: PAUX(:,:,:)

!     ------------------------------------------------------------------

!     * output climatology and geometry:
REAL(KIND=JPRB) :: Z1SGM2(YDFPGEO%NFPROMA),ZAUX(0,0)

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
ASSOCIATE(NFPBLOCS=>YDFPGEO%NFPBLOCS, NFPROMA=>YDFPGEO%NFPROMA, NFPEND=>YDFPGEO%NFPEND, &
 & RFPGM=>YDFPGEO%RFPGM, RFPNORX=>YDFPGEO%RFPNORX, RFPNORY=>YDFPGEO%RFPNORY)

!     ------------------------------------------------------------------

CALL GSTATS(1911,0)

!     ------------------------------------------------------------------

!*       1. CORRECTION OF INTERPOLATED/BIPERIODICIZED DATA 
!           ----------------------------------------------

DO JBLOC=1,NFPBLOCS

  IST =1
  IEND=NFPEND(JBLOC)

    IF (LDFPOSHOR) THEN
      DO JFP=IST,IEND
        Z1SGM2(JFP)=1.0_JPRB/(RFPGM(JFP,JBLOC)**2)
      ENDDO
    ENDIF

  IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN

    IF (LDFPOSHOR) THEN
      ! Corrections afer interpolations : 
      CALL FPCORDYN(NFPBFOUT,IST,IEND,PFP(:,:,JBLOC),NFPROMA)
      ! Go to output geometry : 
      CALL FPGEO(IST,IEND,NFPROMA,RFPNORX(:,JBLOC),RFPNORY(:,JBLOC),Z1SGM2,NFPBFOUT,PFP(:,:,JBLOC),CDCONF)
    ENDIF

  ELSE

    ! Overwrite constant fields with climatology : 
    IF (KFPCLI > 0) THEN
      CALL FPCLIPHY(NFPBFOUT,IST,IEND,NFPROMA,NFPVSO,PCLI=RFPBUF(:,:,JBLOC),PROW=PFP(:,:,JBLOC))
    ENDIF

    LLAUX = CDCONF=='P' .AND. NFPVT0 > 0 .AND. (PRESENT(PAUX))

    ! Compute pronostic fields : 
    IF (LDFPOSHOR) THEN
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
    IF ((LDFPOSHOR.OR.KFPCLI > 0) .AND. (YDEPHY%LEPHYS.OR.YDPHY%LMPHYS)) THEN
      IF (LLAUX) THEN
        IF (KFPLAKE /= 0) THEN
          CALL FPCORPHY(YDEPHY,YDPHY,YDPHY1,IST,IEND,NFPROMA,LDFPOSHOR,NFPBFOUT,KFPLAKE,KFPCLI, &
           & PFP(:,:,JBLOC),NFPVT0,PAUX(:,:,JBLOC),NFPVSO,RFPBUF(:,:,JBLOC),LLAUX,KWIC=KWIC(:,JBLOC))
        ELSE
          CALL FPCORPHY(YDEPHY,YDPHY,YDPHY1,IST,IEND,NFPROMA,LDFPOSHOR,NFPBFOUT,KFPLAKE,KFPCLI, &
           & PFP(:,:,JBLOC),NFPVT0,PAUX(:,:,JBLOC),NFPVSO,RFPBUF(:,:,JBLOC),LLAUX)
        ENDIF
      ELSE
        IF (KFPLAKE /= 0) THEN
          CALL FPCORPHY(YDEPHY,YDPHY,YDPHY1,IST,IEND,NFPROMA,LDFPOSHOR,NFPBFOUT,KFPLAKE,KFPCLI,&
           & PFP(:,:,JBLOC),NFPVT0,ZAUX,NFPVSO,RFPBUF(:,:,JBLOC),LLAUX,KWIC=KWIC(:,JBLOC))
        ELSE
          CALL FPCORPHY(YDEPHY,YDPHY,YDPHY1,IST,IEND,NFPROMA,LDFPOSHOR,NFPBFOUT,KFPLAKE,KFPCLI,&
           & PFP(:,:,JBLOC),NFPVT0,ZAUX,NFPVSO,RFPBUF(:,:,JBLOC),LLAUX)
        ENDIF
      ENDIF
    ENDIF

    ! Go to output geometry
    IF (LDFPOSHOR) THEN
      CALL FPGEO(IST,IEND,NFPROMA,RFPNORX(:,JBLOC),RFPNORY(:,JBLOC),Z1SGM2,NFPBFOUT,PFP(:,:,JBLOC),CDCONF)
    ENDIF

  ENDIF

ENDDO

CALL GSTATS(1911,1)

!-----------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FPOSHORLAG',1,ZHOOK_HANDLE)
END SUBROUTINE FPOSHORLAG
