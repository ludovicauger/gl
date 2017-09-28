SUBROUTINE PREFPBIPOS(YDML_PHY_MF,KBLOC,KST,KEND,KFPROMA,LDFPOSHOR,KFIELDS,CDCONF,PDATA,PBUF)

!**** *PREFPBIPOS*  - Prepare to fill biperiodicisation buffer (Aladin-Fullpos)

!     PURPOSE.
!     --------

!      To extract the necessary fields to fill the buffer
!      which contains the fields to be biperiodicised.

!**   INTERFACE.
!     ----------
!       *CALL* *PREFPBIPOS(...)*

!        EXPLICIT ARGUMENTS
!        ------------------
!        KBLOC   : bloc number
!        KST     : start index in row
!        KEND    : end index in row
!       KFPROMA : maximum number of gridpoint in row
!       LDFPOSHOR: .TRUE. if actual horizontal interpolations
!        KFIELDS : number of fields
!        CDCONF  : Configuration of work
!                 'A' : gridoint dynamic fields
!                 'F' : spectrally fitted dynamic fields
!                 'B' : all dynamic fields
!                 'G' : auxilary surface fields
!                 'P' : surface fields
!        PDATA   : Input data
!        PBUF    : Input biperiodicization buffer

!        IMPLICIT ARGUMENTS
!        ------------------
!          See above USE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls FPFILLB

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      G. Radnoti
!      980909 ORIGINAL

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 27-Sep-2013 Cleaning
!     ------------------------------------------------------------------

USE MODEL_PHYSICS_MF_MOD , ONLY : MODEL_PHYSICS_MF_TYPE
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PTRFPB2  , ONLY : NFPVT0
USE YOMRFPB  , ONLY : RFPBUF
USE YOMPFPB  , ONLY : GFPBUF
USE PTRFP4   , ONLY : YRQGFP
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN  ,NFPTRDYN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL_PHYSICS_MF_TYPE),INTENT(IN):: YDML_PHY_MF
INTEGER(KIND=JPIM),INTENT(IN)    :: KBLOC
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA
LOGICAL           ,INTENT(IN)    :: LDFPOSHOR
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDATA(:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PBUF(:,:) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZAUX(KFPROMA,NFPVT0)   ! row of auxilary fields

INTEGER(KIND=JPIM) :: JF, IPTR, IJ, JL, JI

INTEGER(KIND=JPIM) :: ICOD(KFIELDS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fpfillb.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREFPBIPOS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!     2. Read input fields & fields codes

SELECT CASE (CDCONF)

CASE ('A') ! Dynamics / gp fields

  IPTR=0
  DO JF=1,NFPOSDYN
    IJ=NFPTRDYN(JF)
    IF(QFPTYPE%ISF(IJ) == 0) THEN
      DO JL=1,QFPTYPE%ILEV(IJ)
        IPTR=IPTR+1
        ICOD(IPTR)=IJ
      ENDDO
    ENDIF
  ENDDO
  IF (IPTR /= KFIELDS) CALL ABOR1('PREFPBIPOS : INTERNAL ERROR IN IPTR')
  CALL FPFILLB(YDML_PHY_MF,KST,KEND,KFPROMA,LDFPOSHOR,PDATA(:,:),ICOD,RFPBUF(:,:,KBLOC),ZAUX,CDCONF,KFIELDS,PBUF(:,:))

CASE ('F') ! Dynamics / fitted fields

  IPTR=0
  DO JF=1,NFPOSDYN
    IJ=NFPTRDYN(JF)
    IF (QFPTYPE%ISF(IJ) >= 1) THEN
      DO JL=1,QFPTYPE%ILEV(IJ)
        IPTR=IPTR+1
        ICOD(IPTR)=IJ
      ENDDO
    ENDIF
  ENDDO
  IF (IPTR /= KFIELDS) CALL ABOR1('PREFPBIPOS : INTERNAL ERROR IN IPTR')
  CALL FPFILLB(YDML_PHY_MF,KST,KEND,KFPROMA,LDFPOSHOR,PDATA(:,:),ICOD,RFPBUF(:,:,KBLOC),ZAUX,CDCONF,KFIELDS,PBUF(:,:))

CASE ('B') ! Dynamics / gp fields

  IPTR=0
  DO JF=1,NFPOSDYN
    IJ=NFPTRDYN(JF)
    DO JL=1,QFPTYPE%ILEV(IJ)
      IPTR=IPTR+1
      ICOD(IPTR)=IJ
    ENDDO
  ENDDO
  IF (IPTR /= KFIELDS) CALL ABOR1('PREFPBIPOS : INTERNAL ERROR IN IPTR')
  CALL FPFILLB(YDML_PHY_MF,KST,KEND,KFPROMA,LDFPOSHOR,PDATA(:,:),ICOD,RFPBUF(:,:,KBLOC),ZAUX,CDCONF,KFIELDS,PBUF(:,:))

CASE ('G') ! Auxilary surface fields
    
  DO JF=1,KFIELDS
    ICOD(JF)=YRQGFP%ICOD(JF)
  ENDDO
  CALL FPFILLB(YDML_PHY_MF,KST,KEND,KFPROMA,LDFPOSHOR,PDATA(:,:),ICOD,RFPBUF(:,:,KBLOC),ZAUX,CDCONF,KFIELDS,PBUF(:,:))

CASE ('P') ! Main surface fields

  DO JF=1,KFIELDS
    ICOD(JF)=YRQGFP%ICOD(JF)
  ENDDO
  IF (NFPVT0 > 0) THEN
    DO JF=1,NFPVT0
      DO JI=KST,KEND
        ZAUX(JI,JF)=GFPBUF(JI,JF,KBLOC)
      ENDDO
    ENDDO
  ENDIF
  CALL FPFILLB(YDML_PHY_MF,KST,KEND,KFPROMA,LDFPOSHOR,PDATA(:,:),ICOD,RFPBUF(:,:,KBLOC),ZAUX,CDCONF,KFIELDS,PBUF(:,:))

CASE DEFAULT

  CALL ABOR1('PREFPBIPOS : UNKNOWN CONFIGURATION')

END SELECT

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PREFPBIPOS',1,ZHOOK_HANDLE)
END SUBROUTINE PREFPBIPOS
