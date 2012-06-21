SUBROUTINE COBSAD(KSTART,KPROF,KSTGLO,KPROFE,PGM,&
 & PGMV,PGMVS,PGFL,&
 & PB1,CDLOCK)  

!**** *COBSAD* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS

!     Interface.
!     ----------
!        *CALL* *COBSAD(...)

!        Explicit arguments :
!        --------------------
!        PB1       : fields buffer for horiz interpolation at obs points

!     Author.
!     -------
!        Mats Hamrud and Drasko Vasiljevic  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 92-03-31
!     F.Bouttier  92-12-01 : Securities for small models
!     V.Casse     93-05    : cleaning and use of GT1 and GPP for CANAR
!     M.Hamrud    95-03-01 : (F90 re-write)
!     V.Casse     96-12    : interpolation in the model geometry
!     L. Isaksen  96-02-20 : Adapted for Message Passing
!     E.Andersson 97-11-17 : Introduce CIW and O3
!     E.Holm      98-01-05 : Include logical switch LSPO3 for ozone
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!       - removal of LRPOLE in YOMCT0.
!       - removal of code under LRPOLE.
!       - use routine INIPEX.
!     C. Fischer   03-06-03 : add kprofe for LAM/Jo gridpoint scan
!     M.Hamrud    03-08-01 : GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    18-Mar-2004 Option for model bias
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NPROMA   
USE YOMSC2   , ONLY : NFLDOBB1
USE YOMMP    , ONLY : NSLCORE  ,NASLB1
USE YOMGMV   , ONLY : NDIMGMV  ,NDIMGMVS ,YT0
USE YOM_YGFL , ONLY : YGFL ,YQ, YL, YI, YO3, YA
USE YOMVAR, ONLY: LMODERR
USE MODEL_ERROR, ONLY: LMODBIAS, GPMODERR
USE GRIDPOINT_FIELDS

!    -------------------------------------------------------------------

IMPLICIT NONE

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROFE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(NASLB1,NFLDOBB1) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 
! * INPUT-TEST:
! * LOCAL ARRAYS:
!REAL_B :: ZGP(NPROMA,NGP)
INTEGER(KIND=JPIM) :: ISLCORE(KPROF)

INTEGER(KIND=JPIM) :: IEND, IENDC, ILEVCC, ILEVCIW,&
 & ILEVCLW, ILEVO3, ILEVQ, ILEVT, ILEVU, ILEVV, &
 & IOBB1CC, IOBB1CIW, IOBB1CLW, IOBB1O3, IOBB1Q, &
 & IOBB1SP, IOBB1T, IOBB1U, IOBB1V, IOBBUF1, &
 & IPCT, IST, ISTC, JLEV, JROF,IROF, iblk
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('COBSAD',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'COBSAD') CALL ABOR1('COBSAD: BAD NUMBER OF ARGUMENTS!')

!    -------------------------------------------------------------------
!*       1.    SET-UP.
!              ------

IPCT = 1
IST   = KSTART
IEND  = KPROF
ISTC  = KSTART
IENDC = KPROFE

!    -------------------------------------------------------------------
!*       2.    Interface to global arrays.
!              --------------------------

IOBBUF1 = 1
IOBB1U  = IOBBUF1
IOBB1V  = IOBB1U   +NFLEVG
IOBB1T  = IOBB1V   +NFLEVG
IOBB1Q  = IOBB1T   +NFLEVG
IOBB1SP = IOBB1Q   +NFLEVG
IOBB1O3 = IOBB1SP  +1
IOBB1CLW= IOBB1O3  +NFLEVG
IOBB1CIW= IOBB1CLW +NFLEVG
IOBB1CC = IOBB1CIW +NFLEVG
!      IOBB1TS = IOBB1SP  +1
!      IOBB1WS = IOBB1TS  +1
!      IOBB1SN = IOBB1WS  +1
!      IOBB1Z0 = IOBB1SN  +1
!      IOBB1WL = IOBB1Z0  +1
!      IOBB1OR = IOBB1WL  +1
!      IOBB1CO = IOBB1OR  +1
!      IOBB1AL = IOBB1CO  +1
!      IOBB1EM = IOBB1AL  +1
!      IOBB1LS = IOBB1EM  +1
!      IOBB1VG = IOBB1LS  +1
!      IF (LSOLV) THEN
!        IOBB1ARG = IOBB1PRS +1
!        IOBB1SAB = IOBB1ARG +1
!        IOBB1HV  = IOBB1SAB +1
!        IOBB1Z0H = IOBB1HV  +1
!      ENDIF

!        2.3.0 INITIALIZE SURFACE FIELDS

!ZGP(:,:)=_ZERO_

!    -------------------------------------------------------------------
!*       4.    FILL OBBUFFERS.
!              --------------

DO JROF = IST , IEND
  IROF = NSLCORE(KSTGLO+JROF-1)
  ISLCORE(JROF)=IROF
ENDDO
!*       4.1   COPY
!              WIND : MAP FACTOR (V.Casse)
!              T and Q : if exist
!              WC and CC : if exist

DO JLEV = 1 , NFLEVG
  ILEVU   = IOBB1U  + JLEV-1
  ILEVV   = IOBB1V  + JLEV-1
  ILEVT   = IOBB1T  + JLEV-1
  ILEVQ   = IOBB1Q  + JLEV-1
  ILEVO3  = IOBB1O3 + JLEV-1
  ILEVCLW = IOBB1CLW+ JLEV-1
  ILEVCIW = IOBB1CIW+ JLEV-1
  ILEVCC  = IOBB1CC + JLEV-1
  DO JROF = IST , IEND
    IROF = ISLCORE(JROF)
    PGMV(JROF,JLEV,YT0%MU) = PGMV(JROF,JLEV,YT0%MU)+PB1(IROF,ILEVU)*PGM(JROF)
    PGMV(JROF,JLEV,YT0%MV) = PGMV(JROF,JLEV,YT0%MV)+PB1(IROF,ILEVV)*PGM(JROF)

    IF(NFTHER /= 0) THEN
      PGMV(JROF,JLEV,YT0%MT) = PGMV(JROF,JLEV,YT0%MT)+PB1(IROF,ILEVT)
    ENDIF

    IF(YQ%LACTIVE) THEN
      PGFL(JROF,JLEV,YQ%MP)  = PGFL(JROF,JLEV,YQ%MP) + PB1(IROF,ILEVQ)
    ENDIF

    IF(YO3%LACTIVE) THEN
      PGFL(JROF,JLEV,YO3%MP) = PGFL(JROF,JLEV,YO3%MP) + PB1(IROF,ILEVO3)
    ENDIF

    IF(YL%LACTIVE) THEN
      PGFL(JROF,JLEV,YL%MP)  = PGFL(JROF,JLEV,YL%MP) + PB1(IROF,ILEVCLW)
    ENDIF

    IF(YI%LACTIVE) THEN
      PGFL(JROF,JLEV,YI%MP)  = PGFL(JROF,JLEV,YI%MP) + PB1(IROF,ILEVCIW)
    ENDIF

    IF(YA%LACTIVE) THEN
      PGFL(JROF,JLEV,YA%MP)  = PGFL(JROF,JLEV,YA%MP) + PB1(IROF,ILEVCC )
    ENDIF
  ENDDO
ENDDO

!*       4.2   SURFACE PRESSURE

DO JROF = IST , IEND
  IROF = ISLCORE(JROF)
  PGMVS(JROF,YT0%MSP) = PGMVS(JROF,YT0%MSP) + PB1(IROF,IOBB1SP)
ENDDO

! Add model bias
! --------------
IF (LMODERR.AND.LMODBIAS) THEN
  IBLK=(KSTGLO-1)/NPROMA+1

  IF (.NOT.ASSOCIATED(GPMODERR%W_U)) CALL ABOR1('COBSAD: W_U not associated')
  IF (.NOT.ASSOCIATED(GPMODERR%W_V)) CALL ABOR1('COBSAD: W_V not associated')
  IF (.NOT.ASSOCIATED(GPMODERR%TEM)) CALL ABOR1('COBSAD: TEM not associated')
  IF (.NOT.ASSOCIATED(GPMODERR%HUM)) CALL ABOR1('COBSAD: HUM not associated')
  IF (.NOT.ASSOCIATED(GPMODERR%SPR)) CALL ABOR1('COBSAD: SPR not associated')
  IF (.NOT.ASSOCIATED(GPMODERR%OZN).AND.YO3%LACTIVE) &
    & CALL ABOR1('COBSAD: OZN not associated')

  DO JLEV = 1 , NFLEVG
    ILEVU  = IOBB1U  + JLEV-1
    ILEVV  = IOBB1V  + JLEV-1
    ILEVT  = IOBB1T  + JLEV-1
    ILEVQ  = IOBB1Q  + JLEV-1
    ILEVO3 = IOBB1O3 + JLEV-1

    DO JROF = IST , IEND
      IROF = ISLCORE(JROF)

      GPMODERR%W_U(jrof,jlev,iblk) = GPMODERR%W_U(jrof,jlev,iblk) &
                                 & + PB1(IROF,ILEVU) * PGM(JROF)  
      GPMODERR%W_V(jrof,jlev,iblk) = GPMODERR%W_V(jrof,jlev,iblk) &
                                 & + PB1(IROF,ILEVV) * PGM(JROF)  

      GPMODERR%TEM(jrof,jlev,iblk) = GPMODERR%TEM(jrof,jlev,iblk) &
                                 & + PB1(IROF,ILEVT)
      GPMODERR%HUM(jrof,jlev,iblk) = GPMODERR%HUM(jrof,jlev,iblk) &
                                 & + PB1(IROF,ILEVQ)

      IF (YO3%LACTIVE) THEN
        GPMODERR%OZN(jrof,jlev,iblk) = GPMODERR%OZN(jrof,jlev,iblk) &
                                   & + PB1(IROF,ILEVO3)
      ENDIF
    ENDDO
  ENDDO

  DO JROF = IST , IEND
    IROF = ISLCORE(JROF)
    GPMODERR%SPR(jrof,iblk) = GPMODERR%SPR(jrof,iblk) + PB1(IROF,IOBB1SP)
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('COBSAD',1,ZHOOK_HANDLE)

!*       4.3   PHYSICAL AND CONSTANT FIELDS

!       Orography & Coriolis factor are constants

!        DO JROF = IST , IEND
!          IROF = ISLCORE(JROF)
!          IF (LECMWF) THEN
!            ZGP(JROF,MQLINU0)=ZGP(JROF,MQLINU0)+PB1(IROF,IOBB1WS)
!          ELSE
!            ZGP(JROF,MWRENU0)=ZGP(JROF,MWRENU0)+PB1(IROF,IOBB1WS)
!          ENDIF
!          ZGP(JROF,MTRENU0)=ZGP(JROF,MTRENU0)+PB1(IROF,IOBB1TS)
!          ZGP(JROF,MFSNNU0)=ZGP(JROF,MFSNNU0)+PB1(IROF,IOBB1SN)
!          ZGP(JROF,MVFZ0F )=ZGP(JROF,MVFZ0F )+PB1(IROF,IOBB1Z0)
!          Note: there is no AD code for Canari obs, nor for LSOLV fields
!          Note: WL,ALBF,EMISF,FITM and FVEG are constants
!        ENDDO
!      ENDIF

!*       4.4   PRESET PB1

!    -------------------------------------------------------------------
!*       5.    READ SURFACE FIELDS.
!              -------------------

!               TL/AD note :
!      The gridpoint fields are not yet part of the control variable.
!      However they are allocated and (should be) processed as if the gridpoint
!      perturbations were actually used in the observation operators.
!      Here the gridpoint perturbations are set to zero (TL of constants).
!      In the future they should be read from some 'perturbed gridpoint'
!      buffers using a SC2RDG (hence written using an additive SC2WRG
!      in the AD like in the comment below.        (F.B.)

!CC         CALL SC2RDG(...read existing gridpoint perturb...)
!CC          (...add ZGP to it...)
!CC         CALL SC2WRG(...write to gridpoint perturb...)

!CC      ZGP(:,:)=0.

!    -------------------------------------------------------------------

END SUBROUTINE COBSAD
