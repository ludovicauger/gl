SUBROUTINE COBSTL(KSTART,KPROF,KSTGLO,KPROFE,&
 & PGNORDL,PGNORDM,PGM,POROG,PRCORI,&
 & PGMV,PGMVS,PGFL,&
 & PB1,CDLOCK)  

!**** *COBSTL* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS

!     Interface.
!     ----------
!        *CALL* *COBSTL(...)

!        Explicit arguments :
!        --------------------
!        PB1       : fields buffer for horiz interpolation at obs points

!     Author.
!     -------
!        F. Bouttier *ECMWF*

!     Modifications.
!     --------------
!      Original     95-12-05 : according to cobs (Hamrud,Vasiljevic,Casse)
!      L. Isaksen   96-02-20 : NFLEV --> NFLEVG
!      E. Andersson 97-11-17 : Introduce CIW and O3
!      E.Holm       98-01-05 : Include logical switch LSPO3 for ozone
!      Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!       - removal of LRPOLE in YOMCT0.
!       - removal of code under LRPOLE.
!       - use routine INIPEX.
!      P.Moll       99-08-03 : implementation of achmt in cy21t1
!      P.Viterbo    99-09-01 : Surface tiles
!      R. El Khatib : 01-08-07 Pruning options
!     C. Fischer   03-06-03 : add kprofe for LAM/Jo gridpoint scan
!      M.Hamrud     03-08-01 : GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    18-Mar-2004 Option for model bias
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NPROMA 
USE YOMCT0B  , ONLY : LECMWF
USE YOMSC2   , ONLY : NFLDOBB1
USE YOMPHY   , ONLY : LSOLV    
USE YOMMP    , ONLY : NSLCORE   ,NASLB1
USE YOMGMV   , ONLY : NDIMGMV   ,NDIMGMVS,YT0
USE YOM_YGFL , ONLY : YGFL ,YQ, YL, YI, YO3, YA
USE YOMVAR, ONLY: LMODERR
USE MODEL_ERROR, ONLY: LMODBIAS, GPMODERR
USE GRIDPOINT_FIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROFE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(NASLB1,NFLDOBB1) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 
! * INPUT-TEST:
!!!REAL_B :: ZGP(NPROMA,NGP)
INTEGER(KIND=JPIM) :: ISLCORE(KPROF)

INTEGER(KIND=JPIM) :: IEND, IENDC, ILEVCC, ILEVCIW,&
 & ILEVCLW, ILEVO3, ILEVQ, ILEVT, ILEVU, ILEVV, &
 & IOBB1AL, IOBB1ARG, IOBB1CC, IOBB1CIW, IOBB1CLW, &
 & IOBB1CO, IOBB1DL, IOBB1DM, IOBB1EM, IOBB1HV, &
 & IOBB1LS, IOBB1O3, IOBB1OR, IOBB1PRS, IOBB1PRW, &
 & IOBB1Q, IOBB1SAB, IOBB1SN, IOBB1SP, IOBB1T, &
 & IOBB1TS, IOBB1U, IOBB1V, IOBB1VG, &
 & IOBB1CI, IOBB1CVH, IOBB1CVL, IOBB1TVH, IOBB1TVL, &
 & IOBB1WL, &
 & IOBB1WS, IOBB1Z0, IOBB1Z0H, IOBBUF1, IPCT, IST, ISTC, JLEV, JROF,IROF, &
 & ISTF,JFLD, iblk
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('COBSTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'COBSTL') CALL ABOR1('COBSTL: BAD NUMBER OF ARGUMENTS!')

!    -------------------------------------------------------------------
!*       1.    SET-UP.
!              -------

IPCT  = 1

IST   = KSTART
IEND  = KPROF
ISTC  = KSTART
IENDC = KPROFE

!    -------------------------------------------------------------------
!*       2.    Interface to global arrays.
!              ---------------------------

!*       2.1   PREPARE MAPPING FACTOR

IOBBUF1 = 1
IOBB1U  = IOBBUF1
IOBB1V  = IOBB1U   + NFLEVG
IOBB1T  = IOBB1V   + NFLEVG
IOBB1Q  = IOBB1T   + NFLEVG
IOBB1O3 = IOBB1Q   + NFLEVG
IOBB1CLW= IOBB1O3  + NFLEVG
IOBB1CIW= IOBB1CLW + NFLEVG
IOBB1CC = IOBB1CIW + NFLEVG
IOBB1SP = IOBB1CC  + NFLEVG
IOBB1TS = IOBB1SP  + 1
IOBB1WS = IOBB1TS  + 1
IOBB1SN = IOBB1WS  + 1
IOBB1Z0 = IOBB1SN  + 1
IOBB1WL = IOBB1Z0  + 1
IOBB1OR = IOBB1WL  + 1
IOBB1CO = IOBB1OR  + 1
IOBB1DL = IOBB1CO  + 1
IOBB1DM = IOBB1DL  + 1
IOBB1AL = IOBB1DM  + 1
IOBB1EM = IOBB1AL  + 1
IOBB1LS = IOBB1EM  + 1
IF (LECMWF) THEN
  IOBB1CI  = IOBB1LS + 1
  IOBB1CVH = IOBB1CI + 1
  IOBB1CVL = IOBB1CVH + 1
  IOBB1TVH = IOBB1CVL + 1
  IOBB1TVL = IOBB1TVH + 1
  IOBB1VG = IOBB1TVL
ELSE
  IOBB1VG = IOBB1LS  + 1
ENDIF
IOBB1PRW= IOBB1VG  + 1
IOBB1PRS= IOBB1PRW + 1
IF ( LSOLV ) THEN
  IOBB1ARG= IOBB1PRS + 1
  IOBB1SAB= IOBB1ARG + 1
  IOBB1HV = IOBB1SAB + 1
  IOBB1Z0H= IOBB1HV  + 1
ENDIF

!*       2.3   READ SURFACE FIELDS

!               TL/AD note :
!      The gridpoint fields are not yet part of the control variable.
!      However they are allocated and (should be) processed as if the gridpoint
!      perturbations were actually used in the observation operators.
!      Here the gridpoint perturbations are set to zero (TL of constants).
!      In the future they should be read from some 'perturbed gridpoint'
!      buffers using a SC2RDG (hence written using an additive SC2WRG
!      in the AD like in the comment below.        (F.B.)

!CC         CALL SC2RDG(GPPBUF,IPCT,???,ISTC,IENDC,ZGP)

!!!ZGP(:,:)=_ZERO_

!    -------------------------------------------------------------------
!*       3.    FILL OBBUFFERS.
!              ---------------

DO JROF = IST , IEND
  IROF = NSLCORE(KSTGLO+JROF-1)
  ISLCORE(JROF)=IROF
ENDDO
!*       3.0   PRESET PB1
!                 Preset PB1 in case not all fields are filled to
!                 avoid floating point errors in subsequent code
ISTF=1+8*NFLEVG+1
DO JFLD = ISTF , NFLDOBB1
  DO JROF = IST , IEND
    IROF = ISLCORE(JROF)
    PB1(IROF,JFLD) = 0.0_JPRB
  ENDDO
ENDDO

!*       3.1   COPY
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
!OCL NOVREC
  DO JROF = IST , IEND
    IROF = ISLCORE(JROF)
    PB1(IROF,ILEVU) = PGMV (JROF,JLEV,YT0%MU) * PGM(JROF)
    PB1(IROF,ILEVV) = PGMV (JROF,JLEV,YT0%MV) * PGM(JROF)

    IF(NFTHER /= 0) THEN
      PB1(IROF,ILEVT) = PGMV(JROF,JLEV,YT0%MT)
    ELSE
      PB1(IROF,ILEVT) = 0.0_JPRB
    ENDIF
    IF(YQ%LACTIVE) THEN
      PB1(IROF,ILEVQ) = PGFL(JROF,JLEV,YQ%MP)
    ELSE
      PB1(IROF,ILEVQ) = 0.0_JPRB
    ENDIF

    IF(YO3%LACTIVE) THEN
      PB1(IROF,ILEVO3) = PGFL(JROF,JLEV,YO3%MP)
    ELSE
      PB1(IROF,ILEVO3) = 0.0_JPRB
    ENDIF

    IF(YL%LACTIVE) THEN
      PB1(IROF,ILEVCLW) = PGFL(JROF,JLEV,YL%MP)
    ELSE
      PB1(IROF,ILEVCLW) = 0.0_JPRB
    ENDIF

    IF(YI%LACTIVE) THEN
      PB1(IROF,ILEVCIW) = PGFL(JROF,JLEV,YI%MP)
    ELSE
      PB1(IROF,ILEVCIW) = 0.0_JPRB
    ENDIF

    IF(YA%LACTIVE) THEN
      PB1(IROF,ILEVCC ) = PGFL(JROF,JLEV,YA%MP)
    ELSE
      PB1(IROF,ILEVCC ) = 0.0_JPRB
    ENDIF

  ENDDO
ENDDO

!*       3.2   SURFACE PRESSURE

DO JROF = IST , IEND
  IROF = ISLCORE(JROF)
  PB1(IROF,IOBB1SP) = PGMVS(JROF,YT0%MSP)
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

      PB1(IROF,ILEVU)=PB1(IROF,ILEVU) + GPMODERR%W_U(jrof,jlev,iblk)*PGM(JROF)
      PB1(IROF,ILEVV)=PB1(IROF,ILEVV) + GPMODERR%W_V(jrof,jlev,iblk)*PGM(JROF)

      PB1(IROF,ILEVT)=PB1(IROF,ILEVT) + GPMODERR%TEM(jrof,jlev,iblk)
      PB1(IROF,ILEVQ)=PB1(IROF,ILEVQ) + GPMODERR%HUM(jrof,jlev,iblk)

      IF (YO3%LACTIVE) THEN
        PB1(IROF,ILEVO3)=PB1(IROF,ILEVO3) + GPMODERR%OZN(jrof,jlev,iblk)
      ENDIF
    ENDDO
  ENDDO

  DO JROF = IST , IEND
    IROF = ISLCORE(JROF)
    PB1(IROF,IOBB1SP)=PB1(IROF,IOBB1SP) + GPMODERR%SPR(jrof,iblk)
  ENDDO
ENDIF

!*       3.3   PHYSICAL AND CONSTANT FIELDS

!       Orography & Coriolis factor are constants
!     WARNING here we put their TRAJECTORY values because there is no
!     clean separation between traj/pert arrays in SLINT for those fields
!     This is dirty, should be corrected by putting ECOROG etc. in YOMMVO (FB)
!     Yes yes, but where is YOMMVO ? (PV)
!OCL NOVREC
DO JROF = IST , IEND
  IROF = ISLCORE(JROF)
  PB1(IROF,IOBB1OR) = POROG(JROF)
  PB1(IROF,IOBB1CO) = PRCORI(JROF)
  PB1(IROF,IOBB1DL) = PGNORDL(JROF)
  PB1(IROF,IOBB1DM) = PGNORDM(JROF)
ENDDO

!!!!OCL NOVREC
!  DO JROF = IST , IEND
!          Note: there is no TL code for Canari obs, nor for LSOLV fields
!    IROF = ISLCORE(JROF)
!    PB1(IROF,IOBB1TS) = ZGP(JROF,MTRENU0 )
!    PB1(IROF,IOBB1WS) = ZGP(JROF,MQLINU0 )
!    PB1(IROF,IOBB1SN) = ZGP(JROF,MFSNNU0 )
!    PB1(IROF,IOBB1Z0) = ZGP(JROF,MVFZ0F  )

!          Note: WL,ALBF,EMISF,FITM and FVEG are constants
!    PB1(IROF,IOBB1WL) = _ZERO_
!     WARNING here we put their TRAJECTORY values because there is no
!     clean separation between traj/pert arrays in SLINT for those fields
!     This is dirty, should be corrected by putting ECOROG etc. in YOMMVO (FB)
!    PB1(IROF,IOBB1AL) = ZGP(JROF,MVFALBF5 )
!    PB1(IROF,IOBB1EM) = ZGP(JROF,MVFEMISF5)
!    PB1(IROF,IOBB1LS) = ZGP(JROF,MVFITM5  )

!    PB1(IROF,IOBB1AL) = _ZERO_
!    PB1(IROF,IOBB1EM) = _ZERO_
!    PB1(IROF,IOBB1LS) = ZGP(JROF,MVFITM5  )

!    IF (LECMWF) THEN
!      PB1(IROF,IOBB1CI) = ZGP(JROF,MVFCI5)
!      PB1(IROF,IOBB1CVH) = ZGP(JROF,MVFCVH5)
!      PB1(IROF,IOBB1CVL) = ZGP(JROF,MVFCVL5)
!      PB1(IROF,IOBB1TVH) = ZGP(JROF,MVFTVH5)
!      PB1(IROF,IOBB1TVL) = ZGP(JROF,MVFTVL5)
!    ELSE
!      PB1(IROF,IOBB1VG) = ZGP(JROF,MVFVEG5  )
!    ENDIF
!    IF ( LSOLV ) THEN
!      PB1(IROF,IOBB1ARG) = ZGP(JROF,MVVARG5)
!      PB1(IROF,IOBB1SAB) = ZGP(JROF,MVVSAB5)
!      PB1(IROF,IOBB1HV ) = ZGP(JROF,MVVHV5)
!      IF (NVCLIV >= 8) THEN
!        PB1(IROF,IOBB1Z0H) = ZGP(JROF,MVVZ0H5)
!      ENDIF
!      IF (LFGEL) THEN
!        PB1(IROF,IOBB1SAB) = ZGP(JROF,MWRENU5+2)
!      ENDIF
!    ENDIF
!  ENDDO

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('COBSTL',1,ZHOOK_HANDLE)
END SUBROUTINE COBSTL
