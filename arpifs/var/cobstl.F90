SUBROUTINE COBSTL(KSTART,KPROF,KSTGLO,PB1 &
                 &,PGNORDL,PGNORDM,PGM,POROG,PRCORI &
                 &,PUT,PVT,PTT,PQT,PO3T,PSPT &
                 &,PLT,PIT,PAT)

!**** *COBSTL* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS

!     Interface.
!     ----------
!        *CALL* *COBSTL(...)

!        Explicit arguments :
!        --------------------
!        PB1       : fields buffer for horiz interpolation at obs points
!        PUT       : zonal wind
!        PVT       : meridional
!        PTT       : temperature
!        PQT       : humidity
!        PO3T      : ozone
!        PSPT      : surface pressure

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
!        R. El Khatib : 01-08-07 Pruning options
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,&
            &NFTHER   ,NPROMA   ,&
            &LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMDPHY  , ONLY : NGP      ,NVRADF    ,NVCLIV  
USE YOMCT0   , ONLY : NCONF    ,LOBSC1   ,LRPLANE
USE YOMCT0B  , ONLY : LECMWF
USE YOMSC2   , ONLY : NFLDOBB1
USE YOEPHY   , ONLY : LEPHYS
USE YOMPHY   , ONLY : LSOLV    ,LFGEL
USE TRAJ_CONST, ONLY: MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,MVFITM5  ,&
            &MVFVEG5 ,MVVARG5  ,MVVSAB5  ,MVVHV5   ,MVVZ0H5  ,&
            &MVFTVL5 ,MVFCVL5  ,MVFTVH5  ,MVFCVH5  ,MVFCI5
USE PTRGP0   , ONLY : MQLINU0  ,MFSNNU0  ,MTRENU0
USE PTRGP5   , ONLY : MWRENU5
USE PTRGPD   , ONLY : MVFZ0F

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KSTART
INTEGER_M :: KSTGLO

REAL_B :: PB1(NPROMA,NFLDOBB1)
REAL_B :: PGNORDL(NPROMA),PGNORDM(NPROMA)
REAL_B :: PGM(NPROMA),POROG(NPROMA),PRCORI (NPROMA)
REAL_B :: PSPT(NPROMA)
REAL_B, DIMENSION(NPROMA,NFLEVG) ::PUT,PVT,PTT,PQT,PO3T,PLT,PIT,PAT

REAL_B :: ZGP(NPROMA,NGP),ZGM(NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENDC, ILEVCC, ILEVCIW,&
             &ILEVCLW, ILEVO3, ILEVQ, ILEVT, ILEVU, ILEVV, &
             &IOBB1AL, IOBB1ARG, IOBB1CC, IOBB1CIW, IOBB1CLW, &
             &IOBB1CO, IOBB1DL, IOBB1DM, IOBB1EM, IOBB1HV, &
             &IOBB1LS, IOBB1O3, IOBB1OR, IOBB1PRS, IOBB1PRW, &
             &IOBB1Q, IOBB1SAB, IOBB1SN, IOBB1SP, IOBB1T, &
             &IOBB1TS, IOBB1U, IOBB1V, IOBB1VG, &
             &IOBB1CI, IOBB1CVH, IOBB1CVL, IOBB1TVH, IOBB1TVL, &
             &IOBB1WL, &
             &IOBB1WS, IOBB1Z0, IOBB1Z0H, IOBBUF1, IPCT, &
             &IPCTY, IST, ISTC, IX, IY, J, JGL, JLEV, JROF


!    -------------------------------------------------------------------
!*       1.    SET-UP.
!              -------

IPCT  = 1

IST   = KSTART
IEND  = KPROF
ISTC  = KSTART
IENDC = KPROF

!    -------------------------------------------------------------------
!*       2.    Interface to global arrays.
!              ---------------------------

!*       2.1   PREPARE MAPPING FACTOR

DO JROF = IST , IEND
  ZGM(JROF) = PGM(JROF)
ENDDO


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

ZGP(:,:)=_ZERO_

!    -------------------------------------------------------------------
!*       3.    FILL OBBUFFERS.
!              ---------------

!*       3.0   PRESET PB1
!                 Preset PB1 in case not all fields are filled to
!                 avoid floating point errors in subsequent code
PB1(:,:)=_ZERO_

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
  DO JROF = IST , IEND
    PB1(JROF,ILEVU) = PUT (JROF,JLEV) * ZGM(JROF)
    PB1(JROF,ILEVV) = PVT (JROF,JLEV) * ZGM(JROF)

    IF(NFTHER /= 0) THEN
      PB1(JROF,ILEVT) = PTT(JROF,JLEV)
    ELSE
      PB1(JROF,ILEVT) = _ZERO_
    ENDIF

    IF(LGPQ .OR. LSPQ ) THEN
      PB1(JROF,ILEVQ) = PQT(JROF,JLEV)
    ELSE
      PB1(JROF,ILEVQ) = _ZERO_
    ENDIF

    IF(LGPO3.OR.LSPO3) THEN
      PB1(JROF,ILEVO3) = PO3T(JROF,JLEV)
    ELSE
      PB1(JROF,ILEVO3) = _ZERO_
    ENDIF

    IF(LGPL .OR. LSPL) THEN
      PB1(JROF,ILEVCLW) = PLT(JROF,JLEV)
    ELSE
      PB1(JROF,ILEVCLW) = _ZERO_
    ENDIF

    IF(LGPI .OR. LSPI) THEN
      PB1(JROF,ILEVCIW) = PIT(JROF,JLEV)
    ELSE
      PB1(JROF,ILEVCIW) = _ZERO_
    ENDIF

    IF(LGPA .OR. LSPA) THEN
      PB1(JROF,ILEVCC ) = PAT(JROF,JLEV)
    ELSE
      PB1(JROF,ILEVCC ) = _ZERO_
    ENDIF
  ENDDO
ENDDO

!*       3.2   SURFACE PRESSURE

!         In barotropic vorticity model we may use PSPT to hold z500 data
IF ( (MOD(NCONF,100) /= 22.AND. NCONF /= 202) .OR.&
!              trick to avoid testing PSPT5
      &ABS(PSPT(IST)) < 20000._JPRB )     THEN
  DO JROF = IST , IEND
    PB1(JROF,IOBB1SP) = PSPT(JROF)
  ENDDO
ENDIF

!*       3.3   PHYSICAL AND CONSTANT FIELDS

!     Security : no surface in vorticity model
IF ( MOD(NCONF,100) /= 22.AND. NCONF /= 202 ) THEN

!       Orography & Coriolis factor are constants
!     WARNING here we put their TRAJECTORY values because there is no
!     clean separation between traj/pert arrays in SLINT for those fields
!     This is dirty, should be corrected by putting ECOROG etc. in YOMMVO (FB)
!     Yes yes, but where is YOMMVO ? (PV)
  DO JROF = IST , IEND
    PB1(JROF,IOBB1OR) = POROG(JROF)
    PB1(JROF,IOBB1CO) = PRCORI(JROF)
    PB1(JROF,IOBB1DL) = PGNORDL(JROF)
    PB1(JROF,IOBB1DM) = PGNORDM(JROF)
  ENDDO

  DO JROF = IST , IEND
!          Note: there is no TL code for Canari obs, nor for LSOLV fields
    PB1(JROF,IOBB1TS) = ZGP(JROF,MTRENU0 )
    PB1(JROF,IOBB1WS) = ZGP(JROF,MQLINU0 )
    PB1(JROF,IOBB1SN) = ZGP(JROF,MFSNNU0 )
    PB1(JROF,IOBB1Z0) = ZGP(JROF,MVFZ0F  )
!          Note: WL,ALBF,EMISF,FITM and FVEG are constants
    PB1(JROF,IOBB1WL) = _ZERO_
!     WARNING here we put their TRAJECTORY values because there is no
!     clean separation between traj/pert arrays in SLINT for those fields
!     This is dirty, should be corrected by putting ECOROG etc. in YOMMVO (FB)
    PB1(JROF,IOBB1AL) = ZGP(JROF,MVFALBF5 )
    PB1(JROF,IOBB1EM) = ZGP(JROF,MVFEMISF5)
    PB1(JROF,IOBB1LS) = ZGP(JROF,MVFITM5  )
    IF (LECMWF) THEN
      PB1(JROF,IOBB1CI) = ZGP(JROF,MVFCI5)
      PB1(JROF,IOBB1CVH) = ZGP(JROF,MVFCVH5)
      PB1(JROF,IOBB1CVL) = ZGP(JROF,MVFCVL5)
      PB1(JROF,IOBB1TVH) = ZGP(JROF,MVFTVH5)
      PB1(JROF,IOBB1TVL) = ZGP(JROF,MVFTVL5)
    ELSE
      PB1(JROF,IOBB1VG) = ZGP(JROF,MVFVEG5  )
    ENDIF
    IF ( LSOLV ) THEN
      PB1(JROF,IOBB1ARG) = ZGP(JROF,MVVARG5)
      PB1(JROF,IOBB1SAB) = ZGP(JROF,MVVSAB5)
      PB1(JROF,IOBB1HV ) = ZGP(JROF,MVVHV5)
      IF (NVCLIV >= 8) THEN
        PB1(JROF,IOBB1Z0H) = ZGP(JROF,MVVZ0H5)
      ENDIF
      IF (LFGEL) THEN
        PB1(JROF,IOBB1SAB) = ZGP(JROF,MWRENU5+2)
      ENDIF
    ENDIF
  ENDDO
ENDIF

!    -------------------------------------------------------------------
RETURN
END SUBROUTINE COBSTL
