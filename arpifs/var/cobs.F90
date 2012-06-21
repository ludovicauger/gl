SUBROUTINE COBS(KSTART,KPROF,KSTGLO,PB1 &
               &,PGNORDL,PGNORDM,PESIG,PGM,POROG,PRCORI &
               &,PUT,PVT,PTT,PQT,PO3T,PSPT &
               &,PLT,PIT,PAT)

!**** *COBS* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS

!     Interface.
!     ---------
!        *CALL* *COBS(...)

!        Explicit arguments.
!        ------------------
!        PB1       : fields buffer for horiz interpolation at obs points
!        PUT       : zonal wind
!        PVT       : meridional
!        PTT       : temperature
!        PQT       : humidity
!        PO3T      : ozone
!        PSPT      : surface pressure

!     Author.
!     ------
!        Mats Hamrud and Drasko Vasiljevic  *ECMWF*

!     Modifications.
!     -------------
!        Original   : 92-03-31
!     F.Bouttier   92-12-01 : Securities for small models
!     V.Casse      93-05    : cleaning and use of GT1 and GPP for CANARI
!     M.Hamrud     95-03-01 : (F90 re-write)
!     V.Casse      96-12    : interpolation in the model geometry
!     F.Taillefer  97-05    : use of DL and DM for wind interpolation
!     E.Andersson  97-11-17 : Introduce CIW and O3
!     E.Holm       98-01-05 : Include logical switch LSPO3 for ozone
!     F.Taillefer  97-10-09 : added PESIG (model errors for CANARI)
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!       - removal of LRPOLE in YOMCT0.
!       - removal of code under LRPOLE.
!       - use routine INIPEX.
!     P.Moll       99-08-03 : implementation of achmt in cy21t1
!     P.Viterbo    99-09-01 : Surface tiles
!        R. El Khatib : 01-08-07 Pruning options
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,&
            &NFTHER   ,NPROMA   ,NDGSUR   ,&
            &LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMDPHY  , ONLY : NGP      ,NVCLIV
USE YOMCT0   , ONLY : NCONF    ,&
            &LCANARI  ,LOBSC1   ,LOBSREF  ,LRPLANE  ,&
            &LCASIG
USE YOMCT0B  , ONLY : LECMWF
USE YOMECTAB , ONLY : NTSLOTNO
USE YOMPHY   , ONLY : LSOLV    ,LFGEL
USE YOEVEG   , ONLY : RVCOV
USE YOMSC2   , ONLY : NFLDOBB1
USE YOMGPPB  , ONLY : GPPBUF
USE PTRGP5   , ONLY : MQLINU5  ,MFSNNU5  ,MTRENU5  ,MWRENU5
USE TRAJ_CONST, ONLY: MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,MVFITM5  ,&
            &MVFVEG5 ,MVVARG5  ,MVVSAB5  ,MVVHV5   ,MVVZ0H5  ,&
            &MVFTVL5  ,MVFCVL5  ,MVFTVH5  ,MVFCVH5 ,MVFCI5, NTRAJ_CST
USE PTRGP0   , ONLY : MXTRP20  ,MQLINU0  ,MFSNNU0  ,&
            &MTRENU0  ,MWRENU0
USE PTRGPD   , ONLY : MVFZ0F   ,MVFALBF  ,MVFEMISF ,MVFITM   ,&
           &MVFVEG   ,MVFTVL   ,MVFCVL   ,MVFTVH   ,MVFCVH   ,MVFCI   ,&
           &MVVARG   ,MVVSAB   ,MVVHV    ,MVVZ0H   ,&
           &MVXTSC   ,MVXSNO   ,MVXPWS   ,&
           &MVXPWP   ,MVXORO   ,MVXTPC
USE YOMCT3   , ONLY : NSTEP
USE TRAJECTORY, ONLY: get_traj_sfc, NGP5

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KSTART
INTEGER_M :: KSTGLO

!     DUMMY LOGICAL SCALARS


REAL_B :: PB1(NPROMA,NFLDOBB1)
REAL_B :: PGNORDL(NPROMA),PGNORDM(NPROMA),PESIG(2*NFLEVG+5,NPROMA)
REAL_B :: PGM(NPROMA),POROG(NPROMA),PRCORI(NPROMA)
REAL_B :: PSPT(NPROMA)
REAL_B, DIMENSION(NPROMA,NFLEVG) ::PUT,PVT,PTT,PQT,PO3T,PLT,PIT,PAT

REAL_B :: ZGM(NPROMA), ZGP(NPROMA,NGP)
REAL_B :: ZGP5(NPROMA,NGP5),ZGP5CST(NPROMA,NTRAJ_CST)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENDC, ILEV, ILEVCC, ILEVCIW,&
             &ILEVCLW, ILEVEH, ILEVEZ, ILEVO3, ILEVQ, ILEVT, &
             &ILEVU, ILEVV, IOBB1AL, IOBB1ARG, IOBB1CC, &
             &IOBB1CIW, IOBB1CLW, IOBB1CO, IOBB1DL, IOBB1DM, &
             &IOBB1EH, IOBB1EM, IOBB1EST, IOBB1ESN, &
             &IOBB1ET2,IOBB1EH2,IOBB1EV1, IOBB1EZ, IOBB1HV, &
             &IOBB1LS, IOBB1O3, IOBB1OR, IOBB1PRS, IOBB1PRW, &
             &IOBB1Q, IOBB1SAB, IOBB1SN, IOBB1SP, IOBB1T, &
             &IOBB1TS, IOBB1U, IOBB1V, IOBB1VG, &
             &IOBB1CI, IOBB1CVH, IOBB1CVL, IOBB1TVH, IOBB1TVL, &
             &IOBB1WL, &
             &IOBB1WS, IOBB1XOR, IOBB1XSN, IOBB1XTP, IOBB1XTS, &
             &IOBB1XWP, IOBB1XWS, IOBB1Z0, IOBB1Z0H, IOBBUF1, &
             &IPCT, IPCTY, IST, ISTC, IX, IY, J, JFLD, &
             &JGL, JLEV, JROF, iblk

!     LOCAL LOGICAL SCALARS


INTERFACE
#include "sc2rdg.h"
END INTERFACE
!    -------------------------------------------------------------------
!*       1.    SET-UP.
!              ------

IPCT  = 1
IST   = KSTART
IEND  = KPROF
ISTC  = KSTART
IENDC = KPROF


!    -------------------------------------------------------------------
!*       2.    Interface to global arrays.
!              --------------------------

!*       2.1   PREPARE MAPPING FACTOR

DO JROF = IST , IEND
  ZGM(JROF) = PGM(JROF)
ENDDO

!*       2.2   LOCATE BUFFERS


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
IF ( LCASIG ) THEN
! model errors
  IOBB1EZ  = IOBB1VG + 1
  IOBB1EH  = IOBB1EZ + NFLEVG
  IOBB1EST = IOBB1EH + NFLEVG
  IOBB1ESN = IOBB1EST + 1
  IOBB1ET2 = IOBB1ESN + 1
  IOBB1EH2 = IOBB1ET2 + 1
  IOBB1EV1 = IOBB1EH2 + 1
ELSE
  IOBB1EV1 = IOBB1VG
ENDIF
IF ( LCANARI ) THEN
  IOBB1PRW = IOBB1EV1 + 1
  IOBB1PRS = IOBB1PRW + 1
! surface climatology (NVCLIX)
  IOBB1XOR = IOBB1PRS + 1
  IOBB1XTS = IOBB1XOR + 1
  IOBB1XWS = IOBB1XTS + 0
  IOBB1XWP = IOBB1XWS + 0
  IOBB1XSN = IOBB1XWP + 1
  IOBB1XTP = IOBB1XSN + 0
ELSE
  IOBB1XTP = IOBB1EV1
ENDIF
IF ( LSOLV ) THEN
  IOBB1ARG= IOBB1XTP + 1
  IOBB1SAB= IOBB1ARG + 1
  IOBB1HV = IOBB1SAB + 1
  IOBB1Z0H= IOBB1HV  + 1
ENDIF

!*       2.3   READ SURFACE FIELDS

IF ( LOBSC1.OR. LOBSREF .OR. LCANARI ) THEN
!        Reference model run : read from model fields GPPBUF
  CALL SC2RDG(GPPBUF,IPCT,KSTGLO,ISTC,IENDC,ZGP)
ELSE
!        Perturbed model run : read from trajectory fields
  iblk=(kstglo-1)/NPROMA+1
  CALL get_traj_sfc(ZGP5,ZGP5CST,nstep,iblk)
ENDIF

!    -------------------------------------------------------------------
!*       3.    FILL OBBUFFERS.
!              --------------

!*       3.0   PRESET PB1 (that it is strange !)

!                 Preset PB1 in case not all fields are filled to
!                 avoid floating point errors in subsequent code
DO JFLD = 1 , NFLDOBB1
  DO JROF = IST , IEND
    PB1(JROF,JFLD) = 999999999.0_JPRB
  ENDDO
ENDDO

!*       3.1   COPY

!*       3.1.1 WIND : MAP FACTOR (V.Casse)
!              T and Q : if exist
!              WC and CC : if exist

DO JLEV = 1 , NFLEVG
  ILEVU   = IOBB1U   + JLEV-1
  ILEVV   = IOBB1V   + JLEV-1
  ILEVT   = IOBB1T   + JLEV-1
  ILEVQ   = IOBB1Q   + JLEV-1
  ILEVO3  = IOBB1O3  + JLEV-1
  ILEVCLW = IOBB1CLW + JLEV-1
  ILEVCIW = IOBB1CIW + JLEV-1
  ILEVCC  = IOBB1CC  + JLEV-1
  DO JROF = IST , IEND
    PB1(JROF,ILEVU) = PUT (JROF,JLEV) * ZGM(JROF)
    PB1(JROF,ILEVV) = PVT (JROF,JLEV) * ZGM(JROF)

    IF(NFTHER /= 0) THEN
      PB1(JROF,ILEVT) = PTT(JROF,JLEV)
    ELSE
      PB1(JROF,ILEVT) = _ZERO_
    ENDIF

    IF(LGPQ .OR. LSPQ) THEN
      PB1(JROF,ILEVQ) = PQT(JROF,JLEV)
    ELSE
      PB1(JROF,ILEVQ) = _ZERO_
    ENDIF

    IF(LGPO3.OR. LSPO3) THEN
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

!*       3.1.2 SURFACE PRESSURE

!     In barotropic vorticity model we may use PSPT to hold z500 data
IF ( (MOD(NCONF,100) /= 22.AND. NCONF /= 202) .OR.&
     &(PSPT(IST) > 4000._JPRB .AND. PSPT(IST) < 6000._JPRB) )THEN
  DO JROF = IST , IEND
    PB1(JROF,IOBB1SP) = PSPT(JROF)
  ENDDO
ENDIF

!*       3.1.3 PHYSICAL AND CONSTANT FIELDS

!     Security : no surface in vorticity model
IF ( (MOD(NCONF,100) /= 22.AND. NCONF /= 202) ) THEN

  DO JROF = IST , IEND
    PB1(JROF,IOBB1OR) = POROG  (JROF)
    PB1(JROF,IOBB1CO) = PRCORI (JROF)
    PB1(JROF,IOBB1DL) = PGNORDL(JROF)
    PB1(JROF,IOBB1DM) = PGNORDM(JROF)
  ENDDO

  DO JROF = IST , IEND
    IF ( LCANARI .OR. LOBSC1.OR. LOBSREF ) THEN
      IF ( LECMWF ) THEN
        PB1(JROF,IOBB1WS) = ZGP(JROF,MQLINU0)
        PB1(JROF,IOBB1CI) = ZGP(JROF,MVFCI)
        PB1(JROF,IOBB1CVH) = ZGP(JROF,MVFCVH)
        PB1(JROF,IOBB1CVL) = ZGP(JROF,MVFCVL)
        PB1(JROF,IOBB1TVH) = ZGP(JROF,MVFTVH)
        PB1(JROF,IOBB1TVL) = ZGP(JROF,MVFTVL)
      ELSE
        PB1(JROF,IOBB1WS) = ZGP(JROF,MWRENU0)
        PB1(JROF,IOBB1VG) = ZGP(JROF,MVFVEG  )
      ENDIF
      PB1(JROF,IOBB1TS) = ZGP(JROF,MTRENU0)
      PB1(JROF,IOBB1SN) = ZGP(JROF,MFSNNU0)
      PB1(JROF,IOBB1Z0) = ZGP(JROF,MVFZ0F )
!          Note: WL,ALBF,EMISF,FITM and FVEG are constants
      PB1(JROF,IOBB1WL) = _ONE_
      PB1(JROF,IOBB1AL) = ZGP(JROF,MVFALBF )
      PB1(JROF,IOBB1EM) = ZGP(JROF,MVFEMISF)
      PB1(JROF,IOBB1LS) = ZGP(JROF,MVFITM  )
!          Note: there is no TL code for Canari obs, nor for LSOLV fields
      IF ( LCANARI ) THEN
!              precipitations fields
        PB1(JROF,IOBB1PRW) =ZGP(JROF,MXTRP20  ) + ZGP(JROF,MXTRP20+1)
        PB1(JROF,IOBB1PRS) =ZGP(JROF,MXTRP20+2) + ZGP(JROF,MXTRP20+3)
!              surface climatology (NVCLIX)
        PB1(JROF,IOBB1XOR) = ZGP(JROF,MVXORO)
        PB1(JROF,IOBB1XTS) = ZGP(JROF,MVXTSC)
!              PB1(JROF,IOBB1XWS) = ZGP(JROF,MVXPWS)
!              PB1(JROF,IOBB1XWP) = ZGP(JROF,MVXPWP)
        PB1(JROF,IOBB1XSN) = ZGP(JROF,MVXSNO)
!              PB1(JROF,IOBB1XTP) = ZGP(JROF,MVXTPC)
      ENDIF
      IF ( LSOLV ) THEN
        PB1(JROF,IOBB1ARG) = ZGP(JROF,MVVARG)
        PB1(JROF,IOBB1SAB) = ZGP(JROF,MVVSAB)
        PB1(JROF,IOBB1HV ) = ZGP(JROF,MVVHV )
        IF (NVCLIV >= 8) THEN
          PB1(JROF,IOBB1Z0H) = ZGP(JROF,MVVZ0H)
        ENDIF
        IF (LFGEL) THEN
          PB1(JROF,IOBB1SAB) = ZGP(JROF,MWRENU0+2)
        ENDIF
      ENDIF
    ELSE
      IF ( LECMWF ) THEN
        PB1(JROF,IOBB1WS)  = ZGP5(JROF,MQLINU5 )
        PB1(JROF,IOBB1CI)  = ZGP5CST(JROF,MVFCI5)
        PB1(JROF,IOBB1CVH) = ZGP5CST(JROF,MVFCVH5)
        PB1(JROF,IOBB1CVL) = ZGP5CST(JROF,MVFCVL5)
        PB1(JROF,IOBB1TVH) = ZGP5CST(JROF,MVFTVH5)
        PB1(JROF,IOBB1TVL) = ZGP5CST(JROF,MVFTVL5)
      ELSE
        PB1(JROF,IOBB1WS) = ZGP5(JROF,MWRENU5 )
        PB1(JROF,IOBB1VG) = ZGP5CST(JROF,MVFVEG5 )
      ENDIF
      PB1(JROF,IOBB1TS) = ZGP5(JROF,MTRENU5 )
      PB1(JROF,IOBB1SN) = ZGP5(JROF,MFSNNU5 )
      PB1(JROF,IOBB1Z0) = ZGP5CST(JROF,MVFZ0F5 )
!            Note: WL,ALBF,EMISF,FITM and FVEG are constants
      PB1(JROF,IOBB1WL) = _ONE_
      PB1(JROF,IOBB1AL) = ZGP5CST(JROF,MVFALBF5 )
      PB1(JROF,IOBB1EM) = ZGP5CST(JROF,MVFEMISF5)
      PB1(JROF,IOBB1LS) = ZGP5CST(JROF,MVFITM5  )
      IF ( LSOLV ) THEN
        PB1(JROF,IOBB1ARG) = ZGP5CST(JROF,MVVARG5)
        PB1(JROF,IOBB1SAB) = ZGP5CST(JROF,MVVSAB5)
        PB1(JROF,IOBB1HV ) = ZGP5CST(JROF,MVVHV5)
        IF (NVCLIV >= 8) THEN
          PB1(JROF,IOBB1Z0H) = ZGP5CST(JROF,MVVZ0H5)
        ENDIF
        IF (LFGEL) THEN
          PB1(JROF,IOBB1SAB) = ZGP5(JROF,MWRENU5+2)
        ENDIF
      ENDIF
    ENDIF
  ENDDO
ENDIF

!*       3.1.4 MODEL ERRORS FIELDS

IF ( LCASIG ) THEN
  DO JLEV = 1 , NFLEVG
    ILEVEZ = IOBB1EZ + JLEV-1
    ILEVEH = IOBB1EH + JLEV-1
    ILEV=NFLEVG+JLEV
    DO JROF = IST , IEND
      PB1(JROF,ILEVEZ) = PESIG(JLEV,JROF)
      PB1(JROF,ILEVEH) = PESIG(ILEV,JROF)
    ENDDO
  ENDDO
  ILEV=2*NFLEVG+1
  DO JROF = IST , IEND
    PB1(JROF,IOBB1EST) = PESIG(ILEV,JROF)
    PB1(JROF,IOBB1ESN) = PESIG(ILEV+1,JROF)
    PB1(JROF,IOBB1ET2) = PESIG(ILEV+2,JROF)
    PB1(JROF,IOBB1EH2) = PESIG(ILEV+3,JROF)
    PB1(JROF,IOBB1EV1) = PESIG(ILEV+4,JROF)
  ENDDO
ENDIF


!    -------------------------------------------------------------------
RETURN
END SUBROUTINE COBS
