SUBROUTINE COBSAD(KSTART,KPROF,KSTGLO,KPROFE,PB1,PGM &
                 &,PUT,PVT,PTT,PQT,PO3T,PSPT &
                 &,PLT,PIT,PAT)

!**** *COBSAD* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS

!     Interface.
!     ----------
!        *CALL* *COBSAD(...)

!        Explicit arguments :
!        --------------------
!        PB1       : fields buffer for horiz interpolation at obs points
!        PUT       : zonal wind
!        PVT       : meridional
!        PTT       : temperature
!        PQT       : humidity
!        PO3T      : humidity
!        PSPT      : surface pressure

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
!    -------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,&
            &NFTHER   ,NPROMA   ,NDGSUR   ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
USE YOMDPHY  , ONLY : NGP      ,NVRADF
USE YOMCT0   , ONLY : NCONF    ,LOBSC1   ,LRPLANE
USE YOMECTAB , ONLY : NTSLOTNO
USE YOEPHY   , ONLY : LEPHYS
USE YOMSC2   , ONLY : NFLDOBB1
USE YOMMP    , ONLY : NSLCORE   ,NASLB1

!    -------------------------------------------------------------------

IMPLICIT NONE


! * DUMMY:
INTEGER_M :: KPROF
INTEGER_M :: KPROFE
INTEGER_M :: KSTART
INTEGER_M :: KSTGLO
REAL_B :: PGM(NPROMA)
REAL_B :: PB1(NASLB1,NFLDOBB1)
REAL_B :: PSPT(NPROMA)
REAL_B, DIMENSION(NPROMA,NFLEVG) ::PUT,PVT,PTT,PQT,PO3T,PLT,PIT,PAT

! * LOCAL ARRAYS:
!REAL_B :: ZGP(NPROMA,NGP)
INTEGER_M :: ISLCORE(KPROF)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IEND, IENDC, ILEVCC, ILEVCIW,&
             &ILEVCLW, ILEVO3, ILEVQ, ILEVT, ILEVU, ILEVV, &
             &IOBB1CC, IOBB1CIW, IOBB1CLW, IOBB1O3, IOBB1Q, &
             &IOBB1SP, IOBB1T, IOBB1U, IOBB1V, IOBBUF1, &
             &IPCT, IST, ISTC, JLEV, JROF,IROF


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
    PUT(JROF,JLEV) = PUT(JROF,JLEV)+ PB1(IROF,ILEVU) * PGM(JROF)
    PVT(JROF,JLEV) = PVT(JROF,JLEV)+ PB1(IROF,ILEVV) * PGM(JROF)

    IF(NFTHER /= 0) PTT(JROF,JLEV) =PTT(JROF,JLEV) + PB1(IROF,ILEVT)

    IF(LSPQ) PQT(JROF,JLEV) =PQT(JROF,JLEV) + PB1(IROF,ILEVQ)

    IF(LSPO3) PO3T(JROF,JLEV) =PO3T(JROF,JLEV) + PB1(IROF,ILEVO3)

    IF(LSPL) PLT(JROF,JLEV) =PLT(JROF,JLEV) + PB1(IROF,ILEVCLW)

    IF(LSPI) PIT(JROF,JLEV) =PIT(JROF,JLEV) + PB1(IROF,ILEVCIW)

    IF(LSPA) PAT(JROF,JLEV) =PAT(JROF,JLEV) + PB1(IROF,ILEVCC )
  ENDDO
ENDDO

!*       4.2   SURFACE PRESSURE

DO JROF = IST , IEND
  IROF = ISLCORE(JROF)
  PSPT(JROF) = PSPT(JROF) + PB1(IROF,IOBB1SP)
ENDDO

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
RETURN
END SUBROUTINE COBSAD
