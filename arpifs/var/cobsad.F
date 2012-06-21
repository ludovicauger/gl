      SUBROUTINE COBSAD(KGL1,KGL2,KSTART,KPROF,KSTGLO,PB1,PGM
     &                 ,PUT,PVT,PTT,PQT,PO3T,PSPT
     &                 ,PLT,PIT,PAT)

!**** *COBSAD* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS

!     Interface.
!     ----------
!        *CALL* *COBSAD(...)

!        Explicit arguments :
!        --------------------
!        KGL1,KGL2 : first and last latitude of computations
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
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NFTHER   ,NPROMA   ,
     &            LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
      USE YOMDPHY  , ONLY : NGP      ,NVRADF
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LRPOLE   ,LOBSC1   ,
     &            LRPLANE  ,LMESSP
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMSC2   , ONLY : NSTABUF  ,NDIST    ,NDIEND   ,NCIST    ,
     &            NCIEND   ,NBFPOB1  ,NLATPBF  ,NLOCKOB1 ,NOBB1    ,
     &            NFLDOBB1 ,NOBB1EV
      USE YOMGEM   , ONLY : NLOEN

      IMPLICIT LOGICAL (L)

      REAL PGM(NPROMA)
      REAL PB1(NPROMA,NFLDOBB1,NOBB1)
      REAL PSPT(NPROMA)
      REAL, DIMENSION(NPROMA,NFLEVG) ::
     &      PUT,PVT,PTT,PQT,PO3T,PLT,PIT,PAT

      REAL ZPARITY(NFLDOBB1), ZGM(NPROMA), ZGP(NPROMA,NGP)

      INTERFACE
#include "mfindbuf.h"
#include "mdonebuf.h"
      END INTERFACE
!    -------------------------------------------------------------------
!*       1.    SET-UP.
!              -------

      IPCT = NLATPBF(KGL1)
      IF (LMESSP) THEN
        IST   = KSTART
        IEND  = KPROF
        ISTC  = KSTART
        IENDC = KPROF
      ELSE
        IST   = NDIST(KGL1)
        IEND  = NDIEND(KGL2)
        ISTC  = NCIST(KGL1)
        IENDC = NCIEND(KGL2)
      ENDIF

!    -------------------------------------------------------------------
!*       2.    Interface to global arrays.
!              ---------------------------

!*       2.1   PREPARE MAPPING FACTOR

      DO JROF = IST , IEND
        ZGM(JROF) = PGM(JROF)
      ENDDO

!*       2.2   LOCATE BUFFERS

!       This is not MGETBUF since buffer was already gotten in COBSLAGAD
      IF (LMESSP) THEN
        IB1=(KSTGLO-1)/NPROMA+1
      ELSE
        IB1=MFINDBUF(IPCT,NBFPOB1,NOBB1)
      ENDIF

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
!      IOBB1PRW= IOBB1VG  +1
!      IOBB1PRS= IOBB1PRW +1
!      IF (LSOLV) THEN
!        IOBB1ARG= IOBB1PRS +1
!        IOBB1SAB= IOBB1ARG +1
!        IOBB1HV = IOBB1SAB +1
!        IOBB1Z0H= IOBB1HV  +1
!      ENDIF

!        2.3.0 INITIALIZE SURFACE FIELDS

      ZGP(:,:)=0.
!     ------------------------------------------------------------------
!*       4.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              --------------------------------

      IF (.NOT.LMESSP) THEN

        IF (.NOT.LRPLANE) THEN

          DO JLAT = KGL1 , KGL2
            IF (JLAT.EQ.1.AND.LRPOLE) THEN
              IY=-1
            ELSEIF (JLAT.EQ.1.AND..NOT.LRPOLE) THEN
              IY=0
            ELSEIF (JLAT.EQ.2.AND..NOT.LRPOLE) THEN
              IY=-1
            ELSEIF (JLAT.EQ.NDGL.AND.LRPOLE) THEN
              IY=NDGL+2
            ELSEIF (JLAT.EQ.NDGL.AND..NOT.LRPOLE) THEN
              IY=NDGL+1
            ELSEIF (JLAT.EQ.NDGL-1.AND..NOT.LRPOLE) THEN
              IY=NDGL+2
            ELSE
              IY=-999
            ENDIF

            IF (IY.NE.-999) THEN
              DO J = 1 , 2*NFLEVG
                ZPARITY(J) = -1.0
              ENDDO
              DO J = 2*NFLEVG+1 , NFLDOBB1
                ZPARITY(J) = +1.0
              ENDDO
              IPCTY=NLATPBF(IY)
!      This is not MGETBUF since buffer was already gotten in COBSLAGAD
              IB1Y=MFINDBUF(IPCTY,NBFPOB1,NOBB1)
              CALL EXTMERBAD(IY,IY,NPROMA,NFLDOBB1,NDGSA,NDGEN,
     &                       NSTABUF,NLOEN,PB1(1,IOBBUF1,IB1Y))
              CALL EXTPOLBAD(JLAT,IY,NPROMA,NFLDOBB1,NSTABUF,
     &                       NLOEN(JLAT),PB1(1,IOBBUF1,IB1),
     &                       PB1(1,IOBBUF1,IB1Y),ZPARITY)
              IDONE=MDONEBUF(IPCTY,NBFPOB1,NOBB1,NLOCKOB1,NOBB1EV,
     &                       LMLTSK)
            ENDIF
          ENDDO

        ENDIF
        CALL EXTMERBAD(KGL1,KGL2,NPROMA,NFLDOBB1,NDGSA,NDGEN,NSTABUF,
     &                 NLOEN,PB1(1,IOBBUF1,IB1))
      ENDIF

!    -------------------------------------------------------------------
!*       4.    FILL OBBUFFERS.
!              ---------------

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
          PUT(JROF,JLEV) = PUT(JROF,JLEV)
     &                   + PB1(JROF,ILEVU,IB1) * ZGM(JROF)
          PVT(JROF,JLEV) = PVT(JROF,JLEV)
     &                   + PB1(JROF,ILEVV,IB1) * ZGM(JROF)

          IF(NFTHER.NE.0) PTT(JROF,JLEV) =
     &                    PTT(JROF,JLEV) + PB1(JROF,ILEVT,IB1)

          IF(LSPQ) PQT(JROF,JLEV) =
     &             PQT(JROF,JLEV) + PB1(JROF,ILEVQ,IB1)

          IF(LSPO3) PO3T(JROF,JLEV) =
     &              PO3T(JROF,JLEV) + PB1(JROF,ILEVO3,IB1)

          IF(LSPL) PLT(JROF,JLEV) =
     &             PLT(JROF,JLEV) + PB1(JROF,ILEVCLW,IB1)

          IF(LSPI) PIT(JROF,JLEV) =
     &             PIT(JROF,JLEV) + PB1(JROF,ILEVCIW,IB1)

          IF(LSPA) PAT(JROF,JLEV) =
     &             PAT(JROF,JLEV) + PB1(JROF,ILEVCC ,IB1)
        ENDDO
      ENDDO

!*       4.2   SURFACE PRESSURE

!     In barotropic vorticity model we may use PSPT to hold z500 data
      IF (.NOT.( (MOD(NCONF,100).EQ.22 .OR. NCONF.EQ.202) .AND.
! trick to avoid testing PSPT5
     &           ABS(PSPT(IST)).GE.20000. ) ) THEN
        DO JROF = IST , IEND
          PSPT(JROF) = PSPT(JROF) + PB1(JROF,IOBB1SP,IB1)
        ENDDO
      ENDIF

!*       4.3   PHYSICAL AND CONSTANT FIELDS

!     Security : no surface in vorticity model
!      IF ( MOD(NCONF,100).NE.22 .AND. NCONF.NE.202 ) THEN

!       Orography & Coriolis factor are constants

!        DO JROF = IST , IEND
!          Note: there is no AD code for Canari obs, nor for LSOLV fields
!          ZGP(JROF,MTSLNU0)=ZGP(JROF,MTSLNU0)+PB1(JROF,IOBB1TS,IB1)
!          ZGP(JROF,MQLINU0)=ZGP(JROF,MQLINU0)+PB1(JROF,IOBB1WS,IB1)
!          ZGP(JROF,MFSNNU0)=ZGP(JROF,MFSNNU0)+PB1(JROF,IOBB1SN,IB1)
!          ZGP(JROF,MVFZ0F )=ZGP(JROF,MVFZ0F )+PB1(JROF,IOBB1Z0,IB1)
!C          Note: WL,ALBF,EMISF,FITM and FVEG are constants
!        ENDDO
!      ENDIF

!*       4.4   PRESET PB1

!        SIGNAL BUFFER HAS BEEN USED
      IF (.NOT.LMESSP) THEN
        DO JGL=KGL1,KGL2
          IPCT=NLATPBF(JGL)
          IDONE=MDONEBUF(IPCT,NBFPOB1,NOBB1,NLOCKOB1,NOBB1EV,
     &                   LMLTSK)
        ENDDO
      ENDIF

!    -------------------------------------------------------------------
!*       5.    READ SURFACE FIELDS.
!              --------------------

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
