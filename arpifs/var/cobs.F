      SUBROUTINE COBS(KGL1,KGL2,KSTART,KPROF,KSTGLO,LDBLOCKS,PB1
     &               ,PGNORDL,PGNORDM,PESIG,PGM,POROG,PRCORI
     &               ,PUT,PVT,PTT,PQT,PO3T,PSPT
     &               ,PLT,PIT,PAT)

!**** *COBS* - PREPARATION FOR HORIZONTAL INTERPOLATION AT OBS. POINTS

!     Interface.
!     ---------
!        *CALL* *COBS(...)

!        Explicit arguments.
!        ------------------
!        KGL1,KGL2 : first and last latitude of computations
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
!     V.Casse      93-05    : cleaning and use of GT1 and GPP for CANAR
!     M.Hamrud     95-03-01 : (F90 re-write)
!     V.Casse      96-12    : interpolation in the model geometry
!     F.Taillefer  97-05    : use of DL and DM for wind interpolation
!     E.Andersson  97-11-17 : Introduce CIW and O3
!     E.Holm       98-01-05 : Include logical switch LSPO3 for ozone
!     F.Taillefer  97-10-09 : added PESIG (model errors for CANARI)
!    -------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NFTHER   ,NPROMA   ,
     &            LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,
     &            LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA     
      USE YOMDPHY  , ONLY : NGP      ,NGP5     ,NVCLIV   ,NVRADF
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LIOGPP   ,LIOGP5   ,
     &            LRPOLE   ,LCANARI  ,LOBSC1   ,LOBSREF  ,LRPLANE  ,
     &            LMESSP
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOEPHY   , ONLY : LEPHYS
      USE YOMPHY   , ONLY : LSOLV
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NDIST    ,NDIEND   ,
     &            NCIST    ,NCIEND   ,NBFPOB1  ,NLATPBF  ,NLOCKOB1 ,
     &            NOBB1    ,NFLDOBB1 ,NOBB1EV
      USE YOMGEM   , ONLY : NLOEN
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP  ,NIOGP5   ,
     &            NPCKFGP5 ,NEXPBGP5
      USE YOMGP5B  , ONLY : NLENGP5B ,GP5BUF   ,NSTAGP5B
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE PTRGP5   , ONLY : MTSLNU5  ,MQLINU5  ,MFSNNU5
      USE PTRGPD5  , ONLY : MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,MVFITM5  ,
     &            MVFVEG5
      USE PTRGP0   , ONLY : MXTRP20  ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,
     &            MTRENU0  ,MWRENU0
      USE PTRGPD   , ONLY : MVFZ0F   ,MVFALBF  ,MVFEMISF ,MVFITM   ,
     &            MVFVEG   ,MVVARG   ,MVVSAB   ,MVVHV    ,MVVZ0H   ,
     &            MVXTSC   ,MVXSNO   ,MVXPWS   ,
     &            MVXPWP   ,MVXORO   ,MVXTPC

      IMPLICIT LOGICAL (L)

      REAL PB1(NPROMA,NFLDOBB1,NOBB1)
      REAL PGNORDL(NPROMA),PGNORDM(NPROMA),PESIG(2*NFLEVG+1,NPROMA)
      REAL PGM(NPROMA),POROG(NPROMA),PRCORI(NPROMA)
      REAL PSPT(NPROMA)
      REAL, DIMENSION(NPROMA,NFLEVG) ::
     &      PUT,PVT,PTT,PQT,PO3T,PLT,PIT,PAT

      REAL ZPARITY(NFLDOBB1), ZGM(NPROMA), ZGP(NPROMA,NGP)

      INTERFACE
#include "mgetbuf.h"
#include "sc2rdg.h"
      END INTERFACE
!    -------------------------------------------------------------------
!*       1.    SET-UP.
!              ------

      IPCT  = NLATPBF(KGL1)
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
!              --------------------------

!*       2.1   PREPARE MAPPING FACTOR

      DO JROF = IST , IEND
        ZGM(JROF) = PGM(JROF)
      ENDDO

!*       2.2   LOCATE BUFFERS

      IF (LMESSP) THEN
        IF (LDBLOCKS) THEN
          IB1=(KSTGLO-1)/NPROMA+1
        ELSE
          IB1=1
        ENDIF
        LLNEWB = .TRUE.
      ELSE
        IB1 = MGETBUF(IPCT,NSLBCT(5,IPCT),NBFPOB1,NOBB1,NLOCKOB1,
     &                NOBB1EV,LMLTSK,LLNEWB)
      ENDIF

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
      IOBB1VG = IOBB1LS  + 1
      IOBB1PRW= IOBB1VG  + 1
      IOBB1PRS= IOBB1PRW + 1
! model errors
      IOBB1EZ = IOBB1PRS + 1
      IOBB1EH = IOBB1EZ  + NFLEVG
      IOBB1EST= IOBB1EH  + NFLEVG
! surface climatology (NVCLIX)
      IOBB1XOR = IOBB1EST + 1
      IOBB1XTS = IOBB1XOR + 1
      IOBB1XWS = IOBB1XTS + 1
      IOBB1XWP = IOBB1XWS + 1
      IOBB1XSN = IOBB1XWP + 1
      IOBB1XTP = IOBB1XSN + 1

      IF ( LSOLV ) THEN
        IOBB1ARG= IOBB1XTP + 1
        IOBB1SAB= IOBB1ARG + 1
        IOBB1HV = IOBB1SAB + 1
        IOBB1Z0H= IOBB1HV  + 1
      ENDIF

!*       2.3   READ SURFACE FIELDS

      IF ( LOBSC1 .OR. LOBSREF .OR. LCANARI ) THEN
!        Reference model run : read from model fields GPPBUF
        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,GPPBUF,NLENGPPB,
     &              NSTAGPPB(IPCT),KSTGLO,LIOGPP,
     &              ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)
      ELSE
!        Perturbed model run : read from trajectory fields GP5BUF
        CALL SC2RDG(NPROMA,IPCT,NGP5,NIOGP5,NDGSA,GP5BUF,NLENGP5B,
     &              NSTAGP5B(IPCT),KSTGLO,LIOGP5,
     &              ISTC,IENDC,NPCKFGP5,NEXPBGP5,ZGP)
      ENDIF

!    -------------------------------------------------------------------
!*       3.    FILL OBBUFFERS.
!              --------------

!*       3.0   PRESET PB1 (that it is strange !)

!                 Preset PB1 in case not all fields are filled to
!                 avoid floating point errors in subsequent code
      IF (LLNEWB) THEN
        DO JFLD = 1 , NFLDOBB1
          DO JROF = IST , IEND
            PB1(JROF,JFLD,IB1) = 999999999.0
          ENDDO
        ENDDO
      ENDIF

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
          PB1(JROF,ILEVU,IB1) = PUT (JROF,JLEV) * ZGM(JROF)
          PB1(JROF,ILEVV,IB1) = PVT (JROF,JLEV) * ZGM(JROF)

          IF(NFTHER.NE.0) THEN
            PB1(JROF,ILEVT,IB1) = PTT(JROF,JLEV)
          ELSE
            PB1(JROF,ILEVT,IB1) = 0.
          ENDIF

          IF(LGPQ .OR. LSPQ) THEN
            PB1(JROF,ILEVQ,IB1) = PQT(JROF,JLEV)
          ELSE
            PB1(JROF,ILEVQ,IB1) = 0.
          ENDIF

          IF(LGPO3 .OR. LSPO3) THEN
            PB1(JROF,ILEVO3,IB1) = PO3T(JROF,JLEV)
          ELSE
            PB1(JROF,ILEVO3,IB1) = 0.
          ENDIF

          IF(LGPL .OR. LSPL) THEN
            PB1(JROF,ILEVCLW,IB1) = PLT(JROF,JLEV)
          ELSE
            PB1(JROF,ILEVCLW,IB1) = 0.
          ENDIF

          IF(LGPI .OR. LSPI) THEN
            PB1(JROF,ILEVCIW,IB1) = PIT(JROF,JLEV)
          ELSE
            PB1(JROF,ILEVCIW,IB1) = 0.
          ENDIF

          IF(LGPA .OR. LSPA) THEN
            PB1(JROF,ILEVCC ,IB1) = PAT(JROF,JLEV)
          ELSE
            PB1(JROF,ILEVCC ,IB1) = 0.
          ENDIF
        ENDDO
      ENDDO

!*       3.1.2 SURFACE PRESSURE

!     In barotropic vorticity model we may use PSPT to hold z500 data
      IF ( (MOD(NCONF,100).NE.22 .AND. NCONF.NE.202) .OR.
     &     (PSPT(IST).GT.4000. .AND. PSPT(IST).LT.6000.) )THEN
        DO JROF = IST , IEND
          PB1(JROF,IOBB1SP,IB1) = PSPT(JROF)
        ENDDO
      ENDIF

!*       3.1.3 PHYSICAL AND CONSTANT FIELDS

!     Security : no surface in vorticity model
      IF ( (MOD(NCONF,100).NE.22 .AND. NCONF.NE.202) ) THEN

        DO JROF = IST , IEND
          PB1(JROF,IOBB1OR,IB1) = POROG  (JROF)
          PB1(JROF,IOBB1CO,IB1) = PRCORI (JROF)
          PB1(JROF,IOBB1DL,IB1) = PGNORDL(JROF)
          PB1(JROF,IOBB1DM,IB1) = PGNORDM(JROF)
        ENDDO

        DO JROF = IST , IEND
!          Note: there is no TL code for Canari obs, nor for LSOLV fields
          IF ( LCANARI ) THEN
            PB1(JROF,IOBB1TS,IB1) = ZGP(JROF,MTRENU0)
            PB1(JROF,IOBB1WS,IB1) = ZGP(JROF,MWRENU0)
            PB1(JROF,IOBB1SN,IB1) = ZGP(JROF,MFSNNU0)
            PB1(JROF,IOBB1Z0,IB1) = ZGP(JROF,MVFZ0F )
            PB1(JROF,IOBB1WL,IB1) = 1.
            PB1(JROF,IOBB1AL,IB1) = ZGP(JROF,MVFALBF )
            PB1(JROF,IOBB1EM,IB1) = ZGP(JROF,MVFEMISF)
            PB1(JROF,IOBB1LS,IB1) = ZGP(JROF,MVFITM  )
            PB1(JROF,IOBB1VG,IB1) = ZGP(JROF,MVFVEG  )
            PB1(JROF,IOBB1PRW,IB1) =
     &                  ZGP(JROF,MXTRP20  ) + ZGP(JROF,MXTRP20+1)
            PB1(JROF,IOBB1PRS,IB1) =
     &                  ZGP(JROF,MXTRP20+2) + ZGP(JROF,MXTRP20+3)

! surface climatology (NVCLIX)
            PB1(JROF,IOBB1XOR,IB1) = ZGP(JROF,MVXORO)
            PB1(JROF,IOBB1XTS,IB1) = ZGP(JROF,MVXTSC)
            PB1(JROF,IOBB1XWS,IB1) = ZGP(JROF,MVXPWS)
            PB1(JROF,IOBB1XWP,IB1) = ZGP(JROF,MVXPWP)
            PB1(JROF,IOBB1XSN,IB1) = ZGP(JROF,MVXSNO)
            PB1(JROF,IOBB1XTP,IB1) = ZGP(JROF,MVXTPC)

            IF ( LSOLV ) THEN
              PB1(JROF,IOBB1ARG,IB1) = ZGP(JROF,MVVARG)
              PB1(JROF,IOBB1SAB,IB1) = ZGP(JROF,MVVSAB)
              PB1(JROF,IOBB1HV ,IB1) = ZGP(JROF,MVVHV )
              IF (NVCLIV.GE.8) THEN
                PB1(JROF,IOBB1Z0H,IB1) = ZGP(JROF,MVVZ0H)
              ELSE
                PB1(JROF,IOBB1Z0H,IB1) = 1.
              ENDIF
            ENDIF
          ELSEIF ( LOBSC1 .OR. LOBSREF ) THEN
            PB1(JROF,IOBB1TS,IB1) = ZGP(JROF,MTSLNU0)
            PB1(JROF,IOBB1WS,IB1) = ZGP(JROF,MQLINU0)
            PB1(JROF,IOBB1SN,IB1) = ZGP(JROF,MFSNNU0)
            PB1(JROF,IOBB1Z0,IB1) = ZGP(JROF,MVFZ0F )
!          Note: WL,ALBF,EMISF,FITM and FVEG are constants
            PB1(JROF,IOBB1WL,IB1) = 1.
            PB1(JROF,IOBB1AL,IB1) = ZGP(JROF,MVFALBF )
            PB1(JROF,IOBB1EM,IB1) = ZGP(JROF,MVFEMISF)
            PB1(JROF,IOBB1LS,IB1) = ZGP(JROF,MVFITM  )
            PB1(JROF,IOBB1VG,IB1) = ZGP(JROF,MVFVEG  )
          ELSE
            PB1(JROF,IOBB1TS,IB1) = ZGP(JROF,MTSLNU5 )
            PB1(JROF,IOBB1WS,IB1) = ZGP(JROF,MQLINU5 )
            PB1(JROF,IOBB1SN,IB1) = ZGP(JROF,MFSNNU5 )
            PB1(JROF,IOBB1Z0,IB1) = ZGP(JROF,MVFZ0F5 )
!          Note: WL,ALBF,EMISF,FITM and FVEG are constants
            PB1(JROF,IOBB1WL,IB1) = 1.
            PB1(JROF,IOBB1AL,IB1) = ZGP(JROF,MVFALBF5 )
            PB1(JROF,IOBB1EM,IB1) = ZGP(JROF,MVFEMISF5)
            PB1(JROF,IOBB1LS,IB1) = ZGP(JROF,MVFITM5  )
            PB1(JROF,IOBB1VG,IB1) = ZGP(JROF,MVFVEG5  )
          ENDIF
        ENDDO
      ENDIF

!*       3.1.4 MODEL ERRORS FIELDS

      IF ( LCANARI ) THEN
        DO JLEV = 1 , NFLEVG
          ILEVEZ = IOBB1EZ + JLEV-1
          ILEVEH = IOBB1EH + JLEV-1
          ILEV=NFLEVG+JLEV
          DO JROF = IST , IEND
            PB1(JROF,ILEVEZ,IB1) = PESIG(JLEV,JROF)
            PB1(JROF,ILEVEH,IB1) = PESIG(ILEV,JROF)
          ENDDO
        ENDDO
        ILEV=2*NFLEVG+1
        DO JROF = IST , IEND
          PB1(JROF,IOBB1EST,IB1) = PESIG(ILEV,JROF)
        ENDDO
      ENDIF

!    -------------------------------------------------------------------
!*       4.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              -------------------------------

      IF (.NOT.LMESSP) THEN
        CALL EXTMERB(KGL1,KGL2,NPROMA,NFLDOBB1,NDGSA,NDGEN,NSTABUF,
     &               NLOEN,PB1(1,IOBBUF1,IB1))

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
              IPCTY = NLATPBF(IY)
              IB1Y = MGETBUF(IPCTY,NSLBCT(5,IPCTY),NBFPOB1,NOBB1,
     &                       NLOCKOB1,NOBB1EV,LMLTSK,LLNEWB)
              CALL EXTPOLB(JLAT,IY,NPROMA,NFLDOBB1,NSTABUF,NLOEN(JLAT),
     &                 PB1(1,IOBBUF1,IB1),PB1(1,IOBBUF1,IB1Y),ZPARITY)
              CALL EXTMERB(IY,IY,NPROMA,NFLDOBB1,NDGSA,NDGEN,NSTABUF,
     &                     NLOEN,PB1(1,IOBBUF1,IB1Y))
            ENDIF
          ENDDO
        ENDIF
      ENDIF

!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE COBS
