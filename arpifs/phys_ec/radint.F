#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE RADINT  (KST, KEND, KGL1, KGL2, KPROMA
     &  ,  KTDIA , KLEV  , KRPROMA , KSPROMA,KMODE , KFLUX , KRAD
     &  ,  LDLAND
     &  ,  PALBD , PALBP , PAPRS , PAPRSF  , PCCO2 , PCLFR
     &  ,  PQO3  , PAER
     &  ,  PCLON , PSLON
     &  ,  PDP   , PEMIS , PGEMU   , PMU0  , PQ
     &  ,  PQS   , PQIWP , PQLWP   , PSLM  , PT
     &  ,  PECPO3
     &  ,  PTS   , PWORK , KWORK
     &  ,  PEMTD , PEMTU , PTRSO
     &  ,  PTH   , PCTRSO, PCEMTR, PTRSOD )

!**** *RADINT* - RADIATION INTERFACE TO ACTUAL RADIATION SCHEME

!     PURPOSE.
!     --------
!           CONTROLS THE SPACE INTERPOLATION FOR RADIATION FIELDS

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
! KST    : START INDEX OF DATA IN KPROMA-LONG VECTOR
! KEND   : END   INDEX OF DATA IN KPROMA-LONG VECTOR
! KPROMA : VECTOR LENGTH
! KTDIA  : INDEX OF TOP LEVEL FROM WHICH COMPUTATIONS ARE ACTIVE
! KLEV   : NUMBER OF LEVELS
! KRPROMA: LENGTH OF VECTOR ON COARSE GRID USED FOR RADIATION
! KSPROMA: NUMBER OF COARSE GRID POINTS

! LDLAND : (KPROMA)             ; .T. OVER LAND

! PAER   : (KPROMA,KLEV ,5)     ; OPTICAL THICKNESS OF THE AEROSOLS
! PALBD  : (KPROMA,2)           ; DIFFUSE ALBEDO IN THE 2 SW INTERVALS
! PALBP  : (KPROMA,2)           ; PARALLEL ALBEDO IN THE 2 SW INTERVALS
! PAPRS  : (KPROMA,KLEV+1)      ; HALF LEVEL PRESSURE
! PAPRSF : (KPROMA,KLEV )       ; FULL LEVEL PRESSURE
! PCCO2  :                      ; CONCENTRATION IN CO2 (PA/PA)
! PCLFR  : (KPROMA,KLEV )       ; CLOUD FRACTIONAL COVER
! PQO3   : (KPROMA,KLEV )       ; OZONE MIXING RATIO (MASS)
! PDP    : (KPROMA,KLEV)        ; LAYER PRESSURE THICKNESS
! PEMIS  : (KPROMA)             ; SURFACE EMISSIVITY
! PGEMU  : (KPROMA)             ; SINE OF LATITUDE ON THE REAL EARTH
! PMU0   : (KPROMA)             ; SOLAR ANGLE
! PQ     : (KPROMA,KLEV )       ; SPECIFIC HUMIDITY PA/PA
! PQS    : (KPROMA,KLEV )       ; SATURATION SPECIFIC HUMIDITY PA/PA
! PQIWP  : (KPROMA,KLEV )       ; ICE    WATER KG/KG
! PQLWP  : (KPROMA,KLEV )       ; LIQUID WATER KG/KG
! PSLM   : (KPROMA)             ; LAND-SEA MASK
! PT     : (KPROMA,KLEV)        ; FULL LEVEL TEMPERATURE
! PECPO3 : (KPROMA,KLEV)        ; FULL LEVEL PROGNOSTIC OZONE (ECMWF)
! PTS    : (KPROMA)             ; SURFACE TEMPERATURE
!     ==== OUTPUTS ===
! PEMTD (KPROMA,KLEV+1)         ; TOTAL DOWNWARD LONGWAVE EMISSIVITY
! PEMTU (KPROMA,KLEV+1)         ; TOTAL UPWARD   LONGWAVE EMISSIVITY
! PTRSO (KPROMA,KLEV+1)         ; TOTAL SHORTWAVE TRANSMISSIVITY
! PTH   (KPROMA,KLEV+1)         ; HALF LEVEL TEMPERATURE
! PCTRSO(KPROMA,2)              ; CLEAR-SKY SHORTWAVE TRANSMISSIVITY
! PCEMTR(KPROMA,2)              ; CLEAR-SKY NET LONGWAVE EMISSIVITY
! PTRSOD(KPROMA)                ; TOTAL-SKY SURFACE SW TRANSMISSITY

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHORS.
!     --------
!        ORIGINAL BY  B. RITTER   *ECMWF*        83-10-13

!     MODIFICATIONS.
!     --------------
!        92-09-24 : J.-J. MORCRETTE  REWRITING FOR IFS
!        94-11-15 : J.-J. MORCRETTE  DIRECT/DIFFUS ALBEDO
!        94-09, Ph. Dandin - Passage de l'ozone.
!        94-12-21 : G. MOZDZYNSKI    SUPPORT NEW INTERPOLATION SCHEMES
!        95-01-10 : G. MOZDZYNSKI    SUPPORT NRPROMA (REPLACES NRPARTI)
!        95-05-15 : J.-J. MORCRETTE  Downward SW Flux
!        95-12    : Ph. DANDIN       OZONE AND AEROSOLS FOR FMR
!        96-03    : A. UNTCH         Prognostic ozone passed to radiation
!        96-06    : Th. LAGARDE      2 CALLS TO PHYSICS (KST=KIDIA,KEND=KFDIA)
!-----------------------------------------------------------------------

      USE PARRINT  , ONLY : JPRADCW  ,JPRADCE  ,JPRADCT
      USE YOMDIM   , ONLY : NDGENL   ,NDLON    ,LGPO3
      USE YOMCT3   , ONLY : NSTEP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMPHY3  , ONLY : RII0
      USE YOMCST   , ONLY : R        ,RMD      ,RMO3
      USE YOMLUN   , ONLY : NULOUT
      USE YOERAD   , ONLY : NAER     ,NOZOCL   ,NRADPFR  ,NRADPLA  ,
     &            NRINT    ,NRADF2C  ,NRADC2F  ,LEPO3RA  ,LRADLB
      USE YOEAERD  , ONLY : RCAEROS
      USE YOERDU   , ONLY : NIMP     ,NOUT     ,REPSCQ
      USE YOERDI   , ONLY : RRAE     ,REPALB   ,REPCLC   ,REPH2O
      USE YOMPHY   , ONLY : L2PHYS   ,LRAYFM
      USE YOMCT0   , ONLY : NPROCA   ,NPROCB   ,NMESSP   ,LMESSP
      USE YOMMP    , ONLY : LSPLIT   ,MYSETB   ,NSTA     ,NONL     ,
     &            NPTRFLOFF
      USE YOMPRAD  , ONLY : NRIRINT  ,NRFRSTOFF,NRIMAX   ,NRCNEEDW ,
     &            NRCNEEDE

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

      LOGICAL LDLAND(KPROMA)

      REAL PALBD(KPROMA,2),PALBP(KPROMA,2)
      REAL PEMIS(KPROMA)
      REAL PGEMU(KPROMA),PMU0(KPROMA)
      REAL PCCO2
      REAL PCLON(KPROMA),PSLON(KPROMA)
      REAL PTS(KPROMA)
      REAL PT(KPROMA,KLEV )
      REAL PECPO3(KPROMA,KLEV )
      REAL PDP(KPROMA,KLEV )
      REAL PAPRS(KPROMA,KLEV+1),PAPRSF(KPROMA,KLEV )
      REAL PQ(KPROMA,KLEV )    ,PQS   (KPROMA,KLEV )
      REAL PQIWP(KPROMA,KLEV)  ,PQLWP (KPROMA,KLEV )
      REAL PSLM(KPROMA)
      REAL PCLFR(KPROMA,KLEV )
      REAL PQO3(KPROMA,KLEV)
      REAL PAER(KPROMA,KLEV,5)
      REAL PWORK(KWORK)

!     ==== COMPUTED IN RADITE ===
      REAL PEMTD(KPROMA,KLEV+1),PEMTU(KPROMA,KLEV+1)
      REAL PTRSO(KPROMA,KLEV+1),PTRSOD(KPROMA)


      REAL PTH(KPROMA,KLEV+1)
      REAL PCTRSO(KPROMA,2),PCEMTR(KPROMA,2)


!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

      REAL ZAMU0  (NDLON)
     &   , ZQAER  (NDLON,KLEV,5)
     &   , ZQOZ   (NDLON,KLEV)

      REAL ZRALD  (KRPROMA,2)
     &   , ZRALP  (KRPROMA,2)
     &   , ZRALTE (KRPROMA)
     &   , ZRMU0  (KRPROMA)
     &   , ZRTS   (KRPROMA)
!------------------     
     &   , ZRSLM  (KRPROMA)
     &   , ZRHPR  (KRPROMA,KLEV+1) 
     &   , ZRHTI  (KRPROMA,KLEV+1)
     &   , ZRAER  (KRPROMA,KLEV,5)
     &   , ZRCLC  (KRPROMA,KLEV)
     &   , ZRIWA  (KRPROMA,KLEV)
     &   , ZRLWA  (KRPROMA,KLEV)
     &   , ZRDP   (KRPROMA,KLEV)
     &   , ZROZ   (KRPROMA,KLEV)
     &   , ZRPR   (KRPROMA,KLEV)
     &   , ZRQS   (KRPROMA,KLEV)
     &   , ZRTI   (KRPROMA,KLEV)
     &   , ZRWV   (KRPROMA,KLEV)
     &   , ZRLWFC (KRPROMA,KLEV+1)
     &   , ZRSWFC (KRPROMA,KLEV+1)
     &   , ZRFRTH (KRPROMA,KLEV+1)
     &   , ZRFRSO (KRPROMA,KLEV+1)
     &   , ZRFRSOD(KRPROMA)

      REAL ZSALD  (KSPROMA,2)
     &   , ZSALP  (KSPROMA,2)
     &   , ZSALTE (KSPROMA)
     &   , ZSMU0  (KSPROMA)
     &   , ZSTS   (KSPROMA)
!------------------     
     &   , ZSSLM  (KSPROMA)
     &   , ZSHPR  (KSPROMA,KLEV+1)
     &   , ZSHTI  (KSPROMA,KLEV+1)
     &   , ZSAER  (KSPROMA,KLEV,5)
     &   , ZSCLC  (KSPROMA,KLEV)
     &   , ZSIWA  (KSPROMA,KLEV)
     &   , ZSLWA  (KSPROMA,KLEV)
     &   , ZSDP   (KSPROMA,KLEV)
     &   , ZSOZ   (KSPROMA,KLEV)
     &   , ZSPR   (KSPROMA,KLEV)
     &   , ZSQS   (KSPROMA,KLEV)
     &   , ZSTI   (KSPROMA,KLEV)
     &   , ZSWV   (KSPROMA,KLEV)
     &   , ZSTRSO (KSPROMA,KLEV+1)
     &   , ZSLWFC (KSPROMA,KLEV+1)
     &   , ZSSWFC (KSPROMA,KLEV+1)
     &   , ZSFRTH (KSPROMA,KLEV+1)
     &   , ZSFRSO (KSPROMA,KLEV+1)
     &   , ZSFRSOD(KSPROMA)

      REAL ZBMU0  (NMESSP*JPRADCT,NDGENL)
     &   , ZBHTI  (NMESSP*JPRADCT,KLEV+1,NDGENL)
     &   , ZBLWFC (NMESSP*JPRADCT,KLEV+1,NDGENL)
     &   , ZBSWFC (NMESSP*JPRADCT,KLEV+1,NDGENL)
     &   , ZBFRTH (NMESSP*JPRADCT,KLEV+1,NDGENL)
     &   , ZBFRSO (NMESSP*JPRADCT,KLEV+1,NDGENL)
     &   , ZBFRSOD(NMESSP*JPRADCT,NDGENL)

      REAL ZTRIG(NDLON)
      INTEGER IFAX(10)
      INTEGER INDC(-JPRADCW:JPRADCE,0:NDLON)
      REAL ZWORK2((3*(KLEV+1)+5)*NDLON)
!------------------     
      REAL,TARGET :: ZWKFGD(NDLON+2,(9*KLEV+ 9))
      REAL ZPAER (NDLON+2,KLEV,5)
     &   , ZPQO3 (NDLON+2,KLEV)
!     ------------------------------------------------------------------

!*       0.3   POINTERED ARRAYS FOR FFT FILTERING OF RAD. I/O
!              ----------------------------------------------


!GM NOTE THAT THE NDLON+'2' IS REQUIRED FOR THE FFT PACKAGE
!GM THE OTHER INTERPOLATION METHODS WORK WITHIN THE NDLON VECTOR SIZE

      REAL,POINTER ::ZCAPH (:,:)
      REAL,POINTER ::ZCHTI (:,:)
      REAL,POINTER ::ZCAP  (:,:)
      REAL,POINTER ::ZCLC  (:,:)
      REAL,POINTER ::ZCTI  (:,:)
      REAL,POINTER ::ZQS   (:,:)
      REAL,POINTER ::ZQWV  (:,:)
      REAL,POINTER ::ZQLWP (:,:)
      REAL,POINTER ::ZQIWP (:,:)
      REAL,POINTER ::ZCALD (:,:)
      REAL,POINTER ::ZCALP (:,:)
      REAL,POINTER ::ZCALTE(:)
      REAL,POINTER ::ZCTS  (:)
!------------------     
      REAL,POINTER ::ZSLM  (:)

      REAL,POINTER ::ZWKFGD2(:,:)
      REAL,POINTER ::ZTRSO  (:,:)
      REAL,POINTER ::ZEMTD  (:,:)
      REAL,POINTER ::ZEMTU  (:,:)
      REAL,POINTER ::ZTRSOC (:,:)
      REAL,POINTER ::ZEMTC  (:,:)
      REAL,POINTER ::ZTRSOD (:)


      IPT    = 1
      ILEN   = KLEV + 1
      ZCAPH  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZCHTI  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ILEN   = KLEV
      ZCAP   => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZCLC   => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZCTI   => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ISAVPT = IPT
      ZQS    => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZQWV   => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZQLWP  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZQIWP  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ILEN   = 2
      ZCALD  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZCALP  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ILEN   = 1
      ZCALTE => ZWKFGD(1:NDLON+2,IPT)
      IPT    = IPT + ILEN
      ZCTS   => ZWKFGD(1:NDLON+2,IPT)
      IPT    = IPT + ILEN
!------------------     
      ZSLM   => ZWKFGD(1:NDLON+2,IPT)
      IPT    = IPT + ILEN
      IPT    = ISAVPT
      ILEN   = 3*(KLEV+1)+5
      ZWKFGD2=> ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = ISAVPT
      ILEN   = KLEV+1
      ZTRSO  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZEMTD  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZEMTU  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ILEN   = 2
      ZTRSOC => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ZEMTC  => ZWKFGD(1:NDLON+2,IPT:IPT+ILEN-1)
      IPT    = IPT + ILEN
      ILEN   = 1
      ZTRSOD => ZWKFGD(1:NDLON+2,IPT)

!     ------------------------------------------------------------------

!*       1.    PREPARATORY WORK
!              ----------------


      NIMP=0
      NOUT=0
      ZRII0=RII0


!*       1.01    PARAMETERS EXTRACTED FROM COMDECKS (NON-TRANSPORTABLE)
!                ------------------------------------------------------


      IRADPFR=NRADPFR
      IRADPLA=NRADPLA
      ISTEP  =NSTEP



!*       1.02    PARAMETERS FOR LOCAL DIAGNOSTICS
!                --------------------------------


      ZBUD=1.


!*       1.03    LOCAL CONSTANTS
!                ---------------


      ZCRAE=RRAE*(RRAE+2.)



!*       1.1     UNMERGE THE LATITUDE LINES IN KPROMA-LONG VECTOR
!                ------------------------------------------------


!***********************************************************************

      IRLON=0
      IOFF=0

      DO JGL=KGL1,KGL2
        IF( NSTAGP(JGL).EQ.0 ) CYCLE
        IF( LMESSP )THEN
          IBEG=NSTAGP(JGL)
          IEND=NSTAGP(JGL)+NONL(NPTRFLOFF+JGL,MYSETB)-1
        ELSEIF (L2PHYS) THEN
          IBEG=2
          IEND=KEND-KST+IBEG
        ELSE
          IBEG=NSTABUF(JGL)+1
          IEND=NSTABUF(JGL)+NLOEN(JGL)
!        IBEG=NSTAGP(JGL)-NSTAGP(KGL1)+2
!        IEND=NSTAGP(JGL)-NSTAGP(KGL1)+1+NONL(NPTRFLOFF+JGL,MYSETB)
        ENDIF
        ILONS=IEND-IBEG+1


!*       1.2     SET PARAMETERS FOR SPACE INTERPOLATION
!                --------------------------------------


        IRINT    =NRIRINT(JGL)
        IF( LMESSP )THEN
          IMAX     =NRIMAX (JGL,MYSETB)
          IRFRSTOFF=NRFRSTOFF(JGL,MYSETB)
        ELSEIF (L2PHYS) THEN
          IRINT    =1
          IMAX     =ILONS     
          IRFRSTOFF=0
        ELSE
          IMAX     =NRIMAX (JGL,1)
          IRFRSTOFF=0
        ENDIF
!GM   WRITE(0,'(2(i4,1X)," RADINT LOOP1: ROW=",I3," IBEG=",I5,
!GM  + " IEND=",I5," ILONS=",I5," IRINT=",I1," IMAX=",I5)') 
!GM  + MYSETA,MYSETB,JGL,IBEG,IEND,ILONS,IRINT,IMAX

!     ------------------------------------------------------------------

!*         2.     FULL GRID COMPUTATIONS ON ONE LINE
!                 ----------------------------------


!*         2.1    FULL-LEVEL QUANTITIES


        DO JK=1,KLEV
          ILFU=0
!OCL  NOALIAS
          DO JL=IBEG,IEND
            ILFU=ILFU+1
            ZCAP(ILFU,JK)=PAPRSF(JL,JK)
            ZCTI(ILFU,JK)=PT(JL,JK)
            ZCLC(ILFU,JK)=MIN(MAX(PCLFR(JL,JK),REPCLC),1.-REPCLC)
            ZQWV(ILFU,JK)=PQ(JL,JK)
            ZQS (ILFU,JK)=PQS(JL,JK)
            IF (ZCLC(ILFU,JK).GT.REPCLC) THEN
              ZQLWP(ILFU,JK)=PQLWP(JL,JK)/ZCLC(ILFU,JK)
              ZQIWP(ILFU,JK)=PQIWP(JL,JK)/ZCLC(ILFU,JK)
            ELSE
              ZQLWP(ILFU,JK)=0.
              ZQIWP(ILFU,JK)=0.
            ENDIF
          ENDDO
        ENDDO

        IF (LRAYFM) THEN
          DO JK=1,KLEV
            ILFU=0
            DO JL=IBEG,IEND
              ILFU=ILFU+1
! PQO3 (kg/kg) -> ZPQO3 (ppm Pa/Pa)
              ZPQO3(ILFU,JK)=PQO3(JL,JK)
     &         * PDP(JL,JK)
     &         * RMD/RMO3
            ENDDO
          ENDDO
          DO JM=1,5
            DO JK=1,KLEV
              ILFU=0
              DO JL=IBEG,IEND
                ILFU=ILFU+1
                ZPAER(ILFU,JK,JM)=PAER(JL,JK,JM)
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!*         2.2    HALF-LEVEL QUANTITIES


        DO JK=2,KLEV
          ILFU=0
!OCL  NOALIAS
          DO JL=IBEG,IEND
            ILFU=ILFU+1
            ZCAPH(ILFU,JK)=PAPRS(JL,JK)
            PTH(JL,JK)=(PT(JL,JK-1)*PAPRSF(JL,JK-1)
     &       *(PAPRSF(JL,JK)-PAPRS(JL,JK))
     &       +PT(JL,JK)*PAPRSF(JL,JK)*(PAPRS(JL,JK)-PAPRSF(JL,JK-1)))
     &       *(1./(PAPRS(JL,JK)*(PAPRSF(JL,JK)-PAPRSF(JL,JK-1))))
            ZCHTI(ILFU,JK)=PTH(JL,JK)
          ENDDO
        ENDDO

!*         2.3     QUANTITIES AT BOUNDARIES


        ILFU=0
!OCL  NOALIAS
        DO JL=IBEG,IEND
          ILFU=ILFU+1
          ZCAPH(ILFU,1)=PAPRS(JL,1)
          ZCAPH(ILFU,KLEV+1)=PAPRS(JL,KLEV+1)
          ZCTS(ILFU)=PTS(JL)
!------------------     
          ZSLM(ILFU)=PSLM(JL)
          PTH(JL,KLEV+1)=PTS(JL)
          PTH(JL,1)=PT(JL,1)-PAPRSF(JL,1)*(PT(JL,1)-PTH(JL,2))
     &     /(PAPRSF(JL,1)-PAPRS(JL,2))
          ZCALD(ILFU,1)=PALBD(JL,1)
          ZCALD(ILFU,2)=PALBD(JL,2)
          ZCALP(ILFU,1)=PALBP(JL,1)
          ZCALP(ILFU,2)=PALBP(JL,2)
          ZCALTE(ILFU)=PEMIS(JL)
          ZCHTI(ILFU,KLEV+1)=PTH(JL,KLEV+1)
          ZCHTI(ILFU,1)=PTH(JL,1)
        ENDDO


!     ------------------------------------------------------------------

!*         3.      PREPARE INPUT ARRAYS ON THE SAMPLED/COARSE GRID


!*         3.1     SOLAR ZENITH ANGLE IS SAMPLED AND EARTH'S CURVATURE
!                                     CORRECTED


        ILSA=0
!GM   DO 1311 JL=IBEG,IEND,IRINT
        DO JL=IBEG+IRFRSTOFF,IEND,IRINT
          ILSA=ILSA+1
          ZAMU0(ILSA)=RRAE/(SQRT(PMU0(JL)**2+ZCRAE)-PMU0(JL))
        ENDDO


!*         3.2    PERFORM FINE TO COURSE TRANSFORMS IF REQUIRED.


!***
        IF(IRINT.GT.1) THEN
!***

!        SELECT FINE GRID TO COURSE GRID TRANSFORMATION

!        NOTICE THAT WITH LRAYFM IRINT.EQ.1

!        NRADF2C=1 : FFT
!        NRADF2C=2 : SIMPLE SAMPLING
!        NRADF2C=3 : 3-POINT MEAN SAMPLING

!------------------     
          IF= 9*KLEV+9

          IF( NRADF2C.EQ.1 )THEN

!           FINE GRID TO COURSE GRID TRANSFORMATION
!           (DIRECT-INDIRECT FOURIER TRANSFORMS)

            CALL SET99(ZTRIG,IFAX,ILONS)
            IF(ILONS.EQ.6) THEN
              IFAX(1)=2
              IFAX(2)=2
              IFAX(3)=3
            ENDIF
            IF(ILONS.EQ.8) THEN
              IFAX(1)=2
              IFAX(2)=2
              IFAX(3)=4
            ENDIF

            ISIGN=-1
            CALL FFT991(ZWKFGD,PWORK,ZTRIG,IFAX,1,NDLON+2,ILONS
     &      ,IF,ISIGN)
!***
            IMAXP2=IMAX+2
!***
            DO JK=1,KLEV
!OCL        NOALIAS
              DO JL=IMAXP2,NDLON+2
                ZCAPH (JL,JK)=0.0
                ZCHTI (JL,JK)=0.0
                ZCAP  (JL,JK)=0.0
                ZCLC  (JL,JK)=0.0
                ZCTI  (JL,JK)=0.0
                ZQS   (JL,JK)=0.0
                ZQWV  (JL,JK)=0.0
                ZQLWP (JL,JK)=0.0
                ZQIWP (JL,JK)=0.0
              ENDDO
            ENDDO
!OCL        NOALIAS
            DO JL=IMAXP2,NDLON+2
              ZCAPH (JL,KLEV+1)=0.0
              ZCHTI (JL,KLEV+1)=0.0
              ZCALD (JL,1     )=0.0
              ZCALD (JL,2     )=0.0
              ZCALP (JL,1     )=0.0
              ZCALP (JL,2     )=0.0
              ZCALTE(JL       )=0.0
              ZCTS  (JL       )=0.0
!------------------     
              ZSLM  (JL       )=0.0
            ENDDO
!***
            CALL SET99(ZTRIG,IFAX,IMAX)
            IF(IMAX.EQ.6) THEN
              IFAX(1)=2
              IFAX(2)=2
              IFAX(3)=3
            ENDIF
            IF(IMAX.EQ.8) THEN
              IFAX(1)=2
              IFAX(2)=2
              IFAX(3)=4
            ENDIF
!***
            ISIGN=1
            CALL FFT991(ZWKFGD,PWORK,ZTRIG,IFAX,1,NDLON+2,IMAX,
     &       IF,ISIGN)

!***
!***
          ELSEIF( NRADF2C.EQ.2 )THEN

!           FINE GRID TO COURSE GRID TRANSFORMATION
!           (SIMPLE SAMPLING)

            DO JK=1,IF
              ISAMP=0
!OCL        NOVREC
!GM         DO 1341 JL=1,ILONS,IRINT
              DO JL=1+IRFRSTOFF,ILONS,IRINT
                ISAMP=ISAMP+1
                ZWKFGD(ISAMP,JK)=ZWKFGD(JL,JK)
              ENDDO
            ENDDO

          ELSE

!           INVALID FINE GRID TO COURSE GRID TRANSFORMATION

            CALL ABOR1(' **RADINT** Invalid Fine to Course Grid Option')

          ENDIF

!*           3.3     SECURITY COMPUTATIONS FOR CRITICAL VARIABLES.


          DO JK=1,KLEV
!OCL     NOALIAS
            DO JL=1,IMAX
              ZCLC(JL,JK)=MAX(REPCLC,MIN(1.-REPCLC,ZCLC(JL,JK)))
              ZQS(JL,JK) =MAX(2.*REPH2O,ZQS(JL,JK))
              ZQWV(JL,JK)=MAX(REPH2O,MIN(ZQWV(JL,JK),
     &         ZQS(JL,JK)*(1.-REPH2O)))
              ZQLWP(JL,JK)=MAX(REPH2O,ZQLWP(JL,JK))
              ZQIWP(JL,JK)=MAX(REPH2O,ZQIWP(JL,JK))
            ENDDO
          ENDDO

!OCL     NOALIAS
          DO JL=1,IMAX
            ZCALD(JL,1)=MIN( 1.,MAX(REPALB,ZCALD(JL,1)))
            ZCALD(JL,2)=MIN( 1.,MAX(REPALB,ZCALD(JL,2)))
            ZCALP(JL,1)=MIN( 1.,MAX(REPALB,ZCALP(JL,1)))
            ZCALP(JL,2)=MIN( 1.,MAX(REPALB,ZCALP(JL,2)))
          ENDDO

        ENDIF
!***


        IF(.NOT.LRAYFM) THEN
          CALL  RADACT ( IBEG+IRFRSTOFF, IEND  , KPROMA, KTDIA, KLEV
     &     , IRINT , NDLON , 0     , 1
     &     , PAPRS , PGEMU , PCLON , PSLON, ZCHTI
     &     , ZQAER , ZQOZ  )
          IF (NOZOCL.EQ.1.AND..NOT.LEPO3RA) THEN 
            CALL RADOZC ( IBEG+IRFRSTOFF,IEND , KPROMA, KTDIA, KLEV
     &       , IRINT , NDLON , 0  
     &       , PAPRS , PGEMU
     &       , ZQOZ   )
          ENDIF

          IF(LEPO3RA.AND.LGPO3) THEN
            DO JK=1,KLEV
              ILFU=0
              DO JL=IBEG,IEND
                ILFU=ILFU+1
                ZQOZ(ILFU,JK)=PECPO3(JL,JK) * PDP(JL,JK)
              ENDDO
            ENDDO
          ENDIF
        ENDIF



!     ------------------------------------------------------------------

!*         4.      SPLITTED LOOP OVER LATITUDE.
!*                 -------- ---- ---- ---------



!*         4.1     SAMPLED INPUTS ON REDUCED GRID


        DO JL=1,IMAX
          ZSMU0  (JL+IOFF)  =ZAMU0  (JL)
          ZSALD  (JL+IOFF,1)=ZCALD  (JL,1)
          ZSALD  (JL+IOFF,2)=ZCALD  (JL,2)
          ZSALP  (JL+IOFF,1)=ZCALP  (JL,1)
          ZSALP  (JL+IOFF,2)=ZCALP  (JL,2)
          ZSALTE (JL+IOFF)  =ZCALTE (JL)
          ZSTS   (JL+IOFF)  =ZCTS   (JL)
!------------------  
          ZSSLM  (JL+IOFF)  =ZSLM   (JL)   
          ZSHTI  (JL+IOFF,1)=ZCHTI  (JL,1)
          ZSHPR  (JL+IOFF,1)=ZCAPH  (JL,1)
        ENDDO
        DO JK=1,KLEV
          IKL=KLEV+1-JK
          DO JL=1,IMAX
            ZSTI  (JL+IOFF,JK)  =ZCTI  (JL,JK)
            ZSPR  (JL+IOFF,JK)  =ZCAP  (JL,JK)
            ZSHTI (JL+IOFF,JK+1)=ZCHTI (JL,JK+1)
            ZSHPR (JL+IOFF,JK+1)=ZCAPH (JL,JK+1)
            ZSQS  (JL+IOFF,JK)  =MAX(REPSCQ,ZQS(JL,JK))
            ZSWV  (JL+IOFF,JK)  =MAX(REPSCQ,ZQWV(JL,JK))
            ZSCLC (JL+IOFF,JK)  =ZCLC  (JL,JK)
            ZSLWA (JL+IOFF,JK)  =ZQLWP (JL,JK)*ZCLC(JL,JK)
            ZSIWA (JL+IOFF,JK)  =ZQIWP (JL,JK)*ZCLC(JL,JK)
            ZSDP  (JL+IOFF,JK)  =ZSHPR (JL+IOFF,JK+1)-ZSHPR(JL+IOFF,JK)
          ENDDO
        ENDDO
!***

        IF(.NOT.LRAYFM) THEN
          DO JK=1,KLEV
            DO JL=1,IMAX
              ZSAER (JL+IOFF,JK,1)=ZQAER (JL,JK,1)
              ZSAER (JL+IOFF,JK,2)=ZQAER (JL,JK,2)
              ZSAER (JL+IOFF,JK,3)=ZQAER (JL,JK,3)
              ZSAER (JL+IOFF,JK,4)=ZQAER (JL,JK,4)
              ZSAER (JL+IOFF,JK,5)=ZQAER (JL,JK,5)
              ZSOZ  (JL+IOFF,JK)  =ZQOZ  (JL,JK)
            ENDDO
          ENDDO
        ELSE
          DO JK=1,KLEV
            DO JL=1,IMAX
              ZSAER(JL+IOFF,JK,1) =ZPAER (JL,JK,1)
              ZSAER(JL+IOFF,JK,2) =ZPAER (JL,JK,2)
              ZSAER(JL+IOFF,JK,3) =ZPAER (JL,JK,3)
              ZSAER(JL+IOFF,JK,4) =ZPAER (JL,JK,4)
              ZSAER(JL+IOFF,JK,5) =ZPAER (JL,JK,5)
              ZSOZ(JL+IOFF,JK)    =ZPQO3 (JL,JK)
            ENDDO
          ENDDO
        ENDIF
!***

        IF (NAER.EQ.0) THEN
          DO JAER = 1 , 5
            DO JK = 1 , KLEV
              DO JL = 1 , IMAX
                ZSAER(JL+IOFF,JK,JAER) = RCAEROS
              ENDDO
            ENDDO
          ENDDO
        ELSE
          DO JK = 1 , KLEV
            DO JL = 1 , IMAX
              ZSAER(JL+IOFF,JK, 4  ) = RCAEROS
            ENDDO
          ENDDO
        ENDIF

        IOFF=IOFF+IMAX
        IRLON=IRLON+IMAX

      ENDDO

!***********************************************************************



!GM   WRITE(0,'(2(i4,1X)," RADINT : NGPTOT=",I6," IRLON=",I6)')
!GM  + MYSETA,MYSETB,NGPTOT,IRLON

      IF( LMESSP )THEN

! LOAD BALANCE COURSE GRID

        IF( LRADLB .AND. NRINT.GT.1 .AND. NPROCA*NPROCB.GT.1 )THEN
          CALL RADCLB(KLEV,IRLON,IRLONR,KSPROMA
     &     ,.TRUE.
     &     ,ZSALD  ,ZSALP  ,ZSALTE ,ZSMU0  ,ZSTS   ,ZSSLM
     &     ,ZSHPR  ,ZSHTI  ,ZSAER  ,ZSCLC  ,ZSIWA  ,ZSLWA
     &     ,ZSDP   ,ZSOZ   ,ZSPR   ,ZSQS   ,ZSTI
     &     ,ZSWV   ,ZSTRSO ,ZSLWFC
     &     ,ZSSWFC ,ZSFRTH ,ZSFRSO ,ZSFRSOD)
        ELSE
          IRLONR=IRLON
        ENDIF
      ELSE
        IRLONR=IRLON
      ENDIF


!***********************************************************************

      DO JRL=1,IRLONR,KRPROMA


!  SETUP KRPROMA LONG ARRAYS FOR RADIATION SCHEME

        IBEG=JRL
        IEND=MIN(IBEG+KRPROMA-1,IRLONR)
        IRLONI=IEND-IBEG+1
!GM   WRITE(NULOUT,'(" RADINT LOOP2: IBEG=",I5," IEND=",I5,
!GM  + " IRLONI=",I5," IRLONR=",I5," KRPROMA=",I5)')
!GM  + IBEG,IEND,IRLONI,IRLONR,KRPROMA
        DO JL=1,IRLONI
          ZRMU0  (JL)  =ZSMU0  (JRL+JL-1)
          ZRALD  (JL,1)=ZSALD  (JRL+JL-1,1)
          ZRALD  (JL,2)=ZSALD  (JRL+JL-1,2)
          ZRALP  (JL,1)=ZSALP  (JRL+JL-1,1)
          ZRALP  (JL,2)=ZSALP  (JRL+JL-1,2)
          ZRALTE (JL)  =ZSALTE (JRL+JL-1)
          ZRTS   (JL)  =ZSTS   (JRL+JL-1)
!--------------------     
          ZRSLM  (JL)  =ZSSLM  (JRL+JL-1)
          ZRHTI  (JL,1)=ZSHTI  (JRL+JL-1,1)
          ZRHPR  (JL,1)=ZSHPR  (JRL+JL-1,1)
        ENDDO
        DO JK=1,KLEV
          DO JL=1,IRLONI
            ZRTI  (JL,JK)  =ZSTI  (JRL+JL-1,JK)
            ZRPR  (JL,JK)  =ZSPR  (JRL+JL-1,JK)
            ZRHTI (JL,JK+1)=ZSHTI (JRL+JL-1,JK+1)
            ZRHPR (JL,JK+1)=ZSHPR (JRL+JL-1,JK+1)
            ZRAER (JL,JK,1)=ZSAER (JRL+JL-1,JK,1)
            ZRAER (JL,JK,2)=ZSAER (JRL+JL-1,JK,2)
            ZRAER (JL,JK,3)=ZSAER (JRL+JL-1,JK,3)
            ZRAER (JL,JK,4)=ZSAER (JRL+JL-1,JK,4)
            ZRAER (JL,JK,5)=ZSAER (JRL+JL-1,JK,5)
            ZROZ  (JL,JK)  =ZSOZ  (JRL+JL-1,JK)
            ZRQS  (JL,JK)  =ZSQS  (JRL+JL-1,JK)
            ZRWV  (JL,JK)  =ZSWV  (JRL+JL-1,JK)
            ZRCLC (JL,JK)  =ZSCLC (JRL+JL-1,JK)
            ZRLWA (JL,JK)  =ZSLWA (JRL+JL-1,JK)
            ZRIWA (JL,JK)  =ZSIWA (JRL+JL-1,JK)
            ZRDP  (JL,JK)  =ZSDP  (JRL+JL-1,JK)
          ENDDO
        ENDDO

!*         4.2     CALL TO ACTUAL RADIATION SCHEME


!GM   WRITE(NULOUT,'(" RADINT : CALLING RADLSW")')

        CALL RADLSW
     &   (   1   , IRLONI , KRPROMA , KTDIA , KLEV
     &   , KMODE , KFLUX  , KRAD    , NAER
     &   , ZRII0
     &   , ZRAER , ZRALD  , ZRALP   , ZRHPR , ZRPR  , PCCO2
!--------------------     
     &   , ZRCLC , ZRDP   , ZRALTE  , ZRSLM , ZRMU0 , ZROZ , ZRWV
     &   , ZRIWA , ZRLWA  , ZRQS    , ZRHTI , ZRTI  , ZRTS
! FLUX OUTPUTS
     &   , ZRLWFC, ZRFRTH , ZRSWFC  , ZRFRSO, ZRFRSOD ) 


!  COPY BACK KRPROMA RESULT ARRAYS

        DO JL=1,IRLONI
          ZSMU0  (JRL+JL-1)=ZRMU0  (JL)
          ZSFRSOD(JRL+JL-1)=ZRFRSOD(JL)
        ENDDO
        DO JK=1,KLEV+1
          DO JL=1,IRLONI
            ZSHTI  (JRL+JL-1,JK)=ZRHTI  (JL,JK)
            ZSFRSO (JRL+JL-1,JK)=ZRFRSO (JL,JK)
            ZSSWFC (JRL+JL-1,JK)=ZRSWFC (JL,JK)
            ZSFRTH (JRL+JL-1,JK)=ZRFRTH (JL,JK)
            ZSLWFC (JRL+JL-1,JK)=ZRLWFC (JL,JK)
          ENDDO
        ENDDO

      ENDDO

!***********************************************************************


      IF( LMESSP )THEN

! RESTORE COARSE GRID BACK TO NON LOAD BALANCED STATE

        IF( LRADLB .AND. NRINT.GT.1 .AND. NPROCA*NPROCB.GT.1 )THEN
          CALL RADCLB(KLEV,IRLON,IRLONR,KSPROMA
     &     ,.FALSE.
     &     ,ZSALD  ,ZSALP  ,ZSALTE ,ZSMU0  ,ZSTS   ,ZSSLM
     &     ,ZSHPR  ,ZSHTI  ,ZSAER  ,ZSCLC  ,ZSIWA  ,ZSLWA
     &     ,ZSDP   ,ZSOZ   ,ZSPR   ,ZSQS   ,ZSTI
     &     ,ZSWV   ,ZSTRSO ,ZSLWFC
     &     ,ZSSWFC ,ZSFRTH ,ZSFRSO ,ZSFRSOD)
        ENDIF


! GET COURSE GRID BOUNDARY DATA

        IF( NRINT.GT.1 .AND. NRADC2F.EQ.2 .AND.
     &      (LSPLIT.OR.NPROCB.GT.1) )THEN
          CALL RADCBDY(KST,KEND,KLEV,KSPROMA
     &                ,ZSMU0   ,ZSHTI
     &                ,ZSLWFC  ,ZSSWFC   ,ZSFRTH   ,ZSFRSO,  ZSFRSOD
     &                ,ZBMU0   ,ZBHTI
     &                ,ZBLWFC  ,ZBSWFC   ,ZBFRTH   ,ZBFRSO,  ZBFRSOD)
        ENDIF
      ENDIF


!***********************************************************************


      IOFF=0

      DO JGL=KGL1,KGL2
        IF( NSTAGP(JGL).EQ.0 ) CYCLE
        IF( LMESSP )THEN
          IBEG=NSTAGP(JGL)
          IEND=NSTAGP(JGL)+NONL(NPTRFLOFF+JGL,MYSETB)-1
        ELSEIF (L2PHYS) THEN
          IBEG=2
          IEND=KEND-KST+IBEG
        ELSE
          IBEG=NSTABUF(JGL)+1
          IEND=NSTABUF(JGL)+NLOEN(JGL)
        ENDIF
        ILONS=IEND-IBEG+1


!*       1.2     SET PARAMETERS FOR SPACE INTERPOLATION
!                --------------------------------------


        IRINT    =NRIRINT(JGL)
        IF( LMESSP )THEN
          IMAX     =NRIMAX (JGL,MYSETB)
          IRFRSTOFF=NRFRSTOFF(JGL,MYSETB)
        ELSEIF (L2PHYS) THEN
          IRINT    =1
          IMAX     =ILONS     
          IRFRSTOFF=0
        ELSE
          IMAX     =NRIMAX (JGL,1)
          IRFRSTOFF=0
        ENDIF
!GM   WRITE(0,'(2(i4,1X)," RADINT LOOP3: ROW=",I3," IBEG=",I5,
!GM  + " IEND=",I5," ILONS=",I5," IRINT=",I1," IMAX=",I5)') 
!GM  + MYSETA,MYSETB,JGL,IBEG,IEND,ILONS,IRINT,IMAX


!***

!*         4.3     TRANSFORM FLUXES TO MODEL HISTORICAL VARIABLES



        DO JK=1,KLEV+1
!OCL  NOALIAS
          DO JL=1,IMAX
            ZTRSO (JL,JK)=ZSFRSO(JL+IOFF,JK)/(ZRII0*ZSMU0(JL+IOFF))
!      ZEMTD (JL,JK)=ZSFRTH(JL+IOFF,JK)/(RSIGMA*ZSHTI(JL+IOFF,JK)**4)
!      ZEMTU (JL,JK)=ZSFRTH(JL+IOFF,JK)/(RSIGMA*ZSHTI(JL+IOFF,JK)**4)
            ZEMTD (JL,JK)=ZSFRTH(JL+IOFF,JK)
            ZEMTU (JL,JK)=ZSFRTH(JL+IOFF,JK)
          ENDDO
        ENDDO
        DO JL=1,IMAX
          ZTRSOD(JL)=ZSFRSOD(JL+IOFF)/(ZRII0*ZSMU0(JL+IOFF))
        ENDDO
        IF (KMODE.NE.0) THEN
!OCL     NOALIAS
          DO JL=1,IMAX
            ZTRSOC(JL, 1)=ZSSWFC(JL+IOFF,     1)/(ZRII0*ZSMU0(JL+IOFF))
            ZTRSOC(JL, 2)=ZSSWFC(JL+IOFF,KLEV+1)/(ZRII0*ZSMU0(JL+IOFF))
!         ZEMTC (JL, 1)=ZSLWFC(JL+IOFF,     1)/
!     1                     (RSIGMA*ZSHTI(JL+IOFF, 1)**4)
!         ZEMTC (JL, 2)=ZSLWFC(JL+IOFF,KLEV+1)/
!     1                     (RSIGMA*ZSHTI(JL+IOFF,KLEV+1)**4)
            ZEMTC (JL, 1)=ZSLWFC(JL+IOFF,     1)
            ZEMTC (JL, 2)=ZSLWFC(JL+IOFF,KLEV+1)
          ENDDO
        ELSE
!OCL     NOALIAS
          DO JL=1,IMAX
            ZTRSOC(JL, 1)=ZTRSO (JL,     1)
            ZTRSOC(JL, 2)=ZTRSO (JL,KLEV+1)
!         ZEMTC (JL, 1)=ZSFRTH(JL+IOFF,     1)/
!     1                     (RSIGMA*ZSHTI(JL+IOFF, 1)**4)
!         ZEMTC (JL, 2)=ZSFRTH(JL+IOFF,KLEV+1)/
!     1                     (RSIGMA*ZSHTI(JL+IOFF,KLEV+1)**4)
            ZEMTC (JL, 1)=ZSFRTH(JL+IOFF,     1)
            ZEMTC (JL, 2)=ZSFRTH(JL+IOFF,KLEV+1)
          ENDDO
        ENDIF
        IF( LMESSP )THEN
          IF( IRINT.GT.1 .AND. NRADC2F.EQ.2 .AND.
     &     (LSPLIT.OR.NPROCB.GT.1) )THEN
            I_RADCT=NRCNEEDW(JGL,MYSETB)+NRCNEEDE(JGL,MYSETB)
            DO JK=1,KLEV+1
!OCL     NOALIAS
              DO JL=1,I_RADCT
                ZTRSO (IMAX+JL,JK)=ZBFRSO(JL,JK,JGL)/(ZRII0*ZBMU0(JL,
     &           JGL))
!         ZEMTD (IMAX+JL,JK)=ZBFRTH(JL,JK,JGL)/
!     1                      (RSIGMA*ZBHTI(JL,JK,JGL)**4)
!         ZEMTU (IMAX+JL,JK)=ZBFRTH(JL,JK,JGL)/
!     1                      (RSIGMA*ZBHTI(JL,JK,JGL)**4)
                ZEMTD (IMAX+JL,JK)=ZBFRTH(JL,JK,JGL)
                ZEMTU (IMAX+JL,JK)=ZBFRTH(JL,JK,JGL)
              ENDDO
            ENDDO
            DO JL=1,I_RADCT
              ZTRSOD(IMAX+JL)=ZBFRSOD(JL,JGL)/(ZRII0*ZBMU0(JL,JGL))
            ENDDO
            IF (KMODE.NE.0) THEN

!OCL     NOALIAS
              DO JL=1,I_RADCT
                ZTRSOC(IMAX+JL, 1)=ZBSWFC(JL,     1,JGL)/(ZRII0*
     &           ZBMU0(JL,JGL))
                ZTRSOC(IMAX+JL, 2)=ZBSWFC(JL,KLEV+1,JGL)/(ZRII0*
     &           ZBMU0(JL,JGL))
!         ZEMTC (IMAX+JL, 1)=ZBLWFC(JL,     1,JGL)/
!     1                     (RSIGMA*ZBHTI(JL, 1,JGL)**4)
!         ZEMTC (IMAX+JL, 2)=ZBLWFC(JL,KLEV+1,JGL)/
!     1                     (RSIGMA*ZBHTI(JL,KLEV+1,JGL)**4)
                ZEMTC (IMAX+JL, 1)=ZBLWFC(JL,     1,JGL)
                ZEMTC (IMAX+JL, 2)=ZBLWFC(JL,KLEV+1,JGL)
              ENDDO
            ELSE

!OCL     NOALIAS
              DO JL=1,I_RADCT
                ZTRSOC(IMAX+JL, 1)=ZTRSO (IMAX+JL,     1)
                ZTRSOC(IMAX+JL, 2)=ZTRSO (IMAX+JL,KLEV+1)
!         ZEMTC (IMAX+JL, 1)=ZBFRTH(     JL,     1,JGL)/
!     1                     (RSIGMA*ZBHTI(JL, 1,JGL)**4)
!         ZEMTC (IMAX+JL, 2)=ZBFRTH(     JL,KLEV+1,JGL)/
!     1                     (RSIGMA*ZBHTI(JL,KLEV+1,JGL)**4)
                ZEMTC (IMAX+JL, 1)=ZBFRTH(     JL,     1,JGL)
                ZEMTC (IMAX+JL, 2)=ZBFRTH(     JL,KLEV+1,JGL)
              ENDDO
            ENDIF
          ENDIF
        ENDIF


!*         4.4     END OF SPLITTED LOOP.


!     ------------------------------------------------------------------

!*         5.     DISTRIBUTION OF RESULTS TO FULL GRID.
!                 ------------ -- ------- -- ---- -----



!*         5.1    PERFORM COURSE TO FINE TRANSFORMS IF REQUIRED.


!***
        IF(IRINT.GT.1) THEN
!***

!        SELECT COURSE GRID TO FINE GRID TRANSFORMATION

!        NRADC2F=1 : FFT
!        NRADC2F=2 : CUBIC INTERPOLATION


         
          IF( NRADC2F.EQ.1 )THEN

!           FFT COURSE GRID TO FINE GRID TRANSFORMATION

            IMAXP2=IMAX+2
            DO JK=1,KLEV+1
!OCL        NOALIAS
              DO JL=IMAXP2,NDLON+2
                ZTRSO(JL,JK)=0.0
                ZEMTD(JL,JK)=0.0
                ZEMTU(JL,JK)=0.0
              ENDDO
            ENDDO
            DO JK=1,     2
!OCL        NOALIAS
              DO JL=IMAXP2,NDLON+2
                ZTRSOC(JL,JK)=0.0
                ZEMTC(JL,JK)=0.0
              ENDDO
            ENDDO
            DO  JL=IMAXP2,NDLON+2
              ZTRSOD(JL)=0.0
            ENDDO

            IF( NRADF2C.NE.1 )THEN
!***
              CALL SET99(ZTRIG,IFAX,IMAX)
              IF(IMAX.EQ.6) THEN
                IFAX(1)=2
                IFAX(2)=2
                IFAX(3)=3
              ENDIF
              IF(IMAX.EQ.8) THEN
                IFAX(1)=2
                IFAX(2)=2
                IFAX(3)=4
              ENDIF
!***
            ENDIF

            IF=3*(KLEV+1)+5
            ISIGN=-1
            CALL FFT991(ZWKFGD2,PWORK,ZTRIG,IFAX,1,NDLON+2,IMAX,
     &       IF,ISIGN)

            DO JK=1,KLEV+1
!OCL        NOALIAS
              DO JL=IMAXP2,NDLON+2
                ZTRSO(JL,JK)=0.0
                ZEMTD(JL,JK)=0.0
                ZEMTU(JL,JK)=0.0
              ENDDO
            ENDDO
            DO JK=1,     2
!OCL        NOALIAS
              DO JL=IMAXP2,NDLON+2
                ZTRSOC(JL,JK)=0.0
                ZEMTC(JL,JK)=0.0
              ENDDO
            ENDDO
            DO JL=IMAXP2,NDLON+2
              ZTRSOD(JL)=0.0
            ENDDO
!***
            CALL SET99(ZTRIG,IFAX,ILONS)
            IF(ILONS.EQ.6) THEN
              IFAX(1)=2
              IFAX(2)=2
              IFAX(3)=3
            ENDIF
            IF(ILONS.EQ.8) THEN
              IFAX(1)=2
              IFAX(2)=2
              IFAX(3)=4
            ENDIF
!***
            ISIGN=1
            CALL FFT991(ZWKFGD2,PWORK,ZTRIG,IFAX,1,NDLON+2,
     &       ILONS,IF,ISIGN)
!***
          ELSEIF( NRADC2F.EQ.2 )THEN

!           CUBIC INTERPOLATION COURSE GRID TO FINE GRID TRANSFORMATION

            IF( LMESSP )THEN
              IF( IMAX.LT.4 .AND.
     &            NSTA(NPTRFLOFF+JGL,MYSETB).EQ.1 .AND.
     &            ILONS.EQ.NLOEN(JGL) )THEN
                WRITE(NULOUT,'(" RADINT : IMAX=",I4," ILONS=",I4)')
     &           IMAX,ILONS
                CALL ABOR1(' RADINT: IMAX TOO SMALL FOR NRADC2F.EQ.2')
              ENDIF
            ELSE
              IF( IMAX.LT.4 )THEN
                WRITE(NULOUT,'(" RADINT : IMAX=",I4," ILONS=",I4)')
     &            IMAX,ILONS
                CALL ABOR1(' RADINT: IMAX TOO SMALL FOR NRADC2F.EQ.2')
              ENDIF
            ENDIF

! Set up indices for course grid
! and correct boundary indices, test we have a whole latitude

            IF( NSTA(NPTRFLOFF+JGL,MYSETB).EQ.1 .AND.
     &          ILONS.EQ.NLOEN(JGL) )THEN
              DO JL=1,IMAX
                INDC(-1,JL)=JL-1
                INDC( 0,JL)=JL
                INDC( 1,JL)=JL+1
                INDC( 2,JL)=JL+2
              ENDDO
              INDC(-1,     1)=IMAX
              INDC( 2,IMAX-1)=1
              INDC( 1,IMAX  )=1
              INDC( 2,IMAX  )=2
              ILMAX=IMAX
            ELSE
              IF( IRFRSTOFF.EQ.0 )THEN

! We don't have a whole latitude, and first fine point is also a course point.
! This means we don't need an extra course point to the west.

                DO JL=1,IMAX
                  INDC(-1,JL)=JL-1
                  INDC( 0,JL)=JL
                  INDC( 1,JL)=JL+1
                  INDC( 2,JL)=JL+2
                ENDDO
                INDC(-1,     1)=IMAX+1
                INDC( 2,IMAX-1)=IMAX+2
                INDC( 1,IMAX  )=IMAX+2
                INDC( 2,IMAX  )=IMAX+3
                ILMAX=IMAX+I_RADCT
              ELSE

! We don't have a whole latitude, and first fine point is not a course point.
! This means we need an extra course point to the west.

                DO JL=1,IMAX+1
                  INDC(-1,JL)=JL-2
                  INDC( 0,JL)=JL-1
                  INDC( 1,JL)=JL
                  INDC( 2,JL)=JL+1
                ENDDO
                INDC(-1,     1)=IMAX+1
                INDC( 0,     1)=IMAX+2
                INDC(-1,     2)=IMAX+2
                INDC( 2,IMAX  )=IMAX+3
                INDC( 1,IMAX+1)=IMAX+3
                INDC( 2,IMAX+1)=IMAX+4
                ILMAX=IMAX+I_RADCT
              ENDIF
            ENDIF

            IF=3*(KLEV+1)+5
            IPW=0
            DO JK=1,IF
              DO JL=1,ILMAX
                IPW=IPW+1
                ZWORK2(IPW)=ZWKFGD2(JL,JK)
              ENDDO
            ENDDO

            CALL LCUBINT(NDLON+2,ILMAX,ILONS,IF,IRINT,IRFRSTOFF,INDC,
     &                   ZWORK2,ZWKFGD2)

          ELSE

!           INVALID FINE GRID TO COURSE GRID TRANSFORMATION

            CALL ABOR1(' **RADINT** Invalid Course to Fine Grid Option')
          ENDIF

        ENDIF
!***

!*         7.2    STORAGE OF TRANSMISSIVITY AND EMISSIVITIES
!*                        IN KPROMA-LONG ARRAYS


        DO JK=1,KLEV+1
          ILFU=0
          DO JL=IBEG,IEND
            ILFU=ILFU+1
            PTRSO(JL,JK)=ZTRSO(ILFU,JK)
            PEMTD(JL,JK)=ZEMTD(ILFU,JK)
            PEMTU(JL,JK)=ZEMTU(ILFU,JK)
            PTRSO(JL,JK)=MAX( 0.0,MIN(1.0,PTRSO(JL,JK)))
!      PEMTD(JL,JK)=MAX(-20.,MIN(2.0,PEMTD(JL,JK)))
!      PEMTU(JL,JK)=MAX(-20.,MIN(2.0,PEMTU(JL,JK)))
          ENDDO
        ENDDO
        DO JK=1,2
          ILFU=0
          DO JL=IBEG,IEND
            ILFU=ILFU+1
            PCTRSO(JL,JK)=ZTRSOC(ILFU,JK)
            PCEMTR(JL,JK)=ZEMTC (ILFU,JK)
            PCTRSO(JL,JK)=MAX( 0.0,MIN(1.0,PCTRSO(JL,JK)))
!      PCEMTR(JL,JK)=MAX(-20.,MIN(2.0,PCEMTR(JL,JK)))
          ENDDO
        ENDDO
        ILFU=0
        DO JL=IBEG,IEND
          ILFU=ILFU+1
          PTRSOD(JL)=ZTRSOD(ILFU)
          PTRSOD(JL)=MAX( 0.0,MIN(1.0,PTRSOD(JL)))
        ENDDO

        IOFF=IOFF+IMAX

      ENDDO


!***********************************************************************



!     -----------------------------------------------------------------

      RETURN
      END SUBROUTINE RADINT
