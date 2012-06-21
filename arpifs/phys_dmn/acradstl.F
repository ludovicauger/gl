      SUBROUTINE ACRADSTL ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KJN,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                 PT5,PAPHI5,PAPHIF5,PAPRSF5,PQ5,PDELP5,
     &                 PRDELP5,PFPLC5,
     &                 PT,PAPHI,PAPHIF,PAPRSF,PQ,PDELP,
     &                 PRDELP,PFPLC,
! - INPUT  1D .
     &                 PALB,PEMIS,PMU0,
     &                 PTS,PQS,
! - CONSTANTES.
     &                 PAC,PCOR,
     &                 PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,
     &                 PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,
     &                 PRAT4C,PRAT4N,PRAT5C,PRAT5N,           
! - OUTPUT 2D .
     &                 PFRSO5,PFRTH5,
     &                 PFRSO,PFRTH,
! - LOCK ARGUMENTS .
     &                 CDLOCK)

!**** *ACRADSTL * - TANGENT LINEAR OF COMPUTATION OF RADIATIVE FLUXES.

!     Subject.
!     --------
!     Tangent linear of:
!     - ROUTINE FOR CALCULATION OF RADIATIVE FLUXES:
!         THERMAL RADIATION
!         SOLAR RADIATION 

!**   Interface.
!     ----------
!        *CALL* *ACRADSTL*


! -   ARGUMENTS FOR INPUT
!     -------------------

! - DIMENSIONAL PARAMETERS OF PHYSICS

! KIDIA      : START OF HORIZONTAL LOOP (IST in CPG). 
! KFDIA      : END OF HORIZONTAL LOOP (IEND in CPG).
! KLON       : HORIZONTAL DIMENSIONAL.
! KTDIA      : START OF THE VERTICAL LOOP IN THE PHYSIC (1 IN GENERAL).
! KLEV       : END OF VERTICAL LOOP AND VERTICAL DIMENSION "FULL LEVEL".
!              (NFLEV in CPG).

! - THE NAME OF THE PHYSICAL VARIABLES

! - 2D (1:KLEV) .

! PT         : TEMPERATURE.
! PAPHIF     : GEOPOTENTIAL ON FULL LEVELS.
! PDELP      : LAYER THICKNESS IN PRESSURE UNITS.
! PRDELP     : INVERSE OF LAYER THICKNESS IN PRESSURE UNITS.
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOR.
! PAPRSF     : PRESSURE ON FULL LEVELS.

! The same but for trajectory
! ---------------------------
! PT5        : TEMPERATURE.
! PAPHIF5    : GEOPOTENTIAL ON FULL LEVELS.
! PDELP5     : LAYER THICKNESS IN PRESSURE UNITS.
! PRDELP5    : INVERSE OF LAYER THICKNESS IN PRESSURE UNITS.
! PQ5        : SPECIFIC HUMIDITY OF WATER VAPOR.
! PAPRSF5    : PRESSURE ON FULL LEVELS.

! - 2D (0:KLEV) .

! PAPHI      : GEOPOTENTIAL ON HALF LEVELS.
! PFPLC      : CONVECTIVE PRECIPITATION (AS RAIN AND AS SNOW).

! The same but for trajectory
! ---------------------------
! PAPHI5     : GEOPOTENTIAL ON HALF LEVELS.
! PFPLC5     : CONVECTIVE PRECIPITATION (AS RAIN AND AS SNOW).

! - 1D

! PTS        : SURFACE TEMPERATURE


! - 1D (DIAGNOSTIC) .

! PMU0       : LOCAL COSINE OF INSTANTENOUS SOLAR ZENITH ANGLE.
! PALB       : MODEL SURFACE SHORTWAVE ALBEDO.
! PEMIS      : MODEL SURFACE LONGWAVE EMISSIVITY.


! - CONSTANTES

! PAC        : COURTIS MATRIX FOR THERMAL RADIATION FOR CLEAR SKY
! PCOR       : CORRECTION FOR CLOUDINESS FOR THERMAL RADIATION

! PRAB3C     : CLEAR-SKY PARALLEL/DIFFUSE REFLECTIVITY.  ---    
! PRAB4C     : CLEAR-SKY DIFFUSE TRANSMISSIVITY.            | equivalent
! PRAB6C     : CLEAR-SKY DIFFUSE REFLECTIVITY.              | coefficients
! PRAB3N     : CLOUDY PARALLEL/DIFFUSE REFLECTIVITY.        | from bottom 
! PRAB4N     : CLOUDY DIFFUSE TRANSMISSIVITY.               | to given 
! PRAB6N     : CLOUDY DIFFUSE REFLECTIVITY.              ---  level

! PRAT1C     : CLEAR-SKY PARALLEL TRANSMISSIVITY.        ---
! PRAT2C     : CLEAR-SKY PARALLEL/DIFFUSE TRANSMISSIVITY.   | 
! PRAT3C     : CLEAR-SKY PARALLEL/DIFFUSE REFLECTIVITY.     | 
! PRAT4C     : CLEAR-SKY DIFFUSE TRANSMISSIVITY.            | equivalent
! PRAT5C     : CLEAR-SKY DIFFUSE REFLECTIVITY.              | coefficients
! PRAT1N     : CLOUDY PARALLEL TRANSMISSIVITY.              | from top 
! PRAT2N     : CLOUDY PARALLEL/DIFFUSE TRANSMISSIVITY.      | to given 
! PRAT3N     : CLOUDY PARALLEL/DIFFUSE REFLECTIVITY.        | level
! PRAT4N     : CLOUDY DIFFUSE TRANSMISSIVITY.               |
! PRAT5N     : CLOUDY DIFFUSE REFLECTIVITY.              ---   


!-----------------------------------------------------------------------

! -   OUTPUT ARGUMENTS.
!     -----------------

! - 2D (0:KLEV) .

! PFRSO      : SHORTWAVE RADIATIVE FLUX.
! PFRTH      : LONGWAVE RADIATIVE FLUX.

! The same but for trajectory
! ---------------------------
! PFRSO5     : SHORTWAVE RADIATIVE FLUX.
! PFRTH5     : LONGWAVE RADIATIVE FLUX.


!-----------------------------------------------------------------------

! -   ARGUMENTS IMPLICITES.
!     ---------------------

! COMMON/YOMPHY /
! COMMON/YOMCST /
! COMMON/YOMPHY0/
! COMMON/YOMPHY3/
! COMMON/YOMGEM/
! COMMON/YOMSIMPHL/

!-----------------------------------------------------------------------

!     Externals.
!     ----------

!     Method.
!     -------

!     Author.
!     -------
!        96-07, M. Janiskova 

!     Modifications.
!     --------------
!        97-08, introduce CDLOCK - J.M. Piriou.
!        97-11, new cloudiness parametrization, correction of
!               computation B-matrix - M. Janiskova

!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : LNEIGE
      USE YOMCST   , ONLY : RSIGMA   ,RV       ,RCPD     ,RCPV     ,
     &            RETV     ,RCW      ,RCS      ,RLVTT    ,RLSTT    ,
     &            RTT      ,RALPW    ,RBETW    ,RGAMW    ,RALPS    ,
     &            RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD    ,
     &            RG
      USE YOMPHY0  , ONLY : NPCLO1   ,NPCLO2   ,HUCOE    ,HUTIL    ,
     &            QSNEBC   ,QSNEBS   ,QSSUSC   ,QSSUSS 
      USE YOMPHY2  , ONLY : TSPHY
      USE YOMPHY3  , ONLY : EARRT    ,QSUSX    ,RII0
      USE YOMGEM   , ONLY : VALH     ,VBH
      USE YOMSIMPHL, ONLY : LCLOUDS  ,LSMOOTHA

      IMPLICIT LOGICAL (L)


!     ------------------------------------------------------------------

      CHARACTER*7 CDLOCK
      REAL PT(KLON,KLEV),PAPHI(KLON,0:KLEV),PAPHIF(KLON,KLEV)
     &    ,PAPRSF(KLON,KLEV),PQ(KLON,KLEV)
     &    ,PDELP(KLON,KLEV),PRDELP(KLON,KLEV),PFPLC(KLON,0:KLEV)   
     &    ,PFRSO(KLON,0:KLEV),PFRTH(KLON,0:KLEV)

      REAL PT5(KLON,KLEV),PAPHI5(KLON,0:KLEV),PAPHIF5(KLON,KLEV)
     &    ,PAPRSF5(KLON,KLEV),PQ5(KLON,KLEV)
     &    ,PDELP5(KLON,KLEV),PRDELP5(KLON,KLEV),PFPLC5(KLON,0:KLEV)  
     &    ,PFRSO5(KLON,0:KLEV),PFRTH5(KLON,0:KLEV)

      REAL PTS(KLON),PALB(KLON),PMU0(KLON),PEMIS(KLON),PQS(KLON)
      REAL PAC(KLON,(KLEV+1)*(KLEV+1))
      REAL PCOR(KLON,KLEV)

      REAL PRAB3C(KLON,KLEV),PRAB3N(KLON,KLEV),PRAB4C(KLON,KLEV)
     &    ,PRAB4N(KLON,KLEV),PRAB6C(KLON,KLEV),PRAB6N(KLON,KLEV)
      REAL PRAT1C(KLON,KLEV),PRAT1N(KLON,KLEV),PRAT2C(KLON,KLEV)
     &    ,PRAT2N(KLON,KLEV),PRAT3C(KLON,KLEV),PRAT3N(KLON,KLEV)
     &    ,PRAT4C(KLON,KLEV),PRAT4N(KLON,KLEV),PRAT5C(KLON,KLEV)
     &    ,PRAT5N(KLON,KLEV)

      REAL ZPAC(KLON,0:KLEV,0:KLEV)
      REAL ZAB3(KLON,KLEV),ZAB4(KLON,KLEV),ZAB6(KLON,KLEV)
     &    ,ZAT1(KLON,KLEV),ZAT2(KLON,KLEV),ZAT3(KLON,KLEV)
     &    ,ZAT4(KLON,KLEV),ZAT5(KLON,KLEV)

      REAL ZNEBEQ(KLON,0:KLEV,0:KLEV),ZAN(KLON,0:KLEV,0:KLEV)
     &    ,ZBC(KLON,0:KLEV,0:KLEV)
      REAL ZFLS(KLON,0:KLEV),ZFLF(KLON,0:KLEV)
     &    ,ZFLM(KLON,0:KLEV),ZZBB(KLON,0:KLEV),ZZNEB(KLON,0:KLEV)
      REAL ZNEB(KLON,KLEV),ZCP(KLON,KLEV)
     &    ,ZQSAT(KLON,KLEV),ZNBSB(KLON,KLEV),ZNBST(KLON,KLEV)  
      REAL ZHUC(KLEV) 
      REAL ZMU0(KLON),ZDM0I(KLON),ZMU0I(KLON),ZCPS(KLON)
     &    ,ZALP(KLON) 

      REAL ZAB35(KLON,KLEV),ZAB45(KLON,KLEV),ZAB65(KLON,KLEV)
     &    ,ZAT15(KLON,KLEV),ZAT25(KLON,KLEV),ZAT35(KLON,KLEV)
     &    ,ZAT45(KLON,KLEV),ZAT55(KLON,KLEV)

      REAL ZNEBEQ5(KLON,0:KLEV,0:KLEV),ZAN5(KLON,0:KLEV,0:KLEV)
      REAL ZFLS5(KLON,0:KLEV),ZFLF5(KLON,0:KLEV)
     &    ,ZFLM5(KLON,0:KLEV),ZZBB5(KLON,0:KLEV),ZZNEB5(KLON,0:KLEV)
      REAL ZNEB5(KLON,KLEV),ZCP5(KLON,KLEV)
     &    ,ZQSAT5(KLON,KLEV),ZNBSB5(KLON,KLEV),ZNBST5(KLON,KLEV)  
      REAL ZVETAF(KLEV),ZVETAH(0:KLEV)

      INTEGER KIFDIA(KJN),KIIDIA(KJN)


#include "fcttrm.h"
#include "fcttrmtl.h"

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF(CDLOCK.NE.'RADSTL ') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

!*
!     ------------------------------------------------------------------
!     I. 1 - COMPUTATION OF DERIVED PARAMETERS, SECURITY CONSTANTS 



      ZEPS1=1.E-12
      ZEPSNEB=1.E-10

      ZARGLI=-250.
      ZALPHA=2./3.

      ZCPVMD=RCPV-RCPD
!*
!     -------------------------------------------------------------------
!     I. 2 - COMPUTATION OF SPECIFIC HEAT AT CONSTANT PRESSURE FOR AIR
!            Cp AND AT THE SURFACE Cps
!            COMPUTATION OF GASS CONSTANT FOR AIR AND SPECIFIC HUMIDITY
!            OF SATURATION

! - TEMPORARY 2D.

! ZCP      : VALUE OF ATMOSPHERIC Cp
! ZQSAT    : SPECIFIC HUMIDITY OF SATURATION

! The same but for trajectory
! ---------------------------
! ZCP5     : VALUE OF ATMOSPHERIC Cp
! ZQSAT5   : SPECIFIC HUMIDITY OF SATURATION

! - TEMPORARY 1D.

! ZCPS     : VALUE OF Cp AT THE SURFACE


      IF (LCLOUDS) THEN
        DO JLON=KIDIA,KFDIA
          ZCPS(JLON)=RCPD+ZCPVMD*PQS(JLON)

          DO JLEV=KTDIA,KLEV

!        SNOW OPTION DEPENDENT COMPUTATIONS.

            IF (LNEIGE) THEN
              ZDELTA=MAX(0.,SIGN(1.,RTT-PT5(JLON,JLEV)))
            ELSE
              ZDELTA=0.
            ENDIF

!        COMPUTATION OF Qsat(PT)

            ZEW15=FOEW(PT5(JLON,JLEV),ZDELTA)
            ZEW1=FOEWTL(PT(JLON,JLEV),PT5(JLON,JLEV),ZDELTA)

            ZESP15=ZEW15/PAPRSF5(JLON,JLEV)
            ZESP1=ZEW1/PAPRSF5(JLON,JLEV)
     &       -(ZEW15/PAPRSF5(JLON,JLEV)**2)*PAPRSF(JLON,JLEV) 

            ZQSAT5(JLON,JLEV)= FOQS (ZESP15)
            ZQSAT(JLON,JLEV)= FOQSTL (ZESP1,ZESP15)

            ZCP5(JLON,JLEV)=RCPD*(1.-PQ5(JLON,JLEV))+RCPV*PQ5(JLON,JLEV)
            ZCP(JLON,JLEV)=RCPD*(-PQ(JLON,JLEV))+RCPV*PQ(JLON,JLEV)

          ENDDO
        ENDDO
      ENDIF

!*
!     ------------------------------------------------------------------
!     II - COMPUTATION OF DAY/NIGHT LIMITS.

! - TEMPORARY(S) 1D .

! KIIDIA     : ARRAY OF INDICES OF BEGINNING OF "DAYLIGHT" INTERVALS.
! KIFDIA     : ARRAY OF INDICES OF END OF "DAYLIGHT" INTERVALS.


      IAUCR=0
      LLIDIA=PMU0(KIDIA).GT.0.
      LLFDIA=.FALSE.

      IF (LLIDIA) THEN
        IAUCR=1
        KIIDIA(1)=KIDIA
      ENDIF

!     NON VECTORIZED LOOP.

      DO JLON=KIDIA,KFDIA
        LLFDIA=PMU0(JLON).GT.0.

        IF (LLFDIA.NEQV.LLIDIA) THEN

          IF (LLFDIA) THEN
            IAUCR=IAUCR+1
            KIIDIA(IAUCR)=JLON
          ELSE
            KIFDIA(IAUCR)=JLON-1
          ENDIF

          LLIDIA=LLFDIA
        ENDIF

      ENDDO

      IF (LLFDIA) THEN
        KIFDIA(IAUCR)=KFDIA
      ENDIF

!*
!     ------------------------------------------------------------------
!     III.  RADIATIVE GEOMETRY.

! - TEMPORARY(S) 1D .

! ZDM0I      : HALF INVERSE OF THE MODIFIED COSINE OF THE ZENITH ANGLE.


      ZMD=0.5*EXP(0.5)
      ZEARRT=EARRT*(EARRT+2.)
      ZIEART=1./EARRT
      DO JLON=KIDIA,KFDIA
        ZDM0I(JLON)=0.5*(SQRT(PMU0(JLON)*PMU0(JLON)+ZEARRT)-PMU0(JLON))
     &   *ZIEART
      ENDDO

!*
!     ------------------------------------------------------------------
!     IV - COMPUTATION OF THE CLOUDINES OF EACH LAYER 

! - TEMPORARY 2D

! ZNEB       : FRACTIONAL CLOUDINESS FOR RADIATION.

! The same but for trajectory
! ---------------------------
! ZNEB5      : FRACTIONAL CLOUDINESS FOR RADIATION.

! - TEMPORARY 1D (KLEV)

! ZHUC       : CRITICAL MOISTURE FOR EACH LEVEL FOR ZNEB CALCULATION 

      IF (LCLOUDS) THEN


!        CRITICAL HUMIDITY

        ZVETAH(0)=VALH(0)+VBH(0)
        DO JLEV = KTDIA, KLEV
          ZVETAH(JLEV)=VALH(JLEV)+VBH(JLEV)
          ZVETAF(JLEV)=0.5*(ZVETAH(JLEV)+ZVETAH(JLEV-1))
          ZHUC(JLEV)=1.-MAX( HUCOE*ZVETAF(JLEV)**NPCLO1*
     &     (1.-ZVETAF(JLEV))**NPCLO2*
     &     (1.+SQRT(HUTIL)*(ZVETAF(JLEV)-0.5)),ZEPS1)

        ENDDO

        DO JLEV=KTDIA,KLEV
          DO JLON=KIDIA,KFDIA

!           IV. 1 - STRATIFORM PART
!                   ---------------

            ZQSS5=QSSUSS*AMAX1(0.,PQ5(JLON,JLEV)
     &           -ZHUC(JLEV)*ZQSAT5(JLON,JLEV))
            IF((PQ5(JLON,JLEV)-ZHUC(JLEV)*ZQSAT5(JLON,JLEV)).GT.0.)THEN
              ZQSS=QSSUSS*(PQ(JLON,JLEV)-ZHUC(JLEV)*ZQSAT(JLON,JLEV))
            ELSE
              ZQSS=0.
            ENDIF      

            ZQSS=EXP(-ZQSS5/QSUSX)*ZQSS
            ZQSS5=QSUSX*(1.-EXP(-ZQSS5/QSUSX))

            ZNEBS5=MAX(ZEPSNEB,MIN(1.-ZEPSNEB,QSNEBS
     &           *SQRT(MAX(0.,ZQSS5/ZQSAT5(JLON,JLEV)))))
            IF ((ZQSS5/ZQSAT5(JLON,JLEV)).GT.0.) THEN
              ZZNS15=SQRT(ZQSS5/ZQSAT5(JLON,JLEV))
              ZZNS1=SQRT(ZQSAT5(JLON,JLEV)/ZQSS5)
     &             *(ZQSS/ZQSAT5(JLON,JLEV)
     &             -(ZQSS5/ZQSAT5(JLON,JLEV)**2)*ZQSAT(JLON,JLEV))       
            ELSE
              ZZNS15=0.
              ZZNS1=0.
            ENDIF
            IF ((QSNEBS*ZZNS15).LT.(1.-ZEPSNEB)) THEN
              ZZNS25=QSNEBS*ZZNS15
              ZZNS2=QSNEBS*ZZNS1 
            ELSE
              ZZNS25=1.-ZEPSNEB
              ZZNS2=0.
            ENDIF
            IF (ZZNS25.GT.ZEPSNEB) THEN
              ZNEBS=ZZNS2
            ELSE
              ZNEBS=0.
            ENDIF                

!           IV. 2 - CONVECTIVE PART
!                   ---------------

            ZQSC5=AMAX1(0.,PFPLC5(JLON,JLEV)-PFPLC5(JLON,JLEV-1))
     &           *PRDELP5(JLON,JLEV)*RG*QSSUSC*TSPHY
            IF ((PFPLC5(JLON,JLEV)-PFPLC5(JLON,JLEV-1)).GT.0.) THEN
              ZQSC=RG*QSSUSC*TSPHY
     &          *(PFPLC5(JLON,JLEV)-PFPLC5(JLON,JLEV-1))
     &          *PRDELP(JLON,JLEV)
     &          +RG*QSSUSC*TSPHY*PRDELP5(JLON,JLEV)*PFPLC(JLON,JLEV)
     &          -RG*QSSUSC*TSPHY*PRDELP5(JLON,JLEV)*PFPLC(JLON,JLEV-1)
            ELSE
              ZQSC=0.
            ENDIF

            ZQSC=EXP(-ZQSC5/QSUSX)*ZQSC
            ZQSC5=QSUSX*(1.-EXP(-ZQSC5/QSUSX))

            ZNEBC5=MAX(ZEPSNEB,MIN(1.-ZEPSNEB,QSNEBC*ZQSC5))
            IF ((QSNEBC*ZQSC5).LT.(1.-ZEPSNEB)) THEN
              ZZNC5=QSNEBC*ZQSC5
              ZZNC=QSNEBC*ZQSC
            ELSE
              ZZNC5=1.-ZEPSNEB
              ZZNC=0.
            ENDIF                   
            IF (ZZNC5.GT.ZEPSNEB) THEN
              ZNEBC=ZZNC
            ELSE
              ZNEBC=0.
            ENDIF      

!           IV. 3 - TOTAL
!                   -----

            ZNEB5(JLON,JLEV)=ZNEBS5+(1.-ZNEBS5)*ZNEBC5
            IF (LSMOOTHA) THEN
              ZNEB(JLON,JLEV)=0.
            ELSE   
              ZNEB(JLON,JLEV)=ZNEBS+(1.-ZNEBS5)*ZNEBC
     &                       -ZNEBC5*ZNEBS
            ENDIF
          ENDDO
        ENDDO
      ELSE
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA,KLEV
            ZNEB5(JLON,JLEV)=0.
            ZNEB(JLON,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*
!    -------------------------------------------------------------------
!     V - COMPUTATION OF THERMAL RADIATION

!*
!    -------------------------------------------------------------------
!    V. 0 - RE-ORDERING THE COEFFICIENTS OF CURTIS MATRIX FROM THE ARRAY
!           OF TYPE (KLON,(KLEV+1)*(KLEV+1)) TO THE ARRAY OF TYPE
!           (KLON,0:KLEV,0:KLEV)

      DO JLON=KIDIA,KFDIA
        DO JJ=1,KLEV+1
          DO JK=1,KLEV+1
            ZPAC(JLON,JJ-1,JK-1)=PAC(JLON,JK+(KLEV+1)*(JJ-1))
          ENDDO
        ENDDO
      ENDDO

!*
!    -------------------------------------------------------------------
!    V. 1 - COMPUTATION OF EQUIVALENT CLOUDINESS FOR THERMAL
!           RADIATION

! - TEMPORARY(S) 3D (0:KLEV,0:KLEV)

!   ZNEBEQ    : EQUIVALENT CLOUDINESS FOR THERMAL RADIATION

! The same but for trajectory
! ---------------------------
!   ZNEBEQ5   : EQUIVALENT CLOUDINESS FOR THERMAL RADIATION


      IF (LCLOUDS) THEN 
        DO JLON=KIDIA,KFDIA
          ZZNEB5(JLON,KLEV)=0.
          ZZNEB(JLON,KLEV)=0.

          DO JLEV=KTDIA-1,KLEV-1
            ZZNEB5(JLON,JLEV)=ZNEB5(JLON,JLEV+1)*PCOR(JLON,JLEV+1)
            ZZNEB(JLON,JLEV)=ZNEB(JLON,JLEV+1)*PCOR(JLON,JLEV+1)

          ENDDO
        ENDDO

        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA-1,KLEV

            ZSUM15=1.-ZZNEB5(JLON,JLEV)
            ZSUM1=-ZZNEB(JLON,JLEV)

            ZNEBEQ5(JLON,JLEV,JLEV)=ZSUM15
            ZNEBEQ(JLON,JLEV,JLEV)=ZSUM1


            IF (JLEV.LT.KLEV) THEN
              DO JJ=JLEV+1,KLEV
                ZSUM1=(1.-ZZNEB5(JLON,JJ))*ZSUM1-ZSUM15*ZZNEB(JLON,JJ)
                ZSUM15=ZSUM15*(1.-ZZNEB5(JLON,JJ))

                ZNEBEQ5(JLON,JLEV,JJ)=ZSUM15
                ZNEBEQ(JLON,JLEV,JJ)=ZSUM1

              ENDDO
            ENDIF

            ZSUM25=1.-ZZNEB5(JLON,JLEV)
            ZSUM2=-ZZNEB(JLON,JLEV)

            IF (JLEV.GT.(KTDIA-1)) THEN   
              DO JJ=JLEV-1,KTDIA-1,-1
                ZSUM2=(1.-ZZNEB5(JLON,JJ))*ZSUM2-ZSUM25*ZZNEB(JLON,JJ)
                ZSUM25=ZSUM25*(1.-ZZNEB5(JLON,JJ))

                ZNEBEQ5(JLON,JLEV,JJ)=ZSUM25
                ZNEBEQ(JLON,JLEV,JJ)=ZSUM2

              ENDDO
            ENDIF

          ENDDO
        ENDDO
      ELSE
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA-1,KLEV
            ZZNEB5(JLON,JLEV)=0.
            ZZNEB(JLON,JLEV)=0.
            DO JJ=KTDIA-1,KLEV
              ZNEBEQ5(JLON,JLEV,JJ)=1.
              ZNEBEQ(JLON,JLEV,JJ)=0.
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!*
!     -------------------------------------------------------------------
!     V. 2 - COMPUTATION OF COEFFICIENTS OF MATRIX Bc 

! - TEMPORARY(S) 2D (0:KLEV,0:KLEV)

! ZBC    : MATRIX Bc     


      DO JLON=KIDIA,KFDIA

        DO JJ=KTDIA-1,KLEV
          DO JK=KTDIA-1,KLEV
            ZBC(JLON,JJ,JK)=0.
          ENDDO
        ENDDO

        DO JLEV=KTDIA,KLEV
          ZSUM3=0.

          DO JJ=JLEV-1,KTDIA-1,-1
            ZSUM3=ZSUM3+ZPAC(JLON,JLEV,JJ)
            ZBC(JLON,JLEV,JJ)=1.-ZSUM3
          ENDDO
        ENDDO

        DO JLEV=KTDIA-1,KLEV
          ZSUM4=0.

          DO JJ=JLEV,KLEV
            ZSUM4=ZSUM4+ZPAC(JLON,JLEV,JJ)
            ZBC(JLON,JLEV,JJ)=-(1.+ZSUM4)
          ENDDO
        ENDDO

      ENDDO

!*
!     -------------------------------------------------------------------
!     V. 3 - COMPUTATION OF COEFFICIENTS OF MATRIX An AS A FUNCTION
!            OF MATRIX Ac (FOR CLEAR AIR) AND CLOUDINESS

! - TEMPORARY(S) 3D (0:KLEV,0:KLEV)

! ZAN    : COURTIS MATRIX FOR THERMAL RADIATION FOR CLOUDY ATMOSPHERE

! The same but for trajectory
! ---------------------------
! ZAN5   : COURTIS MATRIX FOR SOLAR RADIATION FOR CLOUDY ATMOSPHERE


      DO JLON=KIDIA,KFDIA
        DO JLEV=KTDIA-1,KLEV
          DO JK=KTDIA-1,KLEV

            ZAN5(JLON,JLEV,JK)=ZNEBEQ5(JLON,JLEV,JK)*(ZPAC(JLON,JLEV,JK)
     &       +ZZNEB5(JLON,JK)*ZBC(JLON,JLEV,JK))
            ZAN(JLON,JLEV,JK)=(ZPAC(JLON,JLEV,JK)+ZZNEB5(JLON,JK)
     &       *ZBC(JLON,JLEV,JK))*ZNEBEQ(JLON,JLEV,JK)
     &       +ZBC(JLON,JLEV,JK)*ZNEBEQ5(JLON,JLEV,JK)
     &       *ZZNEB(JLON,JK)
          ENDDO
        ENDDO
      ENDDO

!*
!     ------------------------------------------------------------------
!     V. 4 - COMPUTATION OF THE BLACK-BODY FLUXES AT THE TOP OF LAYERS
!     (ASSUMED ISOTHERMAL) BLACK-BODY FLUXES ARE IN A (0:KLEV) ARRAY
!     SINCE THE SOIL IS CONSIDERED TO BE A LAYER OF INFINITE
!     OPTICAL DEPTH.

! - TEMPORARY(S) 2D (0:KLEV) .

! ZZBB      : BLACK-BODY FLUX AT THE TOP OF THE LAYERS.

! The same but for trajectory
! ---------------------------
! ZZBB5     : BLACK-BODY FLUX AT THE TOP OF THE LAYERS.



!     BLACK-BODY FLUX.

      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA
          ZZBB5(JLON,JLEV-1)=RSIGMA*(PT5(JLON,JLEV)*PT5(JLON,JLEV))
     &     *(PT5(JLON,JLEV)*PT5(JLON,JLEV))
          ZZBB(JLON,JLEV-1)=RSIGMA*4.*(PT5(JLON,JLEV)*PT5(JLON,JLEV))
     &     *PT5(JLON,JLEV)*PT(JLON,JLEV)
        ENDDO
      ENDDO
      DO JLON=KIDIA,KFDIA
        ZZBB5(JLON,KLEV)=RSIGMA*(PTS(JLON)*PTS(JLON))
     &   *(PTS(JLON)*PTS(JLON))
        ZZBB(JLON,KLEV)=0.
      ENDDO

!*
!     ------------------------------------------------------------------
!     V.5    COMPUTATION OF THE FINAL LONG-WAVE RADIATIVE FLUXES.



      DO JLON=KIDIA,KFDIA
        DO JLEV=KTDIA-1,KLEV

          ZZSUM5=0.
          ZZSUM=0.
          DO JJ=KTDIA-1,KLEV
            ZZSUM5=ZZSUM5+ZAN5(JLON,JLEV,JJ)*ZZBB5(JLON,JJ)
            ZZSUM=ZZSUM+ZAN5(JLON,JLEV,JJ)*ZZBB(JLON,JJ)
     &       +ZZBB5(JLON,JJ)*ZAN(JLON,JLEV,JJ)  
          ENDDO

          PFRTH5(JLON,JLEV)=ZZSUM5 
          PFRTH(JLON,JLEV)=ZZSUM
        ENDDO
      ENDDO


!*
!     ------------------------------------------------------------------

!     VI - COMPUTATION OF THE SOLAR ANGLE DEPENDENT ARRAYS AND OF THE
!     EFFECTIVE SURFACE ALBEDO.



!     INVERSE OF THE COSINE OF THE ZENITH ANGLE AND UPSCATTERED
!     FRACTIONS.

! - TEMPORARY(S) 1D .

! ZMU0I     : INVERSE OF THE MODIFIED COSINE OF THE ZENITH ANGLE.
! ZALP      : ALBEDO OF THE SURFACE FOR PARALLEL FLUX


      DO JN=1,IAUCR
        DO JLON=KIIDIA(JN),KIFDIA(JN)
          ZMU0I(JLON)=2.*ZDM0I(JLON)
          ZMU0(JLON)=1./ZMU0I(JLON)

          ZALP(JLON)=(1.+0.5*(PMU0(JLON)*(1./PALB(JLON)-1.)))
     &     /(1.+(PMU0(JLON)*(1./PALB(JLON)-1.)))**2
        ENDDO
      ENDDO

!*
!     ------------------------------------------------------------------
!     VII - SOLAR FLUXES' CALCULATION.


!*
!     -------------------------------------------------------------------
!     VII. 1 - COMPUTATION OF EQUIVALENT CLOUDINESS FOR SOLAR
!              RADIATION

! - TEMPORARY(S) 2D (1:KLEV)

! ZNBST    : THE EQUIVALENT CLOUDINESS OF THE LAYERS 1,...,JK
! ZNBSB    : THE EQUIVALENT CLOUDINESS OF THE LAYERS JK,...,NK

! The same but for trajectory
! ---------------------------
! ZNBST5   : THE EQUIVALENT CLOUDINESS OF THE LAYERS 1,...,JK
! ZNBSB5   : THE EQUIVALENT CLOUDINESS OF THE LAYERS JK,...,NK

      IF (LCLOUDS) THEN
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA,KLEV
            ZBX15=1.-ZNEB5(JLON,KTDIA)
            ZBX1=-ZNEB(JLON,KTDIA)

            ZBX25=ZNEB5(JLON,KTDIA)*PDELP5(JLON,KTDIA)
            ZBX2=ZNEB5(JLON,KTDIA)*PDELP(JLON,KTDIA)
     &       +PDELP5(JLON,KTDIA)*ZNEB(JLON,KTDIA) 

            ZBX35=PDELP5(JLON,KTDIA)
            ZBX3=PDELP(JLON,KTDIA)

            IF (JLEV.GT.KTDIA) THEN
              DO JJ=KTDIA+1,JLEV                  
                ZBX1=(1.-ZNEB5(JLON,JJ))*ZBX1-ZBX15*ZNEB(JLON,JJ)
                ZBX15=ZBX15*(1.-ZNEB5(JLON,JJ))

                ZBX25=ZBX25+ZNEB5(JLON,JJ)*PDELP5(JLON,JJ)
                ZBX2=ZBX2+ZNEB5(JLON,JJ)*PDELP(JLON,JJ)
     &           +PDELP5(JLON,JJ)*ZNEB(JLON,JJ)

                ZBX35=ZBX35+PDELP5(JLON,JJ)
                ZBX3=ZBX3+PDELP(JLON,JJ)
              ENDDO
            ENDIF

            ZNBST5(JLON,JLEV)=ZALPHA*(1.-ZBX15)+(1.-ZALPHA)*ZBX25/ZBX35
            ZNBST(JLON,JLEV)=-ZALPHA*ZBX1+((1.-ZALPHA)/ZBX35)*ZBX2
     &       -((1.-ZALPHA)*ZBX25/ZBX35**2)*ZBX3
          ENDDO

          DO JLEV=KTDIA,KLEV-1
            ZBX15=1.-ZNEB5(JLON,JLEV+1)
            ZBX1=-ZNEB(JLON,JLEV+1)

            ZBX25=ZNEB5(JLON,JLEV+1)*PDELP5(JLON,JLEV+1)
            ZBX2=ZNEB5(JLON,JLEV+1)*PDELP(JLON,JLEV+1)
     &       +PDELP5(JLON,JLEV+1)*ZNEB(JLON,JLEV+1) 

            ZBX35=PDELP5(JLON,JLEV+1)
            ZBX3=PDELP(JLON,JLEV+1)     

            IF (JLEV.LT.(KLEV-1)) THEN
              DO JJ=JLEV+2,KLEV                  
                ZBX1=(1.-ZNEB5(JLON,JJ))*ZBX1-ZBX15*ZNEB(JLON,JJ)
                ZBX15=ZBX15*(1.-ZNEB5(JLON,JJ))

                ZBX25=ZBX25+ZNEB5(JLON,JJ)*PDELP5(JLON,JJ)
                ZBX2=ZBX2+ZNEB5(JLON,JJ)*PDELP(JLON,JJ)
     &           +PDELP5(JLON,JJ)*ZNEB(JLON,JJ)

                ZBX35=ZBX35+PDELP5(JLON,JJ)
                ZBX3=ZBX3+PDELP(JLON,JJ)
              ENDDO
            ENDIF
            ZNBSB5(JLON,JLEV)=ZALPHA*(1.-ZBX15)+(1.-ZALPHA)*ZBX25/ZBX35
            ZNBSB(JLON,JLEV)=-ZALPHA*ZBX1+((1.-ZALPHA)/ZBX35)*ZBX2
     &       -((1.-ZALPHA)*ZBX25/ZBX35**2)*ZBX3
          ENDDO

          ZNBSB5(JLON,KLEV)=ZNEB5(JLON,KLEV)
          ZNBSB(JLON,KLEV)=ZNEB(JLON,KLEV)
        ENDDO
      ELSE
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA,KLEV
            ZNBST5(JLON,JLEV)=0.
            ZNBST(JLON,JLEV)=0.

            ZNBSB5(JLON,JLEV)=0.
            ZNBSB(JLON,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*
!     --------------------------------------------------------------------
!     VII. 2 - COMPUTATION OF EQUIVALENT COEFFICIENTS a1c,...,a6c (FOR
!              CLEAR AIR) AND a1n,...,a6n (FOR CLOUD ~ LIQUID WATER) AS
!              A FUNCTION OF CLOUDINESS 

! - TEMPORARY(S) 2D (1:KLEV)
!                                            ---
! ZAB3     : PARALLEL/DIFFUSE REFLECTIVITY.     | equivalent coefficients 
! ZAB4     : DIFFUSE TRANSMISSIVITY.            | from bottom
! ZAB6     : DIFFUSE REFLECTIVITY.           ---  to given level 

! ZAT1     : PARALLEL TRANSMISSIVITY.        ---  equivalent
! ZAT2     : PARALLEL/DIFFUSE TRANSMISSIVITY.   | coefficients
! ZAT3     : PARALLEL/DIFFUSE REFLECTIVITY.     | from top
! ZAT4     : DIFFUSE TRANSMISSIVITY.            | to given
! ZAT5     : DIFFUSE REFLECTIVITY.           ---  level

! The same but for trajectory
! ---------------------------
! ZAB35    : PARALLEL/DIFFUSE REFLECTIVITY.     | equivalent coefficients 
! ZAB45    : DIFFUSE TRANSMISSIVITY.            | from bottom
! ZAB65    : DIFFUSE REFLECTIVITY.           ---  to given level 

! ZAT15    : PARALLEL TRANSMISSIVITY.        ---  equivalent
! ZAT25    : PARALLEL/DIFFUSE TRANSMISSIVITY.   | coefficients
! ZAT35    : PARALLEL/DIFFUSE REFLECTIVITY.     | from top
! ZAT45    : DIFFUSE TRANSMISSIVITY.            | to given
! ZAT55    : DIFFUSE REFLECTIVITY.           ---  level


      DO JLON=KIDIA,KFDIA
        DO JLEV=KTDIA,KLEV

          ZAB35(JLON,JLEV)=(1.-ZNBSB5(JLON,JLEV))*PRAB3C(JLON,JLEV)
     &     +ZNBSB5(JLON,JLEV)*PRAB3N(JLON,JLEV)
          ZAB3(JLON,JLEV)=(PRAB3N(JLON,JLEV)-PRAB3C(JLON,JLEV))
     &     *ZNBSB(JLON,JLEV)

          ZAB45(JLON,JLEV)=(1.-ZNBSB5(JLON,JLEV))*PRAB4C(JLON,JLEV)
     &     +ZNBSB5(JLON,JLEV)*PRAB4N(JLON,JLEV)
          ZAB4(JLON,JLEV)=(PRAB4N(JLON,JLEV)-PRAB4C(JLON,JLEV))
     &     *ZNBSB(JLON,JLEV)

          ZAB65(JLON,JLEV)=(1.-ZNBSB5(JLON,JLEV))*PRAB6C(JLON,JLEV)
     &     +ZNBSB5(JLON,JLEV)*PRAB6N(JLON,JLEV)
          ZAB6(JLON,JLEV)=(PRAB6N(JLON,JLEV)-PRAB6C(JLON,JLEV))
     &     *ZNBSB(JLON,JLEV)

          ZAT15(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT1C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT1N(JLON,JLEV)
          ZAT1(JLON,JLEV)=(PRAT1N(JLON,JLEV)-PRAT1C(JLON,JLEV))
     &     *ZNBST(JLON,JLEV)

          ZAT25(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT2C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT2N(JLON,JLEV)
          ZAT2(JLON,JLEV)=(PRAT2N(JLON,JLEV)-PRAT2C(JLON,JLEV))
     &     *ZNBST(JLON,JLEV)

          ZAT35(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT3C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT3N(JLON,JLEV)
          ZAT3(JLON,JLEV)=(PRAT3N(JLON,JLEV)-PRAT3C(JLON,JLEV))
     &     *ZNBST(JLON,JLEV)

          ZAT45(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT4C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT4N(JLON,JLEV)
          ZAT4(JLON,JLEV)=(PRAT4N(JLON,JLEV)-PRAT4C(JLON,JLEV))
     &     *ZNBST(JLON,JLEV)

          ZAT55(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT5C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT5N(JLON,JLEV)
          ZAT5(JLON,JLEV)=(PRAT5N(JLON,JLEV)-PRAT5C(JLON,JLEV))
     &     *ZNBST(JLON,JLEV)
        ENDDO
      ENDDO


!*
!    --------------------------------------------------------------------
!     VII. 3 - TOP OF THE ATMOSPHERE.


! - TEMPORARY(S) 2D (0:KLEV)

! ZFLS     : DIRECT SOLAR FLUX
! ZFLF     : DIFFUSE DOWNWARD FLUX
! ZFLM     : DIFFUSE UPWARD FLUX

! The same but for trajectory
! ---------------------------
! ZFLS5    : DIRECT SOLAR FLUX
! ZFLF5    : DIFFUSE DOWNWARD FLUX
! ZFLM5    : DIFFUSE UPWARD FLUX

      DO JN=1,IAUCR
        DO JLON=KIIDIA(JN),KIFDIA(JN)
          ZFLS5(JLON,KTDIA-1)=RII0*PMU0(JLON)
          ZFLS(JLON,KTDIA-1)=0.

          ZFLF5(JLON,KTDIA-1)=0.
          ZFLF(JLON,KTDIA-1)=0.

        ENDDO
      ENDDO

!     -------------------------------------------------------------------
!     VII.4   SURFACE TREATMENT AND DIFFUSE UPWARD FLUX AT THE TOP
!             OF ATMOSPHERE 


      DO JN=1,IAUCR
        DO JLON=KIIDIA(JN),KIFDIA(JN)
          ZFLS5(JLON,KLEV)=ZAT15(JLON,KLEV)*ZFLS5(JLON,KTDIA-1)
          ZFLS(JLON,KLEV)=ZAT15(JLON,KLEV)*ZFLS(JLON,KTDIA-1)
     &     +ZFLS5(JLON,KTDIA-1)*ZAT1(JLON,KLEV)

          ZFLF5(JLON,KLEV)=(ZAT25(JLON,KLEV)
     &     +ZAT55(JLON,KLEV)*ZAT15(JLON,KLEV)*PALB(JLON))
     &     *ZFLS5(JLON,KTDIA-1)
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON))
          ZFLF(JLON,KLEV)=((ZAT25(JLON,KLEV)
     &     +ZAT55(JLON,KLEV)*ZAT15(JLON,KLEV)*PALB(JLON))
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON)))
     &     *ZFLS(JLON,KTDIA-1)
     &     +(ZFLS5(JLON,KTDIA-1)
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON)))*ZAT2(JLON,KLEV)
     &     +(PALB(JLON)*ZAT55(JLON,KLEV)*ZFLS5(JLON,KTDIA-1)
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON)))*ZAT1(JLON,KLEV)
     &     +((PALB(JLON)*ZFLS5(JLON,KTDIA-1)*ZAT15(JLON,KLEV)
     &     +ZALP(JLON)*ZFLS5(JLON,KTDIA-1)*ZAT25(JLON,KLEV))
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON))**2)
     &     *ZAT5(JLON,KLEV)

          ZFLM5(JLON,KLEV)=PALB(JLON)*ZFLS5(JLON,KLEV)
     &     +ZALP(JLON)*ZFLF5(JLON,KLEV)
          ZFLM(JLON,KLEV)=PALB(JLON)*ZFLS(JLON,KLEV)
     &     +ZALP(JLON)*ZFLF(JLON,KLEV) 

          ZFLM5(JLON,KTDIA-1)=ZAT35(JLON,KLEV)*ZFLS5(JLON,KTDIA-1)
     &     +ZAT45(JLON,KLEV)*ZFLM5(JLON,KLEV)
          ZFLM(JLON,KTDIA-1)=ZAT35(JLON,KLEV)*ZFLS(JLON,KTDIA-1)
     &     +ZFLS5(JLON,KTDIA-1)*ZAT3(JLON,KLEV)
     &     +ZAT45(JLON,KLEV)*ZFLM(JLON,KLEV)
     &     +ZFLM5(JLON,KLEV)*ZAT4(JLON,KLEV)
        ENDDO
      ENDDO

!*
!     --------------------------------------------------------------------
!     VII.5   LOOP OVER THE LAYERS


      DO JLEV=KTDIA,KLEV-1
        DO JN=1,IAUCR
          DO JLON=KIIDIA(JN),KIFDIA(JN)

            ZFLS5(JLON,JLEV)=ZAT15(JLON,JLEV)*ZFLS5(JLON,KTDIA-1)
            ZFLS(JLON,JLEV)=ZAT15(JLON,JLEV)*ZFLS(JLON,KTDIA-1)
     &       +ZFLS5(JLON,KTDIA-1)*ZAT1(JLON,JLEV)

            ZFLM5(JLON,JLEV)=((ZAB35(JLON,JLEV)*ZAT15(JLON,JLEV)
     &       +ZAB65(JLON,JLEV)*ZAT25(JLON,JLEV))
     &       *ZFLS5(JLON,KTDIA-1)
     &       +ZAB45(JLON,JLEV)*ZFLM5(JLON,KLEV))
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV)) 
            ZFLM(JLON,JLEV)=((ZAB35(JLON,JLEV)*ZAT15(JLON,JLEV)
     &       +ZAB65(JLON,JLEV)*ZAT25(JLON,JLEV))
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV)))
     &       *ZFLS(JLON,KTDIA-1)
     &       +(ZFLS5(JLON,KTDIA-1)*ZAB35(JLON,JLEV)
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV)))
     &       *ZAT1(JLON,JLEV)
     &       +(ZFLS5(JLON,KTDIA-1)*ZAT15(JLON,JLEV)
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV)))
     &       *ZAB3(JLON,JLEV)
     &       +(ZFLS5(JLON,KTDIA-1)*ZAB65(JLON,JLEV)
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV)))
     &       *ZAT2(JLON,JLEV)
     &       +(ZAB45(JLON,JLEV)/(1.-ZAB65(JLON,JLEV)
     &       *ZAT55(JLON,JLEV)))*ZFLM(JLON,KLEV)
     &       +(ZFLM5(JLON,KLEV)/(1.-ZAB65(JLON,JLEV)
     &       *ZAT55(JLON,JLEV)))*ZAB4(JLON,JLEV)
     &       +(((ZAB35(JLON,JLEV)*ZAT15(JLON,JLEV)
     &       +ZAB65(JLON,JLEV)*ZAT25(JLON,JLEV))
     &       *ZFLS5(JLON,KTDIA-1)
     &       +ZAB45(JLON,JLEV)*ZFLM5(JLON,KLEV))
     &       *ZAB65(JLON,JLEV)/(1.-ZAB65(JLON,JLEV)
     &       *ZAT55(JLON,JLEV))**2)*ZAT5(JLON,JLEV)
     &       +((ZFLS5(JLON,KTDIA-1)*ZAT25(JLON,JLEV)
     &       +ZAB35(JLON,JLEV)*ZAT15(JLON,JLEV)
     &       *ZFLS5(JLON,KTDIA-1)*ZAT55(JLON,JLEV)
     &       +ZAB45(JLON,JLEV)*ZFLM5(JLON,KLEV)
     &       *ZAT55(JLON,JLEV))/(1.-ZAB65(JLON,JLEV)
     &       *ZAT55(JLON,JLEV))**2)*ZAB6(JLON,JLEV) 

            ZFLF5(JLON,JLEV)=ZAT25(JLON,JLEV)*ZFLS5(JLON,KTDIA-1)
     &       +ZAT55(JLON,JLEV)*ZFLM5(JLON,JLEV)
            ZFLF(JLON,JLEV)=ZAT25(JLON,JLEV)*ZFLS(JLON,KTDIA-1)
     &       +ZFLS5(JLON,KTDIA-1)*ZAT2(JLON,JLEV)
     &       +ZAT55(JLON,JLEV)*ZFLM(JLON,JLEV)
     &       +ZFLM5(JLON,JLEV)*ZAT5(JLON,JLEV)

          ENDDO
        ENDDO
      ENDDO

!*
!     --------------------------------------------------------------------
!     VII.6   FINAL COMPUTATIONS OF SHORTWAVE RADIATIVE FLUX.


      DO JLEV=KTDIA-1,KLEV
        DO JN=1,IAUCR
          DO JLON=KIIDIA(JN),KIFDIA(JN)
            PFRSO5(JLON,JLEV)=ZFLS5(JLON,JLEV)+ZFLF5(JLON,JLEV)
     &       -ZFLM5(JLON,JLEV)
            PFRSO(JLON,JLEV)=ZFLS(JLON,JLEV)+ZFLF(JLON,JLEV)-ZFLM(JLON,
     &       JLEV)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ACRADSTL
