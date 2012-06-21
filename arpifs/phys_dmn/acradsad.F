      SUBROUTINE ACRADSAD ( KIDIA,KFDIA,KLON,KTDIA,KLEV,KJN,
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

!**** *ACRADSAD * - ADJOINT OF COMPUTATION OF RADIATIVE FLUXES.

!     Subject.
!     --------
!     Adjoint of:
!     - ROUTINE FOR CALCULATION OF RADIATIVE FLUXES:
!         THERMAL RADIATION
!         SOLAR RADIATION 

!**   Interface.
!     ----------
!        *CALL* *ACRADSAD*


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

      REAL ZSUM15(KLON,0:KLEV,0:KLEV),ZSUM25(KLON,0:KLEV,0:KLEV)
      REAL ZEW15(KLON,KLEV),ZESP15(KLON,KLEV)
     &    ,ZBX25(KLON,KLEV),ZBX35(KLON,KLEV),ZBXB25(KLON,KLEV)
     &    ,ZBXB35(KLON,KLEV)
     &    ,ZBX15(KLON,KLEV,KLEV),ZBXB15(KLON,KLEV,KLEV)
     &    ,ZQSS5(KLON,KLEV),ZQSS15(KLON,KLEV),ZNEBS5(KLON,KLEV)
     &    ,ZZNS15(KLON,KLEV),ZZNS25(KLON,KLEV),ZQSC5(KLON,KLEV)
     &    ,ZQSC15(KLON,KLEV),ZNEBC5(KLON,KLEV),ZZNC5(KLON,KLEV)
      REAL ZVETAF(KLEV),ZVETAH(0:KLEV)

      INTEGER KIFDIA(KJN),KIIDIA(KJN)


#include "fcttrm.h"
#include "fcttrmad.h"

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF(CDLOCK.NE.'RADSAD ') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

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
!     0.1.2 - Computation of specific heat at constant pressure for air
!             Cp and at the surface Cps
!             Computation of gass constant for air and specific humidity
!             of saturation

! - TEMPORARY 1D.

! ZCPS     : VALUE OF Cp AT THE SURFACE

! For trajectory
! ---------------
! - TEMPORARY 2D.

! ZCP5     : VALUE OF ATMOSPHERIC Cp
! ZR5      : GASS CONSTANT FOR AIR
! ZQSAT5   : SPECIFIC HUMIDITY OF SATURATION



      IF (LCLOUDS) THEN
        DO JLON=KIDIA,KFDIA
          ZCPS(JLON)=RCPD+ZCPVMD*PQS(JLON)

          DO JLEV=KTDIA,KLEV

!        Snow option dependent computations.

            IF (LNEIGE) THEN
              ZDELTA=MAX(0.,SIGN(1.,RTT-PT5(JLON,JLEV)))
            ELSE
              ZDELTA=0.
            ENDIF

!        Computation of Qsat(PT)

            ZEW15(JLON,JLEV)=FOEW(PT5(JLON,JLEV),ZDELTA)
            ZESP15(JLON,JLEV)=ZEW15(JLON,JLEV)/PAPRSF5(JLON,JLEV)
            ZQSAT5(JLON,JLEV)= FOQS (ZESP15(JLON,JLEV))

            ZCP5(JLON,JLEV)=RCPD*(1.-PQ5(JLON,JLEV))+RCPV*PQ5(JLON,JLEV)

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
!     0.4 - Computation of the cloudiness of each layer 

! - TEMPORARY 1D (KLEV)

! ZHUC       : CRITICAL MOISTURE FOR EACH LEVEL FOR ZNEB CALCULATION 

! For trajectory
! ---------------
! - TEMPORARY 2D

! ZNEB5      : FRACTIONAL CLOUDINESS FOR RADIATION.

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

!           0.4.1 - Stratiform part. 
!                   ----------------

            ZQSS15(JLON,JLEV)=QSSUSS*AMAX1(0.,PQ5(JLON,JLEV)
     &                       -ZHUC(JLEV)*ZQSAT5(JLON,JLEV))
            ZQSS5(JLON,JLEV)=QSUSX
     &                      *(1.-EXP(-ZQSS15(JLON,JLEV)/QSUSX))
            ZNEBS5(JLON,JLEV)=MAX(ZEPSNEB,MIN(1.-ZEPSNEB,QSNEBS
     &                       *SQRT(MAX(0.,ZQSS5(JLON,JLEV)
     &                       /ZQSAT5(JLON,JLEV)))))
            IF ((ZQSS5(JLON,JLEV)/ZQSAT5(JLON,JLEV)).GT.0.) THEN
              ZZNS15(JLON,JLEV)=SQRT(ZQSS5(JLON,JLEV)
     &                         /ZQSAT5(JLON,JLEV))
            ELSE
              ZZNS15(JLON,JLEV)=0.
            ENDIF
            IF ((QSNEBS*ZZNS15(JLON,JLEV)).LT.(1.-ZEPSNEB)) THEN
              ZZNS25(JLON,JLEV)=QSNEBS*ZZNS15(JLON,JLEV) 
            ELSE
              ZZNS25(JLON,JLEV)=1.-ZEPSNEB
            ENDIF

!           0.4.2 - Convective part. 
!                   ----------------

            ZQSC15(JLON,JLEV)=AMAX1(0.,PFPLC5(JLON,JLEV)
     &                       -PFPLC5(JLON,JLEV-1))
     &                       *PRDELP5(JLON,JLEV)*RG*QSSUSC*TSPHY      
            ZQSC5(JLON,JLEV)=QSUSX*(1.-EXP(-ZQSC15(JLON,JLEV)/QSUSX))
            ZNEBC5(JLON,JLEV)=MAX(ZEPSNEB,MIN(1.-ZEPSNEB
     &                      ,QSNEBC*ZQSC5(JLON,JLEV)))
            IF ((QSNEBC*ZQSC5(JLON,JLEV)).LT.(1.-ZEPSNEB)) THEN
              ZZNC5(JLON,JLEV)=QSNEBC*ZQSC5(JLON,JLEV)
            ELSE
              ZZNC5(JLON,JLEV)=1.-ZEPSNEB
            ENDIF

!           0.4.3 - Total. 
!                   ------

            ZNEB5(JLON,JLEV)=ZNEBS5(JLON,JLEV)
     &                      +(1.-ZNEBS5(JLON,JLEV))*ZNEBC5(JLON,JLEV)
          ENDDO
        ENDDO  
      ELSE
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA,KLEV
            ZNEB5(JLON,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*
!    -------------------------------------------------------------------
!     0. 5 - Computation of thermal radiation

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
!    0.5.1 - Computation of equivalent cloudiness for thermal
!            radiation

! For trajectory
! ----------------  
! - TEMPORARY(S) 3D (0:KLEV,0:KLEV)

!   ZNEBEQ5    : EQUIVALENT CLOUDINESS FOR THERMAL RADIATION


      IF (LCLOUDS) THEN 
        DO JLON=KIDIA,KFDIA
          ZZNEB5(JLON,KLEV)=0.

          DO JLEV=KTDIA-1,KLEV-1
            ZZNEB5(JLON,JLEV)=ZNEB5(JLON,JLEV+1)*PCOR(JLON,JLEV+1)

          ENDDO
        ENDDO

        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA-1,KLEV

            ZSUM15(JLON,JLEV,JLEV)=1.-ZZNEB5(JLON,JLEV)
            ZNEBEQ5(JLON,JLEV,JLEV)=ZSUM15(JLON,JLEV,JLEV)

!        [Due to some mystery the adjoint of radiation is not correct
!        without this IF block with WRITE(0,*)]

            IF (ZNEBEQ5(JLON,JLEV,JLEV).GT.100.) THEN
              WRITE(0,*) 'WARNING1:Do not remove this non-logical IF'
            ENDIF

            IF (JLEV.LT.KLEV) THEN
              DO JJ=JLEV+1,KLEV
                ZSUM15(JLON,JLEV,JJ)=ZSUM15(JLON,JLEV,JJ-1)
     &           *(1.-ZZNEB5(JLON,JJ))
                ZNEBEQ5(JLON,JLEV,JJ)=ZSUM15(JLON,JLEV,JJ)

              ENDDO
            ENDIF

            ZSUM25(JLON,JLEV,JLEV)=1.-ZZNEB5(JLON,JLEV)

            IF (JLEV.GT.(KTDIA-1)) THEN   
              DO JJ=JLEV-1,KTDIA-1,-1
                ZSUM25(JLON,JLEV,JJ)=ZSUM25(JLON,JLEV,JJ+1)
     &           *(1.-ZZNEB5(JLON,JJ))
                ZNEBEQ5(JLON,JLEV,JJ)=ZSUM25(JLON,JLEV,JJ)

              ENDDO
            ENDIF

          ENDDO
        ENDDO
      ELSE
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA-1,KLEV
            ZZNEB5(JLON,JLEV)=0.
            DO JJ=KTDIA-1,KLEV
              ZNEBEQ5(JLON,JLEV,JJ)=1.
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
!     0.5.3 - Computation of coefficients of matrix An as a function
!             of matrix Ac (for clear air) and cloudiness

! For trajectory
! --------------
! ZAN5   : COURTIS MATRIX FOR THERMAL RADIATION FOR CLOUDY ATMOSPHERE


      DO JLON=KIDIA,KFDIA
        DO JLEV=KTDIA-1,KLEV
          DO JK=KTDIA-1,KLEV

            ZAN5(JLON,JLEV,JK)=ZNEBEQ5(JLON,JLEV,JK)*(ZPAC(JLON,JLEV,JK)
     &       +ZZNEB5(JLON,JK)*ZBC(JLON,JLEV,JK))
          ENDDO
        ENDDO
      ENDDO

!*
!     ------------------------------------------------------------------
!     0.5.4  - Computation of the black-body fluxes at the top of layers
!     (assumed isothermal) black-body fluxes are in a (0:KLEV) array
!     since the soil is considered to be a layer of infinite
!     optical depth.

! For trajectory
! --------------
! - TEMPORARY(S) 2D (0:KLEV) .

! ZZBB5     : BLACK-BODY FLUX AT THE TOP OF THE LAYERS.



!     Black-body flux.

      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA
          ZZBB5(JLON,JLEV-1)=RSIGMA*(PT5(JLON,JLEV)*PT5(JLON,JLEV))
     &     *(PT5(JLON,JLEV)*PT5(JLON,JLEV))
        ENDDO
      ENDDO
      DO JLON=KIDIA,KFDIA
        ZZBB5(JLON,KLEV)=RSIGMA*(PTS(JLON)*PTS(JLON))
     &   *(PTS(JLON)*PTS(JLON))
      ENDDO

!*
!     ------------------------------------------------------------------
!     0.5.5   Computation of the final long-wave radiative fluxes.



      DO JLON=KIDIA,KFDIA
        DO JLEV=KTDIA-1,KLEV

          ZZSUM5=0.
          DO JJ=KTDIA-1,KLEV
            ZZSUM5=ZZSUM5+ZAN5(JLON,JLEV,JJ)*ZZBB5(JLON,JJ) 
          ENDDO

          PFRTH5(JLON,JLEV)=ZZSUM5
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
!     0. 7 - Solar fluxes' calculation.


!*
!     -------------------------------------------------------------------
!     0.7.1 - Computation of equivalent cloudiness for solar
!             radiation

! For trajectory
! --------------
! - TEMPORARY(S) 2D (1:KLEV)

! ZNBST5   : THE EQUIVALENT CLOUDINESS OF THE LAYERS 1,...,JK
! ZNBSB5   : THE EQUIVALENT CLOUDINESS OF THE LAYERS JK,...,NK

      IF (LCLOUDS) THEN   
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA,KLEV
            ZBX15(JLON,JLEV,KTDIA)=1.-ZNEB5(JLON,KTDIA)
            ZBX25(JLON,JLEV)=ZNEB5(JLON,KTDIA)*PDELP5(JLON,KTDIA)
            ZBX35(JLON,JLEV)=PDELP5(JLON,KTDIA)

            IF (JLEV.GT.KTDIA) THEN
              DO JJ=KTDIA+1,JLEV                 
                ZBX15(JLON,JLEV,JJ)=ZBX15(JLON,JLEV,JJ-1)
     &           *(1.-ZNEB5(JLON,JJ))
                ZBX25(JLON,JLEV)=ZBX25(JLON,JLEV)
     &           +ZNEB5(JLON,JJ)*PDELP5(JLON,JJ)
                ZBX35(JLON,JLEV)=ZBX35(JLON,JLEV)+PDELP5(JLON,JJ)      
              ENDDO
            ENDIF
            ZNBST5(JLON,JLEV)=ZALPHA*(1.-ZBX15(JLON,JLEV,JLEV))
     &       +(1.-ZALPHA)*ZBX25(JLON,JLEV)
     &       /ZBX35(JLON,JLEV) 
          ENDDO

          DO JLEV=KTDIA,KLEV-1
            ZBXB15(JLON,JLEV,JLEV+1)=1.-ZNEB5(JLON,JLEV+1)
            ZBXB25(JLON,JLEV)=ZNEB5(JLON,JLEV+1)
     &       *PDELP5(JLON,JLEV+1)
            ZBXB35(JLON,JLEV)=PDELP5(JLON,JLEV+1)

!        [Due to some mystery the adjoint of radiation is not correct
!        without this IF block with WRITE(0,*)]

            IF (ZBXB15(JLON,JLEV,JLEV+1).GT.100.) THEN
              WRITE(0,*) 'WARNING2:Do not remove this non-logical IF'
            ENDIF   

            IF (JLEV.LT.(KLEV-1)) THEN
              DO JJ=JLEV+2,KLEV                  
                ZBXB15(JLON,JLEV,JJ)=ZBXB15(JLON,JLEV,JJ-1)
     &           *(1.-ZNEB5(JLON,JJ))
                ZBXB25(JLON,JLEV)=ZBXB25(JLON,JLEV)
     &           +ZNEB5(JLON,JJ)*PDELP5(JLON,JJ)
                ZBXB35(JLON,JLEV)=ZBXB35(JLON,JLEV)
     &           +PDELP5(JLON,JJ)
              ENDDO
            ENDIF
            ZNBSB5(JLON,JLEV)=ZALPHA*(1.-ZBXB15(JLON,JLEV,KLEV))
     &       +(1.-ZALPHA)*ZBXB25(JLON,JLEV)
     &       /ZBXB35(JLON,JLEV)
          ENDDO

          ZNBSB5(JLON,KLEV)=ZNEB5(JLON,KLEV)
        ENDDO
      ELSE
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA,KLEV
            ZNBST5(JLON,JLEV)=0.
            ZNBSB5(JLON,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*
!     --------------------------------------------------------------------
!     0.7.2 - Computation of equivalent coefficients a1c,...,a6c (for
!             clear air) and a1n,...,a6n (for cloud ~ liquid water) as
!             a function of cloudiness 

! For trajectory
! --------------
! - TEMPORARY(S) 2D (1:KLEV)
!                                            ---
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
          ZAB45(JLON,JLEV)=(1.-ZNBSB5(JLON,JLEV))*PRAB4C(JLON,JLEV)
     &     +ZNBSB5(JLON,JLEV)*PRAB4N(JLON,JLEV)
          ZAB65(JLON,JLEV)=(1.-ZNBSB5(JLON,JLEV))*PRAB6C(JLON,JLEV)
     &     +ZNBSB5(JLON,JLEV)*PRAB6N(JLON,JLEV)

          ZAT15(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT1C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT1N(JLON,JLEV)
          ZAT25(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT2C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT2N(JLON,JLEV)
          ZAT35(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT3C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT3N(JLON,JLEV)
          ZAT45(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT4C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT4N(JLON,JLEV)
          ZAT55(JLON,JLEV)=(1.-ZNBST5(JLON,JLEV))*PRAT5C(JLON,JLEV)
     &     +ZNBST5(JLON,JLEV)*PRAT5N(JLON,JLEV)
        ENDDO
      ENDDO

!*
!    --------------------------------------------------------------------
!     0.7.3 - TOP OF THE ATMOSPHERE.


! For trajectory
! --------------
! - TEMPORARY(S) 2D (0:KLEV)

! ZFLS5    : DIRECT SOLAR FLUX
! ZFLF5    : DIFFUSE DOWNWARD FLUX
! ZFLM5    : DIFFUSE UPWARD FLUX

      DO JN=1,IAUCR
        DO JLON=KIIDIA(JN),KIFDIA(JN)
          ZFLS5(JLON,KTDIA-1)=RII0*PMU0(JLON)
          ZFLF5(JLON,KTDIA-1)=0.

        ENDDO
      ENDDO

!     -------------------------------------------------------------------
!     0.7.4   Surface treatment and diffuse upward flux at the top
!             of atmosphere 


      DO JN=1,IAUCR
        DO JLON=KIIDIA(JN),KIFDIA(JN)
          ZFLS5(JLON,KLEV)=ZAT15(JLON,KLEV)*ZFLS5(JLON,KTDIA-1)
          ZFLF5(JLON,KLEV)=(ZAT25(JLON,KLEV)
     &     +ZAT55(JLON,KLEV)*ZAT15(JLON,KLEV)*PALB(JLON))
     &     *ZFLS5(JLON,KTDIA-1)
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON))

          ZFLM5(JLON,KLEV)=PALB(JLON)*ZFLS5(JLON,KLEV)
     &     +ZALP(JLON)*ZFLF5(JLON,KLEV)
          ZFLM5(JLON,KTDIA-1)=ZAT35(JLON,KLEV)*ZFLS5(JLON,KTDIA-1)
     &     +ZAT45(JLON,KLEV)*ZFLM5(JLON,KLEV)
        ENDDO
      ENDDO

!*
!     --------------------------------------------------------------------
!     0.7.5   Loop over the layers


      DO JLEV=KTDIA,KLEV-1
        DO JN=1,IAUCR
          DO JLON=KIIDIA(JN),KIFDIA(JN)

            ZFLS5(JLON,JLEV)=ZAT15(JLON,JLEV)*ZFLS5(JLON,KTDIA-1)

            ZFLM5(JLON,JLEV)=((ZAB35(JLON,JLEV)*ZAT15(JLON,JLEV)
     &       +ZAB65(JLON,JLEV)*ZAT25(JLON,JLEV))
     &       *ZFLS5(JLON,KTDIA-1)
     &       +ZAB45(JLON,JLEV)*ZFLM5(JLON,KLEV))
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV)) 
            ZFLF5(JLON,JLEV)=ZAT25(JLON,JLEV)*ZFLS5(JLON,KTDIA-1)
     &       +ZAT55(JLON,JLEV)*ZFLM5(JLON,JLEV)

          ENDDO
        ENDDO
      ENDDO

!*
!     --------------------------------------------------------------------
!     0.7.6   FINAL COMPUTATIONS OF SHORTWAVE RADIATIVE FLUX.


      DO JLEV=KTDIA-1,KLEV
        DO JN=1,IAUCR
          DO JLON=KIIDIA(JN),KIFDIA(JN)
            PFRSO5(JLON,JLEV)=ZFLS5(JLON,JLEV)+ZFLF5(JLON,JLEV)
     &       -ZFLM5(JLON,JLEV)
          ENDDO
        ENDDO
      ENDDO

!*
!     INITIALIZATION OF THE LOCAL VARIABLES

      DO JLON=KIDIA,KFDIA

        DO JLEV=KTDIA,KLEV
          ZQSAT(JLON,JLEV)=0.
          ZCP(JLON,JLEV)=0.
          ZNEB(JLON,JLEV)=0.
          ZNBST(JLON,JLEV)=0.
          ZNBSB(JLON,JLEV)=0.
          ZAB3(JLON,JLEV)=0.
          ZAB4(JLON,JLEV)=0.
          ZAB6(JLON,JLEV)=0.
          ZAT1(JLON,JLEV)=0.
          ZAT2(JLON,JLEV)=0.
          ZAT3(JLON,JLEV)=0.
          ZAT4(JLON,JLEV)=0.
          ZAT5(JLON,JLEV)=0.
        ENDDO
      ENDDO

      DO JLON=KIDIA,KFDIA
        DO JLEV=KTDIA-1,KLEV
          ZZBB(JLON,JLEV)=0.
          ZFLS(JLON,JLEV)=0.
          ZFLF(JLON,JLEV)=0.
          ZFLM(JLON,JLEV)=0.
          ZZNEB(JLON,JLEV)=0.

          DO JJ=KTDIA-1,KLEV
            ZNEBEQ(JLON,JLEV,JJ)=0.
            ZAN(JLON,JLEV,JJ)=0.
          ENDDO
        ENDDO
      ENDDO

      ZEW1=0.
      ZESP1=0.
      ZQSS=0.
      ZZNS1=0.
      ZZNS2=0.
      ZNEBS=0.
      ZQSC=0.
      ZZNC=0.
      ZNEBC=0.
      ZSUM1=0.
      ZSUM2=0.
      ZZSUM=0.
      ZBX1=0.
      ZBX2=0.
      ZBX3=0.

!*
!     --------------------------------------------------------------------
!     VII.6   FINAL COMPUTATIONS OF SHORTWAVE RADIATIVE FLUX.


      DO JLEV=KTDIA-1,KLEV
        DO JN=1,IAUCR
          DO JLON=KIIDIA(JN),KIFDIA(JN)
            ZFLS(JLON,JLEV)=ZFLS(JLON,JLEV)+PFRSO(JLON,JLEV)
            ZFLF(JLON,JLEV)=ZFLF(JLON,JLEV)+PFRSO(JLON,JLEV)
            ZFLM(JLON,JLEV)=ZFLM(JLON,JLEV)-PFRSO(JLON,JLEV)
            PFRSO(JLON,JLEV)=0.
          ENDDO
        ENDDO
      ENDDO

!     --------------------------------------------------------------------
!     VII.5   LOOP OVER THE LAYERS


      DO JLEV=KLEV-1,KTDIA,-1
        DO JN=1,IAUCR
          DO JLON=KIIDIA(JN),KIFDIA(JN)

            ZFLS(JLON,KTDIA-1)=ZFLS(JLON,KTDIA-1)
     &       +ZAT25(JLON,JLEV)*ZFLF(JLON,JLEV)
            ZAT2(JLON,JLEV)=ZAT2(JLON,JLEV)
     &       +ZFLS5(JLON,KTDIA-1)*ZFLF(JLON,JLEV)
            ZFLM(JLON,JLEV)=ZFLM(JLON,JLEV)+ZAT55(JLON,JLEV)*ZFLF(JLON,
     &       JLEV)
            ZAT5(JLON,JLEV)=ZAT5(JLON,JLEV)+ZFLM5(JLON,JLEV)*ZFLF(JLON,
     &       JLEV)
            ZFLF(JLON,JLEV)=0.

            ZFLS(JLON,KTDIA-1)=ZFLS(JLON,KTDIA-1)
     &       +((ZAB35(JLON,JLEV)*ZAT15(JLON,JLEV)
     &       +ZAB65(JLON,JLEV)*ZAT25(JLON,JLEV))
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV)))
     &       *ZFLM(JLON,JLEV)
            ZAT1(JLON,JLEV)=ZAT1(JLON,JLEV)
     &       +(ZFLS5(JLON,KTDIA-1)*ZAB35(JLON,JLEV)
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV))) 
     &       *ZFLM(JLON,JLEV)
            ZAB3(JLON,JLEV)=ZAB3(JLON,JLEV)
     &       +(ZFLS5(JLON,KTDIA-1)*ZAT15(JLON,JLEV)
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV)))
     &       *ZFLM(JLON,JLEV)
            ZAT2(JLON,JLEV)=ZAT2(JLON,JLEV)
     &       +(ZFLS5(JLON,KTDIA-1)*ZAB65(JLON,JLEV)
     &       /(1.-ZAB65(JLON,JLEV)*ZAT55(JLON,JLEV)))
     &       *ZFLM(JLON,JLEV)
            ZFLM(JLON,KLEV)=ZFLM(JLON,KLEV)
     &       +(ZAB45(JLON,JLEV)/(1.-ZAB65(JLON,JLEV)
     &       *ZAT55(JLON,JLEV)))*ZFLM(JLON,JLEV)
            ZAB4(JLON,JLEV)=ZAB4(JLON,JLEV)
     &       +(ZFLM5(JLON,KLEV)/(1.-ZAB65(JLON,JLEV)
     &       *ZAT55(JLON,JLEV)))*ZFLM(JLON,JLEV)
            ZAT5(JLON,JLEV)=ZAT5(JLON,JLEV)
     &       +(((ZAB35(JLON,JLEV)*ZAT15(JLON,JLEV)
     &       +ZAB65(JLON,JLEV)*ZAT25(JLON,JLEV))
     &       *ZFLS5(JLON,KTDIA-1)
     &       +ZAB45(JLON,JLEV)*ZFLM5(JLON,KLEV))
     &       *ZAB65(JLON,JLEV)/(1.-ZAB65(JLON,JLEV)
     &       *ZAT55(JLON,JLEV))**2)*ZFLM(JLON,JLEV)
            ZAB6(JLON,JLEV)=ZAB6(JLON,JLEV)
     &       +((ZFLS5(JLON,KTDIA-1)*ZAT25(JLON,JLEV)
     &       +ZAB35(JLON,JLEV)*ZAT15(JLON,JLEV)
     &       *ZFLS5(JLON,KTDIA-1)*ZAT55(JLON,JLEV)
     &       +ZAB45(JLON,JLEV)*ZFLM5(JLON,KLEV)
     &       *ZAT55(JLON,JLEV))/(1.-ZAB65(JLON,JLEV)
     &       *ZAT55(JLON,JLEV))**2)*ZFLM(JLON,JLEV)
            ZFLM(JLON,JLEV)=0.

            ZFLS(JLON,KTDIA-1)=ZFLS(JLON,KTDIA-1)
     &       +ZAT15(JLON,JLEV)*ZFLS(JLON,JLEV)
            ZAT1(JLON,JLEV)=ZAT1(JLON,JLEV)
     &       +ZFLS5(JLON,KTDIA-1)*ZFLS(JLON,JLEV)
            ZFLS(JLON,JLEV)=0.

          ENDDO
        ENDDO
      ENDDO

!*
!     -------------------------------------------------------------------
!     VII.4   SURFACE TREATMENT AND DIFFUSE UPWARD FLUX AT THE TOP
!             OF ATMOSPHERE 


      DO JN=1,IAUCR
        DO JLON=KIIDIA(JN),KIFDIA(JN)
          ZFLS(JLON,KTDIA-1)=ZFLS(JLON,KTDIA-1)
     &     +ZAT35(JLON,KLEV)*ZFLM(JLON,KTDIA-1)
          ZAT3(JLON,KLEV)=ZAT3(JLON,KLEV)
     &     +ZFLS5(JLON,KTDIA-1)*ZFLM(JLON,KTDIA-1)
          ZFLM(JLON,KLEV)=ZFLM(JLON,KLEV)
     &     +ZAT45(JLON,KLEV)*ZFLM(JLON,KTDIA-1)
          ZAT4(JLON,KLEV)=ZAT4(JLON,KLEV)
     &     +ZFLM5(JLON,KLEV)*ZFLM(JLON,KTDIA-1)
          ZFLM(JLON,KTDIA-1)=0.

          ZFLS(JLON,KLEV)=ZFLS(JLON,KLEV)+PALB(JLON)*ZFLM(JLON,KLEV)
          ZFLF(JLON,KLEV)=ZFLF(JLON,KLEV)+ZALP(JLON)*ZFLM(JLON,KLEV)
          ZFLM(JLON,KLEV)=0.

          ZFLS(JLON,KTDIA-1)=ZFLS(JLON,KTDIA-1)+((ZAT25(JLON,KLEV)
     &     +ZAT55(JLON,KLEV)*ZAT15(JLON,KLEV)*PALB(JLON))
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON)))
     &     *ZFLF(JLON,KLEV)
          ZAT2(JLON,KLEV)=ZAT2(JLON,KLEV)+(ZFLS5(JLON,KTDIA-1)
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON)))
     &     *ZFLF(JLON,KLEV) 
          ZAT1(JLON,KLEV)=ZAT1(JLON,KLEV)
     &     +(PALB(JLON)*ZAT55(JLON,KLEV)*ZFLS5(JLON,KTDIA-1)
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON)))
     &     *ZFLF(JLON,KLEV) 
          ZAT5(JLON,KLEV)=ZAT5(JLON,KLEV)
     &     +((PALB(JLON)*ZFLS5(JLON,KTDIA-1)*ZAT15(JLON,KLEV)
     &     +ZALP(JLON)*ZFLS5(JLON,KTDIA-1)*ZAT25(JLON,KLEV))
     &     /(1.-ZAT55(JLON,KLEV)*ZALP(JLON))**2) 
     &     *ZFLF(JLON,KLEV)
          ZFLF(JLON,KLEV)=0.

          ZFLS(JLON,KTDIA-1)=ZFLS(JLON,KTDIA-1)
     &     +ZAT15(JLON,KLEV)*ZFLS(JLON,KLEV)
          ZAT1(JLON,KLEV)=ZAT1(JLON,KLEV)
     &     +ZFLS5(JLON,KTDIA-1)*ZFLS(JLON,KLEV)
          ZFLS(JLON,KLEV)=0.
        ENDDO
      ENDDO

!*
!    --------------------------------------------------------------------
!     VII. 3 - TOP OF THE ATMOSPHERE.


! - TEMPORARY(S) 2D (0:KLEV)

! ZFLS     : DIRECT SOLAR FLUX
! ZFLF     : DIFFUSE DOWNWARD FLUX
! ZFLM     : DIFFUSE UPWARD FLUX

      DO JN=1,IAUCR
        DO JLON=KIIDIA(JN),KIFDIA(JN)
          ZFLF(JLON,KTDIA-1)=0.
          ZFLS(JLON,KTDIA-1)=0.
        ENDDO
      ENDDO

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


      DO JLON=KIDIA,KFDIA
        DO JLEV=KTDIA,KLEV

          ZNBST(JLON,JLEV)=ZNBST(JLON,JLEV)+(PRAT5N(JLON,JLEV)
     &     -PRAT5C(JLON,JLEV))*ZAT5(JLON,JLEV)
          ZAT5(JLON,JLEV)=0.

          ZNBST(JLON,JLEV)=ZNBST(JLON,JLEV)+(PRAT4N(JLON,JLEV)
     &     -PRAT4C(JLON,JLEV))*ZAT4(JLON,JLEV)
          ZAT4(JLON,JLEV)=0.

          ZNBST(JLON,JLEV)=ZNBST(JLON,JLEV)+(PRAT3N(JLON,JLEV)
     &     -PRAT3C(JLON,JLEV))*ZAT3(JLON,JLEV)
          ZAT3(JLON,JLEV)=0.

          ZNBST(JLON,JLEV)=ZNBST(JLON,JLEV)+(PRAT2N(JLON,JLEV)
     &     -PRAT2C(JLON,JLEV))*ZAT2(JLON,JLEV)
          ZAT2(JLON,JLEV)=0.

          ZNBST(JLON,JLEV)=ZNBST(JLON,JLEV)+(PRAT1N(JLON,JLEV)
     &     -PRAT1C(JLON,JLEV))*ZAT1(JLON,JLEV)
          ZAT1(JLON,JLEV)=0.

          ZNBSB(JLON,JLEV)=ZNBSB(JLON,JLEV)+(PRAB6N(JLON,JLEV)
     &     -PRAB6C(JLON,JLEV))*ZAB6(JLON,JLEV)
          ZAB6(JLON,JLEV)=0.

          ZNBSB(JLON,JLEV)=ZNBSB(JLON,JLEV)+(PRAB4N(JLON,JLEV)
     &     -PRAB4C(JLON,JLEV))*ZAB4(JLON,JLEV)
          ZAB4(JLON,JLEV)=0.

          ZNBSB(JLON,JLEV)=ZNBSB(JLON,JLEV)+(PRAB3N(JLON,JLEV)
     &     -PRAB3C(JLON,JLEV))*ZAB3(JLON,JLEV)
          ZAB3(JLON,JLEV)=0.
        ENDDO
      ENDDO

!*
!     -------------------------------------------------------------------
!     VII. 1 - COMPUTATION OF EQUIVALENT CLOUDINESS FOR SOLAR
!              RADIATION

! - TEMPORARY(S) 2D (1:KLEV)

! ZNBST    : THE EQUIVALENT CLOUDINESS OF THE LAYERS 1,...,JK
! ZNBSB    : THE EQUIVALENT CLOUDINESS OF THE LAYERS JK,...,NK

      IF (LCLOUDS) THEN
        DO JLON=KIDIA,KFDIA
          ZNEB(JLON,KLEV)=ZNBSB(JLON,KLEV)
          ZNBSB(JLON,KLEV)=0.

          DO JLEV=KLEV-1,KTDIA,-1
            ZBX1=ZBX1-ZALPHA*ZNBSB(JLON,JLEV)
            ZBX2=ZBX2+((1.-ZALPHA)/ZBXB35(JLON,JLEV))
     &       *ZNBSB(JLON,JLEV)
            ZBX3=ZBX3-((1.-ZALPHA)*ZBXB25(JLON,JLEV)
     &       /ZBXB35(JLON,JLEV)**2)*ZNBSB(JLON,JLEV)
            ZNBSB(JLON,JLEV)=0.

            IF (JLEV.LT.(KLEV-1)) THEN
              DO JJ=KLEV,JLEV+2,-1
                PDELP(JLON,JJ)=PDELP(JLON,JJ)+ZBX3
                ZBX3=ZBX3

                PDELP(JLON,JJ)=PDELP(JLON,JJ)+ZNEB5(JLON,JJ)*ZBX2
                ZNEB(JLON,JJ)=ZNEB(JLON,JJ)+PDELP5(JLON,JJ)*ZBX2
                ZBX2=ZBX2

                ZNEB(JLON,JJ)=ZNEB(JLON,JJ)
     &           -ZBXB15(JLON,JLEV,JJ-1)*ZBX1
                ZBX1=(1.-ZNEB5(JLON,JJ))*ZBX1
              ENDDO
            ENDIF

            PDELP(JLON,JLEV+1)=PDELP(JLON,JLEV+1)+ZBX3
            ZBX3=0.

            PDELP(JLON,JLEV+1)=PDELP(JLON,JLEV+1)+ZNEB5(JLON,JLEV+1)*
     &       ZBX2
            ZNEB(JLON,JLEV+1)=ZNEB(JLON,JLEV+1)+PDELP5(JLON,JLEV+1)*ZBX2
            ZBX2=0.

            ZNEB(JLON,JLEV+1)=ZNEB(JLON,JLEV+1)-ZBX1
            ZBX1=0.
          ENDDO

          DO JLEV=KLEV,KTDIA,-1
            ZBX1=ZBX1-ZALPHA*ZNBST(JLON,JLEV)
            ZBX2=ZBX2+((1.-ZALPHA)/ZBX35(JLON,JLEV))
     &       *ZNBST(JLON,JLEV)
            ZBX3=ZBX3-((1.-ZALPHA)*ZBX25(JLON,JLEV)
     &       /ZBX35(JLON,JLEV)**2)*ZNBST(JLON,JLEV)
            IF (JLEV.GT.KTDIA) THEN
              DO JJ=JLEV,KTDIA+1,-1
                PDELP(JLON,JJ)=PDELP(JLON,JJ)+ZBX3
                ZBX3=ZBX3

                PDELP(JLON,JJ)=PDELP(JLON,JJ)+ZNEB5(JLON,JJ)*ZBX2
                ZNEB(JLON,JJ)=ZNEB(JLON,JJ)+PDELP5(JLON,JJ)*ZBX2
                ZBX2=ZBX2

                ZNEB(JLON,JJ)=ZNEB(JLON,JJ)-ZBX15(JLON,JLEV,JJ-1)
     &           *ZBX1
                ZBX1=(1.-ZNEB5(JLON,JJ))*ZBX1
              ENDDO
            ENDIF

            PDELP(JLON,KTDIA)=PDELP(JLON,KTDIA)+ZBX3
            ZBX3=0.

            PDELP(JLON,KTDIA)=PDELP(JLON,KTDIA)+ZNEB5(JLON,KTDIA)*ZBX2
            ZNEB(JLON,KTDIA)=ZNEB(JLON,KTDIA)+PDELP5(JLON,KTDIA)*ZBX2
            ZBX2=0.

            ZNEB(JLON,KTDIA)=ZNEB(JLON,KTDIA)-ZBX1
            ZBX1=0.
          ENDDO

        ENDDO
      ELSE
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA,KLEV
            ZNBSB(JLON,JLEV)=0.
            ZNBST(JLON,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*
!    -------------------------------------------------------------------
!     V - COMPUTATION OF THERMAL RADIATION

!*
!     ------------------------------------------------------------------
!     V.5    COMPUTATION OF THE FINAL LONG-WAVE RADIATIVE FLUXES.



      DO JLON=KIDIA,KFDIA
        DO JLEV=KTDIA-1,KLEV

          ZZSUM=ZZSUM+PFRTH(JLON,JLEV)
          PFRTH(JLON,JLEV)=0.

          DO JJ=KLEV,KTDIA-1,-1
            ZZBB(JLON,JJ)=ZZBB(JLON,JJ)+ZAN5(JLON,JLEV,JJ)*ZZSUM
            ZAN(JLON,JLEV,JJ)=ZAN(JLON,JLEV,JJ)+ZZBB5(JLON,JJ)*ZZSUM
            ZZSUM=ZZSUM
          ENDDO

          ZZSUM=0.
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



!     BLACK-BODY FLUX.

      DO JLON=KIDIA,KFDIA
        ZZBB(JLON,KLEV)=0.
      ENDDO

      DO JLEV=KLEV,KTDIA,-1
        DO JLON=KIDIA,KFDIA
          PT(JLON,JLEV)=PT(JLON,JLEV)+RSIGMA*4.*(PT5(JLON,JLEV)
     &     *PT5(JLON,JLEV))*PT5(JLON,JLEV)*ZZBB(JLON,JLEV-1)
          ZZBB(JLON,JLEV-1)=0.
        ENDDO
      ENDDO

!*
!     -------------------------------------------------------------------
!     V. 3 - COMPUTATION OF COEFFICIENTS OF MATRIX An AS A FUNCTION
!            OF MATRIX Ac (FOR CLEAR AIR) AND CLOUDINESS

! - TEMPORARY(S) 3D (0:KLEV,0:KLEV)

! ZAN    : COURTIS MATRIX FOR SOLAR RADIATION FOR CLOUDY ATMOSPHERE


      DO JLON=KIDIA,KFDIA
        DO JLEV=KTDIA-1,KLEV
          DO JK=KTDIA-1,KLEV

            ZNEBEQ(JLON,JLEV,JK)=ZNEBEQ(JLON,JLEV,JK)+(ZPAC(JLON,JLEV,
     &       JK)
     &       +ZZNEB5(JLON,JK)*ZBC(JLON,JLEV,JK))
     &       *ZAN(JLON,JLEV,JK)
            ZZNEB(JLON,JK)=ZZNEB(JLON,JK)+ZBC(JLON,JLEV,JK)
     &       *ZNEBEQ5(JLON,JLEV,JK)*ZAN(JLON,JLEV,JK)
            ZAN(JLON,JLEV,JK)=0.
          ENDDO
        ENDDO
      ENDDO

!*
!    -------------------------------------------------------------------
!    V. 1 - COMPUTATION OF EQUIVALENT CLOUDINESS FOR THERMAL
!           RADIATION

! - TEMPORARY(S) 3D (0:KLEV,0:KLEV)

!   ZNEBEQ    : EQUIVALENT CLOUDINESS FOR THERMAL RADIATION


      IF (LCLOUDS) THEN
        DO JLON=KIDIA,KFDIA
          DO JLEV=KLEV,KTDIA-1,-1

            IF (JLEV.GT.(KTDIA-1)) THEN  
              DO JJ=KTDIA-1,JLEV-1 
                ZSUM2=ZSUM2+ZNEBEQ(JLON,JLEV,JJ)
                ZNEBEQ(JLON,JLEV,JJ)=0.

                ZZNEB(JLON,JJ)=ZZNEB(JLON,JJ)-ZSUM25(JLON,JLEV,JJ+1)
     &           *ZSUM2
                ZSUM2=(1.-ZZNEB5(JLON,JJ))*ZSUM2

              ENDDO
            ENDIF

            ZZNEB(JLON,JLEV)=ZZNEB(JLON,JLEV)-ZSUM2
            ZSUM2=0.

            IF (JLEV.LT.KLEV) THEN
              DO JJ=KLEV,JLEV+1,-1
                ZSUM1=ZSUM1+ZNEBEQ(JLON,JLEV,JJ)
                ZNEBEQ(JLON,JLEV,JJ)=0.

                ZZNEB(JLON,JJ)=ZZNEB(JLON,JJ)-ZSUM15(JLON,JLEV,JJ-1)*
     &           ZSUM1
                ZSUM1=(1.-ZZNEB5(JLON,JJ))*ZSUM1

              ENDDO
            ENDIF

            ZSUM1=ZSUM1+ZNEBEQ(JLON,JLEV,JLEV)
            ZNEBEQ(JLON,JLEV,JLEV)=0.

            ZZNEB(JLON,JLEV)=ZZNEB(JLON,JLEV)-ZSUM1
            ZSUM1=0.

          ENDDO
        ENDDO

        DO JLON=KIDIA,KFDIA
          DO JLEV=KLEV-1,KTDIA-1,-1
            ZNEB(JLON,JLEV+1)=ZNEB(JLON,JLEV+1)
     &       +PCOR(JLON,JLEV+1)*ZZNEB(JLON,JLEV)
            ZZNEB(JLON,JLEV)=0.

          ENDDO

          ZZNEB(JLON,KLEV)=0.  
        ENDDO
      ELSE
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA-1,KLEV
            ZZNEB(JLON,JLEV)=0.
            DO JJ=KTDIA-1,KLEV
              ZNEBEQ(JLON,JLEV,JJ)=0.
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!*
!     ------------------------------------------------------------------
!     IV - COMPUTATION OF THE CLOUDINES OF EACH LAYER 

! - TEMPORARY 2D

! ZNEB       : FRACTIONAL CLOUDINESS FOR RADIATION.

      IF (LCLOUDS) THEN
        DO JLEV=KLEV,KTDIA,-1
          DO JLON=KIDIA,KFDIA

!           IV. 3 - TOTAL
!                   -----

            IF (LSMOOTHA) THEN
              ZNEB(JLON,JLEV)=0.
            ELSE
              ZNEBS=ZNEBS+(1.-ZNEBC5(JLON,JLEV))*ZNEB(JLON,JLEV)
              ZNEBC=ZNEBC+(1.-ZNEBS5(JLON,JLEV))*ZNEB(JLON,JLEV)
              ZNEB(JLON,JLEV)=0.
            ENDIF
            
!           IV. 2 - CONVECTIVE PART
!                   ---------------

            IF (ZZNC5(JLON,JLEV).GT.ZEPSNEB) THEN
              ZZNC=ZZNC+ZNEBC
              ZNEBC=0.
            ELSE
              ZNEBC=0.
            ENDIF

            IF ((QSNEBC*ZQSC5(JLON,JLEV)).LT.(1.-ZEPSNEB)) THEN
              ZQSC=ZQSC+QSNEBC*ZZNC
              ZZNC=0.
            ELSE
              ZZNC=0.
            ENDIF

            ZQSC=EXP(-ZQSC15(JLON,JLEV)/QSUSX)*ZQSC
         
            IF ((PFPLC5(JLON,JLEV)-PFPLC5(JLON,JLEV-1)).GT.0.) THEN
              PRDELP(JLON,JLEV)=PRDELP(JLON,JLEV)+RG*QSSUSC*TSPHY
     &              *(PFPLC5(JLON,JLEV)-PFPLC5(JLON,JLEV-1))*ZQSC
              PFPLC(JLON,JLEV)=PFPLC(JLON,JLEV)
     &                  +RG*QSSUSC*TSPHY*PRDELP5(JLON,JLEV)*ZQSC
              PFPLC(JLON,JLEV-1)=PFPLC(JLON,JLEV-1)
     &                  -RG*QSSUSC*TSPHY*PRDELP5(JLON,JLEV)*ZQSC
              ZQSC=0.
            ELSE
              ZQSC=0.
            ENDIF

!           IV. 1 - STRATIFORM PART
!                   ---------------

            IF (ZZNS25(JLON,JLEV).GT.ZEPSNEB) THEN 
              ZZNS2=ZZNS2+ZNEBS
              ZNEBS=0.
            ELSE
              ZNEBS=0.
            ENDIF

            IF ((QSNEBS*ZZNS15(JLON,JLEV)).LT.(1.-ZEPSNEB)) THEN
              ZZNS1=ZZNS1+ZZNS2*QSNEBS
              ZZNS2=0.
            ELSE
              ZZNS2=0.
            ENDIF

            IF ((ZQSS5(JLON,JLEV)/ZQSAT5(JLON,JLEV)).GT.0.) THEN 
              ZQSS=ZQSS+SQRT(ZQSAT5(JLON,JLEV)/ZQSS5(JLON,JLEV))
     &            *(ZZNS1/ZQSAT5(JLON,JLEV))
              ZQSAT(JLON,JLEV)=ZQSAT(JLON,JLEV)
     &                  -SQRT(ZQSAT5(JLON,JLEV)/ZQSS5(JLON,JLEV))
     &                *(ZQSS5(JLON,JLEV)/ZQSAT5(JLON,JLEV)**2)*ZZNS1
              ZZNS1=0.
            ELSE
              ZZNS1=0.
            ENDIF

            ZQSS=EXP(-ZQSS15(JLON,JLEV)/QSUSX)*ZQSS  

            IF((PQ5(JLON,JLEV)-ZHUC(JLEV)*ZQSAT5(JLON,JLEV)).GT.0.)THEN
              PQ(JLON,JLEV)=PQ(JLON,JLEV)+QSSUSS*ZQSS
              ZQSAT(JLON,JLEV)=ZQSAT(JLON,JLEV)-QSSUSS*ZHUC(JLEV)*ZQSS
              ZQSS=0.
            ELSE
              ZQSS=0.
            ENDIF
          ENDDO
        ENDDO  
      ELSE
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA,KLEV
            ZNEB(JLON,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*
!     -------------------------------------------------------------------
!     I. 2 - COMPUTATION OF SPECIFIC HEAT AT CONSTANT PRESSURE FOR AIR
!            Cp AND AT THE SURFACE Cps
!            COMPUTATION OF GASS CONSTANT FOR AIR AND SPECIFIC HUMIDITY
!            OF SATURATION

! - TEMPORARY 2D.

! ZCP      : VALUE OF ATMOSPHERIC Cp
! ZR       : GASS CONSTANT FOR AIR
! ZQSAT    : SPECIFIC HUMIDITY OF SATURATION


      IF (LCLOUDS) THEN
        DO JLON=KIDIA,KFDIA
          DO JLEV=KTDIA,KLEV

!        SNOW OPTION DEPENDENT COMPUTATIONS.

            IF (LNEIGE) THEN
              ZDELTA=MAX(0.,SIGN(1.,RTT-PT5(JLON,JLEV)))
            ELSE
              ZDELTA=0.
            ENDIF

!        COMPUTATION OF Qsat(PT)

            PQ(JLON,JLEV)=PQ(JLON,JLEV)-RCPD*ZCP(JLON,JLEV)
            PQ(JLON,JLEV)=PQ(JLON,JLEV)+RCPV*ZCP(JLON,JLEV)
            ZCP(JLON,JLEV)=0.

            ZESP1=ZESP1+FOQSAD(ZQSAT(JLON,JLEV),ZESP15(JLON,JLEV))
            ZQSAT(JLON,JLEV)=0.

            ZEW1=ZEW1+ZESP1/PAPRSF5(JLON,JLEV)
            PAPRSF(JLON,JLEV)=PAPRSF(JLON,JLEV)
     &       -(ZEW15(JLON,JLEV)/PAPRSF5(JLON,JLEV)**2)
     &       *ZESP1
            ZESP1=0.

            PT(JLON,JLEV)=PT(JLON,JLEV)
     &       +FOEWAD(ZEW1,PT5(JLON,JLEV),ZDELTA)
            ZEW1=0.

          ENDDO
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE ACRADSAD
