      SUBROUTINE ACQWLSR ( KIDIA,KFDIA,KLON,KTDIA,KLEV,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                    PQ,PT,PAPRSF,PDELP,
! - OUTPUT 2D .
     &                    PFPLSL,PFPLSN,
! - LOCK ARGUMENTS .
     &                    CDLOCK)

!**** *ACQWLSR * - COMPUTATION OF WET-BULB CHARACTERISTICS AND LSR.

!     Subject.
!     --------
!     - COMPUTATION OF SATURATION POINT AND WET-BULB CHARACTERISTICS .
!     - COMPUTATION OF STRATIFORM PRECIPITATION FLUXES
!              (WATER AND SNOW) .

!**   Interface.
!     ----------
!        *CALL* *ACQWLSR*

!-----------------------------------------------------------------------

! -   ARGUMENTS FOR INPUT
!     -------------------

! - DIMENSIONAL PARAMETERS OF PHYSICS.

! KIDIA      : START OF HORIZONTAL LOOP (IST in CPG).
! KFDIA      : END OF HORIZONTAL LOOP (IEND in CPG).
! KLON       : HORIZONTAL DIMENSION.
! KTDIA      : START OF THE VERTICAL LOOP IN THE PHYSICS (1 IN GENERAL).
! KLEV       : END OF VERTICAL LOOP AND VERTICAL DIMENSION (NFLEV in CPG).


! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 2D (1:KLEV) .

! PAPRSF     : PRESSURE ON FULL LEVELS.
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOR.
! PT         : TEMPERATURE.
! PDELP      : LAYER THICKNESS IN PRESSURE UNITS.

!-----------------------------------------------------------------------

! -   ARGUMENTS FOR OUTPUT.
!     ---------------------

! - 2D (0:KLEV) .

! PFPLSL     : STRATIFORM PRECIPITATION AS RAIN.
! PFPLSN     : STRATIFORM PRECIPITATION AS SNOW.

!-----------------------------------------------------------------------

! -   IMPLICIT ARGUMENTS.
!     ---------------------

! COMMON/YOMPHY /
! COMMON/YOMPHY0/
! COMMON/YOMPHY2/
! COMMON/YOMCST /
! COMMON/YOMSIMPHL/
! COMMON/FCTTRM /

!-----------------------------------------------------------------------

!     Externals.
!     ----------

!     Method.
!     -------

!     Author.
!     -------
!        95-05, M.Janiskova.

!     Modifications.
!     --------------
!        97-08, introduce CDLOCK - J.M. Piriou.


!-----------------------------------------------------------------------


      USE YOMPHY   , ONLY : NBITER   ,LNEIGE
      USE YOMPHY2  , ONLY : TSPHY
      USE YOMCST   , ONLY : RG       ,RV       ,RCPD     ,RCPV     ,
     &            RETV     ,RCW      ,RCS      ,RLVTT    ,RLSTT    ,
     &            RTT      ,RALPW    ,RBETW    ,RGAMW    ,RALPS    ,
     &            RBETS    ,RGAMS    ,RALPD    ,RBETD    ,RGAMD
      USE YOMSIMPHL, ONLY : LSMOOTHD

      IMPLICIT LOGICAL (L)


      CHARACTER*7 CDLOCK
      REAL PAPRSF(KLON,KLEV),PQ(KLON,KLEV),PT(KLON,KLEV)

      REAL PDELP(KLON,KLEV),
     &     PFPLSL(KLON,0:KLEV),PFPLSN(KLON,0:KLEV)

      REAL ZCP(KLON),ZZLH(KLON),ZQWI(KLON)
     &    ,ZLH(KLON,KLEV),ZQSAT(KLON,KLEV)
     &    ,ZPQW(KLON,KLEV),ZTW(KLON,KLEV)
      REAL ZPOID(KLON,KLEV),ZDQ(KLON),ZFPT(KLON,KLEV)


#include "fcttrm.h"

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF(CDLOCK.NE.'ACQWLSR') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

!*
!     ------------------------------------------------------------------
!     I - AUXILIARY CONSTANTS.


      ZCPVMW=RCPV-RCW
      ZCPVMS=RCPV-RCS

!*
!     ------------------------------------------------------------------
!     II - PASSIVE LOOP ON VERTICAL LEVELS.


      DO JLEV=KTDIA,KLEV

!*
!     ------------------------------------------------------------------
!     III - COMPUTATION OF THE LOCAL ATMOSPHERIC LATENT HEAT.


        DO JLON=KIDIA,KFDIA

!     SNOW OPTION DEPENDENT COMPUTATIONS.

          IF (LNEIGE) THEN
            ZDELTA=MAX(0.,SIGN(1.,RTT-PT(JLON,JLEV)))
          ELSE
            ZDELTA=0.
          ENDIF

!     CALL TO THE DEFINED FUNCTION TO COMPUTE LH.

          ZLH(JLON,JLEV)= FOLH (PT(JLON,JLEV),ZDELTA)

        ENDDO

!*
!     ------------------------------------------------------------------
!     IV - INITIALIZATION OF THE VARIABLES IN THE NEWTON LOOP, THE
!     TEMPORARY CP AND LH VALUES HAVING TO EVOLVE AT THE SAME TIME AS
!     THE ITERATIVE TW AND QW.

! - TEMPORARY 1D .

! ZCP       : CURRENT VALUE OF ATMOSPHERIC CP DURING THE "NBITER" LOOP.
! ZZLH     : AS ZCP BUT FOR THE LATENT HEAT.


        DO JLON=KIDIA,KFDIA
          ZPQW(JLON,JLEV)=PQ(JLON,JLEV)
          ZCP(JLON)=RCPD*(1.-PQ(JLON,JLEV))+RCPV*PQ(JLON,JLEV)
          ZTW(JLON,JLEV)=PT(JLON,JLEV)
          ZZLH(JLON)=ZLH(JLON,JLEV)
        ENDDO

!*
!     ------------------------------------------------------------------
!     V - NEWTON LOOP FOR THE "WET BULB" POINT.


        DO JIT=1,NBITER
          DO JLON=KIDIA,KFDIA

!     SNOW OPTION DEPENDENT COMPUTATIONS.

            IF (LNEIGE) THEN
              ZDELTA=MAX(0.,SIGN(1.,RTT-ZTW(JLON,JLEV)))
            ELSE
              ZDELTA=0.
            ENDIF

!     SATURATION CALCULATIONS USING THE DEFINED FUNCTIONS AND TEMPORARY
!     STORAGE OF QSAT(TW).

! - TEMPORARY 1D .

! ZQWI      : CURRENT VALUE OF ZQW TO BE REUSED AS QSAT AT JIT=1.

            ZEW= FOEW (ZTW(JLON,JLEV),ZDELTA)
            ZESP=ZEW/PAPRSF(JLON,JLEV)
            ZQW= FOQS (ZESP)
            ZDQW= FODQS (ZQW,ZESP, FODLEW (ZTW(JLON,JLEV),ZDELTA))
            ZQWI(JLON)=ZQW

!     INCREMENTATIONS.

            ZDCP=ZCPVMW+ZDELTA*(ZCPVMS-ZCPVMW)
            ZDELQ=(ZQW-ZPQW(JLON,JLEV))*ZCP(JLON)/(ZCP(JLON)+ZZLH(JLON)*
     &       ZDQW)
            ZCP(JLON)=ZCP(JLON)+ZDCP*ZDELQ
            ZDELT=-ZDELQ*ZZLH(JLON)/ZCP(JLON)
            ZZLH(JLON)=ZZLH(JLON)+ZDCP*ZDELT
            ZPQW(JLON,JLEV)=ZPQW(JLON,JLEV)+ZDELQ
            ZTW(JLON,JLEV)=ZTW(JLON,JLEV)+ZDELT
          ENDDO

!     SAVING THE SATURATION HUMIDITY AFTER THE FIRST ITERATION.

          IF (JIT.EQ.1) THEN
            DO JLON=KIDIA,KFDIA
              ZQSAT(JLON,JLEV)=ZQWI(JLON)
            ENDDO
          ENDIF

        ENDDO

!*
!     ------------------------------------------------------------------

!     VI - END OF THE VERTICAL LOOP.


      ENDDO


!*
!     ------------------------------------------------------------------
!     VII - COMPUTATION OF DERIVED PARAMETERS
!           (FOR THE PRECIPITATION FLUXES).


      ZGDTI=1./(RG*TSPHY)

!*
!     ------------------------------------------------------------------

!     VIII - INITIALIZATION OF THE FIELDS OF PRECIPITATION.

! - TEMPORARY 2D .

! ZFPT      : TOTAL PRECIPITATION FLUX AT THE LAYER.


      DO JLON=KIDIA,KFDIA
        PFPLSL(JLON,KTDIA-1)=0.
        PFPLSN(JLON,KTDIA-1)=0.
        ZFPT(JLON,KTDIA)=0.
      ENDDO

!*
!     ------------------------------------------------------------------
!     IX - EFFECTIVE CALCULATIONS IN A VERTICAL LOOP WHERE THE
!     INFORMATION IS PASSED FROM LAYER TO LAYER.


      DO JLEV=KTDIA,KLEV

!     PRELIMINARY COMPUTATIONS ("WET BULB" CORRECTION FOR Q AND INVERSE
!     OF THE PRESSURE AT BOUNDARIES, THE LAYER'S PRESSURE THICKNESS
!     DIVIDED BY G*DT FOR ALL LEVELS)  AND PROVISIONAL FLUX

! - TEMPORARY 1D .

! ZDQ        : CORRECTION OF Q TO REACH THE SATURATION BALANCE.


! - TEMPORARY 2D (1:KLEV) .

! ZPOID      : DP/(RG*DT) FOR A GIVEN LEVEL AND A GIVEN TIME STEP.

        DO JLON=KIDIA,KFDIA
          IF (JLEV.EQ.KTDIA) THEN
            ZFPT(JLON,JLEV)=0.
          ELSE
            ZPOID(JLON,JLEV)=PDELP(JLON,JLEV)*ZGDTI
            ZDQ(JLON)=ZPQW(JLON,JLEV)-PQ(JLON,JLEV)
            ZFPT(JLON,JLEV)=
     &       MAX(0.,ZFPT(JLON,JLEV-1)-ZPOID(JLON,JLEV)*ZDQ(JLON))
          ENDIF
        ENDDO
      ENDDO

      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA

!     SOME SMOOTHING IF IT IS REQUIRED (FOR TL AND AD VERSION)

          IF (LSMOOTHD) THEN
            IF (ZFPT(JLON,JLEV).GT.0.)THEN
              ZNEGAT=-4.E-05
              ZNLCURV=7.E+04
              ZNLMINQ=0.

              ZFPT(JLON,JLEV)=ZNEGAT+ZFPT(JLON,JLEV)
              ZQ=ZNLCURV*(ZFPT(JLON,JLEV)-ZNLMINQ)
              IF (ZQ.GT.17.) THEN
                ZFPT(JLON,JLEV)=ZFPT(JLON,JLEV)
              ELSEIF (ZQ.LT.-17.) THEN
                ZFPT(JLON,JLEV)=ZNLMINQ 
              ELSE
                ZABS=ABS(ZQ)
                ZLOG2COSH=ZABS+LOG(1.+EXP(-ZABS-ZABS))
                ZFPT(JLON,JLEV)=0.5*(ZLOG2COSH/ZNLCURV
     &           +ZFPT(JLON,JLEV)+ZNLMINQ) 
              ENDIF 
            ENDIF           
          ENDIF


!     SWAP AT THE END OF THE LAYER'S COMPUTATIONS AND FLUX VALUES.

          IF (PT(JLON,JLEV).GT.RTT) THEN
            PFPLSL(JLON,JLEV)=ZFPT(JLON,JLEV)
            PFPLSN(JLON,JLEV)=0.
          ELSE
            PFPLSL(JLON,JLEV)=0.
            PFPLSN(JLON,JLEV)=ZFPT(JLON,JLEV)
          ENDIF

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ACQWLSR
