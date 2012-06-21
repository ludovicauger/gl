      SUBROUTINE ACQWLSRTL ( KIDIA,KFDIA,KLON,KTDIA,KLEV,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                    PQ5,PT5,PAPRSF5,PDELP5,
     &                    PQ,PT,PAPRSF,PDELP,
! - OUTPUT 2D .
     &                    PFPLSL5,PFPLSN5, 
     &                    PFPLSL,PFPLSN,
! - LOCK ARGUMENTS .
     &                    CDLOCK)

!**** *ACQWLSRTL* - TANGENT LINEAR COMPUTATION OF WET-BULB
!                  CHARACTERISTICS AND LSR.

!     Subject.
!     --------
!     Tangent linear computation of:
!     - SATURATION POINT AND WET-BULB CHARACTERISTICS .
!     - STRATIFORM PRECIPITATION FLUXES (WATER AND SNOW) .

!**   Interface.
!     ----------
!        *CALL* *ACQWLSRTL*


!-----------------------------------------------------------------------

! -   ARGUMENTS FOR INPUT
!     -------------------

! - DIMENSIONAL PARAMETERS OF PHYSICS.

! KIDIA      : START OF HORIZONTAL LOOP (IST in CPG).
! KFDIA      : END OF HORIZONTAL LOOP (IEND in CPG).
! KLON       : HORIZONTAL DIMENSION.
! KTDIA      : START OF THE VERTICAL LOOP IN THE PHYSICS (1 IN GENERAL).
! KLEV       : END OF VERTICAL LOOP AND VERTICAL DIMENSION (NFLEV in CPG).


! - THE NAME OF THE PHYSICAL VARIABLES

! - 2D (1:KLEV) .

! PAPRSF     : PRESSURE ON FULL LEVELS.
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOR.
! PT         : TEMPERATURE.
! PAPRS      : PRESSION ON HALF LEVELS.
! PDELP      : LAYER THICKNESS IN PRESSURE UNITS.

! The same but for trajectory
! ---------------------------
! PAPRSF5    : PRESSURE ON FULL LEVELS.
! PQ5        : SPECIFIC HUMIDITY OF WATER VAPOR.
! PT5        : TEMPERATURE.
! PAPRS5     : PRESSION ON HALF LEVELS.
! PDELP5     : LAYER THICKNESS IN PRESSURE UNITS.

!-----------------------------------------------------------------------

! -   ARGUMENTS FOR OUTPUT.
!     ---------------------

! - 2D (0:KLEV) .

! PFPLSL     : STRATIFORM PRECIPITATION AS RAIN.
! PFPLSN     : STRATIFORM PRECIPITATION AS SNOW.

! The same but for trajectory
! ---------------------------
! PFPLSL5    : STRATIFORM PRECIPITATION AS RAIN.
! PFPLSN5    : STRATIFORM PRECIPITATION AS SNOW.

!-----------------------------------------------------------------------

! -   IMPLICIT ARGUMENTS.
!     ---------------------

! COMMON/YOMPHY /
! COMMON/YOMPHY0/
! COMMON/YOMPHY2/
! COMMON/YOMCST /
! COMMON/YOMSIMPHL/
! COMMON/FCTTRM /
! COMMON/FCTTRMTL /

!-----------------------------------------------------------------------

!     Externals.
!     ----------

!     Method.
!     -------

!     Author.
!     -------
!        95-05-11  M. Janiskova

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
      USE YOMSIMPHL, ONLY : LSMOOTHA

      IMPLICIT LOGICAL (L)


      CHARACTER*7 CDLOCK
      REAL PAPRSF(KLON,KLEV),PQ(KLON,KLEV),PT(KLON,KLEV)
      REAL PDELP(KLON,KLEV),
     &     PFPLSL(KLON,0:KLEV),PFPLSN(KLON,0:KLEV)

      REAL ZCP(KLON),ZZLH(KLON),ZQWI(KLON)
     &    ,ZLH(KLON,KLEV),ZQSAT(KLON,KLEV)
     &    ,ZPQW(KLON,KLEV),ZTW(KLON,KLEV)
      REAL ZPOID(KLON,KLEV),ZDQ(KLON),ZFPT(KLON,KLEV)

      REAL PAPRSF5(KLON,KLEV),PQ5(KLON,KLEV),PT5(KLON,KLEV)
      REAL PDELP5(KLON,KLEV),
     &     PFPLSL5(KLON,0:KLEV),PFPLSN5(KLON,0:KLEV)      

      REAL ZCP5(KLON),ZZLH5(KLON),ZQWI5(KLON)
     &    ,ZLH5(KLON,KLEV),ZQSAT5(KLON,KLEV)
     &    ,ZPQW5(KLON,KLEV),ZTW5(KLON,KLEV)
      REAL ZPOID5(KLON,KLEV),ZDQ5(KLON),ZFPT5(KLON,KLEV)



#include "fcttrm.h"
#include "fcttrmtl.h"

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF(CDLOCK.NE.'QWLSRTL') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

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
            ZDELTA=CVMGT(0.,1.,(RTT-PT5(JLON,JLEV)).LT.0.)
          ELSE
            ZDELTA=0.
          ENDIF

!     CALL TO THE DEFINED FUNCTION TO COMPUTE LH.

          ZLH5(JLON,JLEV)= FOLH (PT5(JLON,JLEV),ZDELTA)
          ZLH(JLON,JLEV)= FOLHTL (PT(JLON,JLEV),ZDELTA)

        ENDDO

!*
!     ------------------------------------------------------------------
!     IV - INITIALIZATION OF THE VARIABLES IN THE NEWTON LOOP, THE
!     TEMPORARY CP AND LH VALUES HAVING TO EVOLVE AT THE SAME TIME AS
!     THE ITERATIVE TW AND QW.

! - TEMPORARY 1D .

! ZCP       : CURRENT VALUE OF ATMOSPHERIC CP DURING THE "NBITER" LOOP.
! ZLH       : AS ZCP BUT FOR THE LATENT HEAT.

! The same but for trajectory
! ---------------------------
! ZCP5      : CURRENT VALUE OF ATMOSPHERIC CP DURING THE "NBITER" LOOP.
! ZLH5      : AS ZCP5 BUT FOR THE LATENT HEAT.



        DO JLON=KIDIA,KFDIA
          ZPQW5(JLON,JLEV)=PQ5(JLON,JLEV)
          ZPQW(JLON,JLEV)=PQ(JLON,JLEV)

          ZCP5(JLON)=RCPD*(1.-PQ5(JLON,JLEV))+RCPV*PQ5(JLON,JLEV)
          ZCP(JLON)=RCPD*(-PQ(JLON,JLEV))+RCPV*PQ(JLON,JLEV)

          ZTW5(JLON,JLEV)=PT5(JLON,JLEV)
          ZTW(JLON,JLEV)=PT(JLON,JLEV)

          ZZLH5(JLON)=ZLH5(JLON,JLEV)
          ZZLH(JLON)=ZLH(JLON,JLEV)
        ENDDO

!*
!     ------------------------------------------------------------------
!     V - NEWTON LOOP FOR THE "WET BULB" POINT.


        DO JIT=1,NBITER
          DO JLON=KIDIA,KFDIA

!     SNOW OPTION DEPENDENT COMPUTATIONS.

            IF (LNEIGE) THEN
              ZDELTA=CVMGT(0.,1.,(RTT-ZTW5(JLON,JLEV)).LT.0.)
            ELSE
              ZDELTA=0.
            ENDIF

!     SATURATION CALCULATIONS USING THE DEFINED FUNCTIONS AND TEMPORARY
!     STORAGE OF QSAT(TW).

! - TEMPORARY 1D .

! ZQWI      : CURRENT VALUE OF ZQW TO BE REUSED AS QSAT AT JIT=1.

! The same but for trajectory
! ---------------------------
! ZQWI5     : CURRENT VALUE OF ZQW TO BE REUSED AS QSAT AT JIT=1.

            ZEW5= FOEW (ZTW5(JLON,JLEV),ZDELTA)
            ZEW= FOEWTL (ZTW(JLON,JLEV),ZTW5(JLON,JLEV),ZDELTA)

            ZESP5=ZEW5/PAPRSF5(JLON,JLEV)
            ZESP=ZEW/PAPRSF5(JLON,JLEV)
     &       -(ZEW5/PAPRSF5(JLON,JLEV)**2)*PAPRSF(JLON,JLEV)

            ZQW5= FOQS (ZESP5)
            ZQW= FOQSTL (ZESP,ZESP5)

            ZDLEW5=FODLEW (ZTW5(JLON,JLEV),ZDELTA)
            ZDLEW=FODLEWTL (ZTW(JLON,JLEV),ZTW5(JLON,JLEV),ZDELTA)
            ZDQW5= FODQS (ZQW5,ZESP5,ZDLEW5)
            ZDQW= FODQSTL (ZQW,ZQW5,ZESP,ZESP5,ZDLEW,ZDLEW5)

            ZQWI5(JLON)=ZQW5
            ZQWI(JLON)=ZQW

!     INCREMENTATIONS.

            ZDCP=ZCPVMW+ZDELTA*(ZCPVMS-ZCPVMW)
            ZDELQ5=(ZQW5-ZPQW5(JLON,JLEV))*ZCP5(JLON)
     &       /(ZCP5(JLON)+ZZLH5(JLON)*ZDQW5)
            ZDELQ=ZCP5(JLON)*ZQW/(ZCP5(JLON)+ZZLH5(JLON)*ZDQW5)
     &       -ZCP5(JLON)*ZPQW(JLON,JLEV)
     &       /(ZCP5(JLON)+ZZLH5(JLON)*ZDQW5)
     &       +(ZQW5-ZPQW5(JLON,JLEV))*ZCP(JLON)
     &       /(ZCP5(JLON)+ZZLH5(JLON)*ZDQW5)
     &       -(ZQW5-ZPQW5(JLON,JLEV))*ZCP5(JLON)*ZCP(JLON)
     &       /(ZCP5(JLON)+ZZLH5(JLON)*ZDQW5)**2
     &       -(ZQW5-ZPQW5(JLON,JLEV))*ZCP5(JLON)*ZDQW5*ZZLH(JLON)
     &       /(ZCP5(JLON)+ZZLH5(JLON)*ZDQW5)**2
     &       -(ZQW5-ZPQW5(JLON,JLEV))*ZCP5(JLON)*ZZLH5(JLON)*ZDQW
     &       /(ZCP5(JLON)+ZZLH5(JLON)*ZDQW5)**2

            ZCP5(JLON)=ZCP5(JLON)+ZDCP*ZDELQ5
            ZCP(JLON)=ZCP(JLON)+ZDCP*ZDELQ

            ZDELT5=-ZDELQ5*ZZLH5(JLON)/ZCP5(JLON)
            ZDELT=-ZZLH5(JLON)*ZDELQ/ZCP5(JLON)
     &       -ZDELQ5*ZZLH(JLON)/ZCP5(JLON)
     &       +ZDELQ5*ZZLH5(JLON)*ZCP(JLON)/ZCP5(JLON)**2

            ZZLH5(JLON)=ZZLH5(JLON)+ZDCP*ZDELT5
            ZZLH(JLON)=ZZLH(JLON)+ZDCP*ZDELT

            ZPQW5(JLON,JLEV)=ZPQW5(JLON,JLEV)+ZDELQ5
            ZPQW(JLON,JLEV)=ZPQW(JLON,JLEV)+ZDELQ

            ZTW5(JLON,JLEV)=ZTW5(JLON,JLEV)+ZDELT5
            ZTW(JLON,JLEV)=ZTW(JLON,JLEV)+ZDELT
          ENDDO

!     SAVING THE SATURATION HUMIDITY AFTER THE FIRST ITERATION.

          IF (JIT.EQ.1) THEN
            DO JLON=KIDIA,KFDIA
              ZQSAT5(JLON,JLEV)=ZQWI5(JLON)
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

! The same but for trajectory
! ---------------------------
! ZFPT5     : TOTAL PRECIPITATION FLUX AT THE LAYER.


      DO JLON=KIDIA,KFDIA
        PFPLSL5(JLON,KTDIA-1)=0.
        PFPLSL(JLON,KTDIA-1)=0.
        PFPLSN5(JLON,KTDIA-1)=0.
        PFPLSN(JLON,KTDIA-1)=0.
        ZFPT5(JLON,KTDIA)=0.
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

! ZDQ       : CORRECTION OF Q TO REACH THE SATURATION BALANCE.

! The same but for trajectory
! ---------------------------
! ZDQ5      : CORRECTION OF Q TO REACH THE SATURATION BALANCE.


! - TEMPORARY 2D (1:KLEV) .

! ZPOID     : DP/(RG*DT) FOR A GIVEN LEVEL AND A GIVEN TIME STEP.

! The same but for trajectory
! ---------------------------
! ZPOID5    : DP/(RG*DT) FOR A GIVEN LEVEL AND A GIVEN TIME STEP.

        DO JLON=KIDIA,KFDIA
          IF (JLEV.EQ.KTDIA) THEN
            ZFPT5(JLON,JLEV)=0.
            ZFPT(JLON,JLEV)=0.
          ELSE
            ZPOID5(JLON,JLEV)=PDELP5(JLON,JLEV)*ZGDTI
            ZPOID(JLON,JLEV)=PDELP(JLON,JLEV)*ZGDTI

            ZDQ5(JLON)=ZPQW5(JLON,JLEV)-PQ5(JLON,JLEV)
            ZDQ(JLON)=ZPQW(JLON,JLEV)-PQ(JLON,JLEV)

            ZFPT5(JLON,JLEV)=MAX(0.
     &       ,ZFPT5(JLON,JLEV-1)-ZPOID5(JLON,JLEV)
     &       *ZDQ5(JLON))
            ZFPT(JLON,JLEV)=
     &       CVMGT(ZFPT(JLON,JLEV-1)-ZPOID5(JLON,JLEV)
     &       *ZDQ(JLON)-ZPOID(JLON,JLEV)*ZDQ5(JLON)
     &       ,0.
     &       ,(ZFPT5(JLON,JLEV-1)-ZPOID5(JLON,JLEV)*ZDQ5(JLON)).GT.0)
          ENDIF
        ENDDO
      ENDDO

      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA

!     SOME SMOOTHING IF IT IS REQUIRED

          IF (LSMOOTHA) THEN     
            IF (ZFPT5(JLON,JLEV).GT.0.)THEN
              ZNEGAT=-4.E-05
              ZNLCURV=7.E+04
              ZNLMINQ=0.

              ZFPT5(JLON,JLEV)=ZNEGAT+ZFPT5(JLON,JLEV)
              ZFPT(JLON,JLEV)=ZFPT(JLON,JLEV)

              ZQ5=ZNLCURV*(ZFPT5(JLON,JLEV)-ZNLMINQ)
              IF (ZQ5.GT.17.) THEN     
                ZFPT5(JLON,JLEV)=ZFPT5(JLON,JLEV)
                ZFPT(JLON,JLEV)=ZFPT(JLON,JLEV)
              ELSEIF (ZQ5.LT.-17.) THEN
                ZFPT5(JLON,JLEV)=ZNLMINQ 
                ZFPT(JLON,JLEV)=0.
              ELSE
                ZABS5=ABS(ZQ5)
                ZLOG2COSH5=ZABS5+LOG(1.+EXP(-ZABS5-ZABS5))
                ZFPT5(JLON,JLEV)=0.5*(ZLOG2COSH5/ZNLCURV
     &           +ZFPT5(JLON,JLEV)+ZNLMINQ) 
                ZFPT(JLON,JLEV)=0.5*(TANH(ZQ5)+1.0)
     &           *ZFPT(JLON,JLEV)
              ENDIF        
            ENDIF
          ENDIF

!     SWAP AT THE END OF THE LAYER'S COMPUTATIONS AND FLUX VALUES.

          IF (PT5(JLON,JLEV).GT.RTT) THEN
            PFPLSL5(JLON,JLEV)=ZFPT5(JLON,JLEV)
            PFPLSL(JLON,JLEV)=ZFPT(JLON,JLEV)         

            PFPLSN5(JLON,JLEV)=0.
            PFPLSN(JLON,JLEV)=0.
          ELSE
            PFPLSL5(JLON,JLEV)=0.
            PFPLSL(JLON,JLEV)=0.

            PFPLSN5(JLON,JLEV)=ZFPT5(JLON,JLEV)
            PFPLSN(JLON,JLEV)=ZFPT(JLON,JLEV)
          ENDIF

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ACQWLSRTL
