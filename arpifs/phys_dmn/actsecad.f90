      SUBROUTINE ACTSECAD ( KIDIA,KFDIA,KLON,KTDIA,KLEV,
!-----------------------------------------------------------------------
! - INPUT  2D .
     &                 PAPHI5,PAPHIF5,PAPRS5,PAPRSF5,PQ5,PT5,PU5,PV5,
     &                 PAPHI,PAPHIF,PAPRS,PAPRSF,PQ,PT,PU,PV,
! - INPUT  1D .
     &                 PQS,PTS,PGZ0,
! - OUTPUT 2D .
     &                 PKTROV5,PKUROV5,PXTROV5,PXUROV5,
     &                 PKTROV,PKUROV,PXTROV,PXUROV,
! - OUTPUT 1D .
     &                 PCDROV5,PCHROV5,PXDROV5,PXHROV5,
     &                 PCDROV,PCHROV,PXDROV,PXHROV,
! - LOCK ARGUMENTS .
     &                 CDLOCK)

!**** *ACTSECAD* - ADJOINT COMPUTATION OF VERTICAL TURBULENT
!                  AND SURFACE EXCHANGE COEFFICIENTS.

!     Subject.
!     --------
!     Adjoint computation of:
!     - COMPUTATION OF VERTICAL TURBULENT EXCHANGE COEFFICIENTS
!       (DIMENSION (DP/(G*DT)) AND OF STATIC STABILITY (DIMENSION
!       (U/DP)**2), AS WELL AS OF THE "ANTI-FIBRILLATION" AMPLIFICATION
!       FACTORS OF THE FORMERS .
!     - COMPUTATION OF SURFACE EXCHANGE COEFFICIENTS PLUS THEIR
!       AMPLIFICATION FACTOR IF "ANTI-FIBRILLATION" IS ACTIVATED .

!**   Interface.
!     ----------
!        *CALL* *ACTSECAD*

!-----------------------------------------------------------------------

! -   ARGUMENTS FOR INPUT
!     -------------------

! - DIMENSIONAL PARAMETERS OF PHYSICS.

! KIDIA      : START OF HORIZONTAL LOOP (IST in CPG)
! KFDIA      : END OF HORIZONTAL LOOP.
! KLON       : HORIZONTAL DIMENSION.
! KTDIA      : START OF THE VERTICAL LOOP IN THE PHYSICS (1 IN GENERAL)
! KLEV       : END OF VERTICAL LOOP IN THE PHYSICS (1 IN GENERAL)

! - THE NAME OF THE PHYSICAL VARIABLES.

! PAPHI      : GEOPOTENTIAL ON HALF LEVELS.
! PAPRS      : PRESSURE ON HALF LEVELS.

! The same but for trajectory
! ---------------------------
! PAPHI5     : GEOPOTENTIAL ON HALF LEVELS.
! PAPRS5     : PRESSURE ON HALF LEVELS.

! - 2D (1:KLEV) .

! PAPHIF     : GEOPOTENTIAL ON FULL LEVELS.
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOR.
! PT         : TEMPERATURE.
! PU         : X - COMPONENT OF WIND.
! PV         : Y - COMPONENT OF WIND.

! The same but for trajectory
! ---------------------------
! PAPHIF5    : GEOPOTENTIAL ON FULL LEVELS.
! PQ5        : SPECIFIC HUMIDITY OF WATER VAPOR.
! PT5        : TEMPERATURE.
! PU5        : X - COMPONENT OF WIND.
! PV5        : Y - COMPONENT OF WIND.

! - 1D (PROGNOSTIC) .

! PTP        : DEEP LAYER TEMPERATURE.
!     (KCSS)
! PTS        : SURFACE TEMPERATURE.
! PQS        : SURFACE SPECIFIC HUMIDITY

! - 1D (GEOGRAPHIC) .

! PGZ0       : GRAVITY * ROUGHNESS LENGTH.


!-----------------------------------------------------------------------

! -   ARGUMENTS FOR OUTPUT.
!     ---------------------

! - 2D (0:KLEV) .

! PKTROV     : VERTICAL EXCHANGE COEFFICIENT OF T AND Q IN KG/(M*M*S).
! PKUROV     : VERTICAL EXCHANGE COEFFICIENT OF U AND V IN KG/(M*M*S).
! PXTROV     : "ANTI-FIBRILLATION" MULTIPLICATOR OF PKTROV.
! PXUROV     : "ANTI-FIBRILLATION" MULTIPLICATOR OF PKUROV.

! The same but for trajectory
! ---------------------------
! PKTROV5    : VERTICAL EXCHANGE COEFFICIENT OF T AND Q IN KG/(M*M*S).
! PKUROV5    : VERTICAL EXCHANGE COEFFICIENT OF U AND V IN KG/(M*M*S).
! PXTROV5    : "ANTI-FIBRILLATION" MULTIPLICATOR OF PKTROV.
! PXUROV5    : "ANTI-FIBRILLATION" MULTIPLICATOR OF PKUROV.

! - 1D (DIAGNOSTIC) .

! PCDROV     : PCD RENORME EN DENSITE FOIS VITESSE.
! PCHROV     : PCH RENORME EN DENSITE FOIS VITESSE.
! PXDROV     : "ANTI-FIBRILLATION" MULTIPLICATOR OF PCDROV.
! PXHROV     : "ANTI-FIBRILLATION" MULTIPLICATOR OF PCHROV.

! The same but for trajectory
! ---------------------------
! PCDROV5    : PCD RENORME EN DENSITE FOIS VITESSE.
! PCHROV5    : PCH RENORME EN DENSITE FOIS VITESSE.
! PXDROV5    : "ANTI-FIBRILLATION" MULTIPLICATOR OF PCDROV.
! PXHROV5    : "ANTI-FIBRILLATION" MULTIPLICATOR OF PCHROV.

!-----------------------------------------------------------------------

! -   IMPLICIT ARGUMENTS.
!     -------------------

! COMMON/YOMPHY /
! COMMON/YOMCST /
! COMMON/YOMPHY0/
! COMMON/YOMPHY1/
! COMMON/FCTTRM /
! COMMON/FCTTRMAD/

!-----------------------------------------------------------------------

!     Externals.
!     ----------

!     Methode.
!     --------

!     Authors
!     -------
!        95-10, M.Janiskova

!     Modifications.
!     --------------
!        97-08, introduce CDLOCK - J.M. Piriou.
!        97-11, modified smoothing - M. Janiskova

!-----------------------------------------------------------------------



      USE YOMPHY   , ONLY : LCVPP    ,LNEIGE
      USE YOMCST   , ONLY : RG       ,RD       ,RV       ,RCPD     ,
     &            RCPV     ,RKAPPA   ,RETV     ,RCW      ,RCS      ,
     &            RLVTT    ,RLSTT    ,RTT      ,RALPW    ,RBETW    ,
     &            RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,RALPD    ,
     &            RBETD    ,RGAMD
      USE YOMPHY0  , ONLY : ALMAV    ,BEDIFV   ,EDB      ,EDC      ,
     &            EDD      ,UHDIFV   ,USURIC   ,VKARMN
      USE YOMPHY1  , ONLY : ALRCN1   ,ALRCN2   ,WSMX
      USE YOMPHY2  , ONLY : TSPHY    ,XMULAF
      USE YOMSIMPHL, ONLY : LSMOOTHA

      IMPLICIT LOGICAL (L)


      CHARACTER*7 CDLOCK
      REAL PAPHI(KLON,0:KLEV),PAPRS(KLON,0:KLEV),PKTROV(KLON,0:KLEV)
     &    ,PKUROV(KLON,0:KLEV),PXTROV(KLON,0:KLEV),PXUROV(KLON,0:KLEV)
     &    ,PAPHIF(KLON,KLEV),PAPRSF(KLON,KLEV),PQ(KLON,KLEV)
     &    ,PT(KLON,KLEV),PU(KLON,KLEV),PV(KLON,KLEV)
      REAL PQS(KLON),PXDROV(KLON),PXHROV(KLON),PGZ0(KLON)
     &    ,PTS(KLON),PCDROV(KLON),PCHROV(KLON)

      REAL ZLSCPE(KLON,KLEV),ZQSAT(KLON,KLEV),ZLH(KLON,KLEV)
     &    ,ZR(KLON,KLEV)
      REAL ZCDNH(KLON),ZDPHI(KLON),ZRTI(KLON),ZSTA(KLON)
     &    ,ZU(KLON),ZWSMX(KLON),ZRS(KLON),ZSTAB(KLON)
     &    ,ZCP(KLON),ZPCD(KLON),ZPCDN(KLON),ZPCH(KLON),ZSTAC(KLON)
     &    ,ZSTAO(KLON)

      REAL PAPHI5(KLON,0:KLEV),PAPRS5(KLON,0:KLEV)
     &    ,PKTROV5(KLON,0:KLEV),PKUROV5(KLON,0:KLEV)
     &    ,PXTROV5(KLON,0:KLEV),PXUROV5(KLON,0:KLEV)
     &    ,PXTROV15(KLON,0:KLEV),PXUROV15(KLON,0:KLEV)
     &    ,PAPHIF5(KLON,KLEV),PAPRSF5(KLON,KLEV),PQ5(KLON,KLEV)
     &    ,PT5(KLON,KLEV),PU5(KLON,KLEV),PV5(KLON,KLEV)
      REAL PXDROV5(KLON),PXHROV5(KLON),PCDROV5(KLON),PCHROV5(KLON)
     &    ,PXDROV15(KLON),PXHROV15(KLON)

      REAL ZLOS5(KLON,KLEV,2),ZLOI5(KLON,KLEV,2)
      REAL ZLSCPE5(KLON,KLEV),ZQSAT5(KLON,KLEV),ZLH5(KLON,KLEV)
     &    ,ZR5(KLON,KLEV),ZEW15(KLON,KLEV),ZESP15(KLON,KLEV)
     &    ,ZCP5(KLON,KLEV),ZDPHI5(KLON,KLEV),ZRTI5(KLON,KLEV)
     &    ,ZSTA5(KLON,KLEV),ZU5(KLON,KLEV),ZCIS5(KLON,KLEV)
     &    ,ZDS5(KLON,KLEV),ZRI5(KLON,KLEV),ZST5(KLON,KLEV)
     &    ,ZSU5(KLON,KLEV),ZIT5(KLON,KLEV),ZAT5(KLON,KLEV)
     &    ,ZAU5(KLON,KLEV),ZBE5(KLON,KLEV),ZGA5(KLON,KLEV)
     &    ,ZD15(KLON,KLEV),ZD25(KLON,KLEV),ZDE5(KLON,KLEV)
     &    ,ZZ5(KLON,KLEV),ZPFD5(KLON,KLEV),ZGLMU25(KLON,KLEV)
     &    ,ZGLMT25(KLON,KLEV),ZCK5(KLON,KLEV),ZDTETA5(KLON,KLEV)
     &    ,ZAUX5(KLON,KLEV),ZDI5(KLON,KLEV),ZZZ5(KLON,KLEV)
     &    ,ZZB5(KLON,KLEV),ZZC5(KLON,KLEV),ZZD5(KLON,KLEV)
     &    ,ZIU5(KLON,KLEV),ZSTAC5(KLON,KLEV),ZRIS5(KLON,KLEV)
     &    ,ZSTAO5(KLON,KLEV)
      REAL ZCDNH5(KLON),ZSTAB5(KLON),ZPCD5(KLON),ZPCDN5(KLON)
     &    ,ZPCH5(KLON),ZRZD5(KLON),ZRZH5(KLON),ZCD5(KLON)
     &    ,ZCH5(KLON),ZDID5(KLON),ZDIH5(KLON),ZCKD5(KLON)
     &    ,ZCKH5(KLON),ZDIDP5(KLON),ZDIHP5(KLON)
      REAL ZRIN5(KLON,KLEV)

#include "fcttrm.h"
#include "fcttrmad.h"

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF(CDLOCK.NE.'TSECAD ') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')


!*
!     ------------------------------------------------------------------
!     I - AUXILIARY CONSTANTS.


      ZCPVMD=RCPV-RCPD
      ZRVMD=RV-RD

!*
!     ------------------------------------------------------------------
!     II - COMPUTATION OF DERIVED PARAMETERS AND SECURITY CONSTANT (FOR
!     THE SQUARE OF THE WIND SHEAR).


      Z2B=2.*EDB
      Z3B=3.*EDB
      Z3BC=3.*EDB*EDC
      Z3BCF=EDB*EDC*VKARMN**2/SQRT(3.)
      ZRLTLU=SQRT(1.5*EDD)
      ZDIFV=UHDIFV/(RG*VKARMN)

      LLAFGD=XMULAF.NE.0.

      ZEPS1=1.E-04

!*
!     ----------------------------------------------------------------
!     0. 3 - Computation of specific humidity of saturation and
!     effective ratio of L and Cp for condensation/evaporation
!     Computation of gass constant for air

! For trajectory
! ---------------
! - TEMPORARY(S) 2D (1:KLEV) .

! ZLH5      : LATENT HEAT
! ZQSAT5    : SPECIFIC HUMIDITY OF SATURATION
! ZLSCPE5   : EFFECTIVE RATIO OF L AND Cp FOR CONDENSATION/EVAPORATION
! ZR5      : GASS CONSTANT FOR AIR

! - TEMPORARY 2D

! ZCP5      : VALUE OF ATMOSPHERIC Cp



      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA

          ZCP5(JLON,JLEV)=RCPD*(1.-PQ5(JLON,JLEV))+RCPV*PQ5(JLON,JLEV)
          ZR5(JLON,JLEV)=RD*(1.-PQ5(JLON,JLEV))+RV*PQ5(JLON,JLEV)

!     SNOW OPTION DEPENDENT COMPUTATIONS.

          IF (LNEIGE) THEN
            ZDELTA=MAX(0.,SIGN(1.,RTT-PT5(JLON,JLEV)))
          ELSE
            ZDELTA=0.
          ENDIF

!     Call to the defined function to compute Lh.

          ZLH5(JLON,JLEV)= FOLH (PT5(JLON,JLEV),ZDELTA)

!     Computation of effective ratio of L and Cp for cond./evap.

          ZLSCPE5(JLON,JLEV)=ZLH5(JLON,JLEV)/ZCP5(JLON,JLEV)

!     Computation of Qsat(PT)

          ZEW15(JLON,JLEV)= FOEW (PT5(JLON,JLEV),ZDELTA)
          ZESP15(JLON,JLEV)=ZEW15(JLON,JLEV)/PAPRSF5(JLON,JLEV)
          ZQSAT5(JLON,JLEV)= FOQS (ZESP15(JLON,JLEV))

        ENDDO
      ENDDO

!*
!     ------------------------------------------------------------------
!     0. 4 - Computation of surface exchange coefficients plus their
!     amplification factor if "anti-fibrillation" is activated .

!*
!           Going to geopotential for constants relative to roughness
!     length in case of snow cover.


      Z0CR=RG*ALRCN1
      Z0CRIW=1./(RG*ALRCN2)

!*
!          Computation of the thickness of the SBL (in geopotential).

! For trajectory
! --------------
! - TEMPORARY(S) 2D .

! ZDPHI5    : GEOPOTENTIAL THICKNESS OF THE SURFACE LEVEL.


      DO JLON=KIDIA,KFDIA
        ZDPHI5(JLON,KLEV)=PAPHIF5(JLON,KLEV)-PAPHI5(JLON,KLEV)
      ENDDO

!*
!         Setting to a constant value the maximum content of the
!     surface water reservoir (hyper-simplified soil physics).

! - TEMPORARY(S) 1D .

! ZWSMX     : MAXIMUM CONTENT OF THE SURFACE RESERVOIR.

      DO JLON=KIDIA,KFDIA
        ZWSMX(JLON)=WSMX
      ENDDO

!*
!          Effective calculations of the surface characteristics.

! - TEMPORARY(S) 1D .

! ZRS       : GASS CONSTANT FOR AIR AT THE SURFACE.

! For the trajectory
! -------------------
! ZPCDN5    : EXCHANGE COEF. AT SURFACE LEVEL IN NEUTRAL CONDITION.


      DO JLON=KIDIA,KFDIA

        ZRS(JLON)=RD+ZRVMD*PQS(JLON)

!     Geometric calculations.

        ZRZD5(JLON)=1.+ZDPHI5(JLON,KLEV)/PGZ0(JLON)
        ZPCDN5(JLON)=(VKARMN/LOG(ZRZD5(JLON)))**2

!     Preliminary computations necessary for the determination of
!     exchange coefficients Cd and Ch

! For trajectory
! --------------
! ZCDNH5    : NEUTRAL SURFACE THERMAL EXCHANGE COEFFICIENT.

        ZRZH5(JLON)=ZRZD5(JLON)
        ZCDNH5(JLON)=ZPCDN5(JLON)

        ZCD5(JLON)=1.
        ZCH5(JLON)=1.

!     Wind shear.

! For trajectory
! ---------------

! - TEMPORARY(S) 1D .
! ZPCD5     : EXCHANGE COEFFICIENT AT SURFACE LEVEL FOR U AND V.

! - TEMPORARY 2D
! ZU5    : SURFACE WIND SPEED.

        ZCIS5(JLON,KLEV)=MAX(ZEPS1,PU5(JLON,KLEV)**2+PV5(JLON,KLEV)**2)
        ZU5(JLON,KLEV)=SQRT(ZCIS5(JLON,KLEV))

!     Stability computation.

! For trajectory
! ---------------
! - TEMPORARY(S) 2D.

! ZRTI5    : INVERSE OF R*T.
! ZSTA5     : APPROXIMATION OF DELTA(PHI)*DELTA(LN(THETA)).

        ZRTI5(JLON,KLEV)=2./(ZR5(JLON,KLEV)*PT5(JLON,KLEV)
     &   +RKAPPA*ZDPHI5(JLON,KLEV)+ZRS(JLON)*PTS(JLON))

        ZSTAO5(JLON,KLEV)=ZDPHI5(JLON,KLEV)*(ZR5(JLON,KLEV)
     &   *PT5(JLON,KLEV)
     &   +RKAPPA*ZDPHI5(JLON,KLEV)-ZRS(JLON)*PTS(JLON))
     &   *ZRTI5(JLON,KLEV)
        ZSTA5(JLON,KLEV)=ZSTAO5(JLON,KLEV)/(1.+MAX(0.,ZSTAO5(JLON,KLEV))
     &   *USURIC/ZCIS5(JLON,KLEV))
        ZRIN5(JLON,KLEV)=ZSTA5(JLON,KLEV)/ZCIS5(JLON,KLEV)
        ZSTAB5(JLON)=MAX(0.,SIGN(1.,ZSTA5(JLON,KLEV)))

        ZSTAC5(JLON,KLEV)=ABS(ZSTA5(JLON,KLEV))

!     Common computations for momentum and energy.

        ZDS5(JLON,KLEV)=SQRT(ZCIS5(JLON,KLEV)+EDD*ZSTAC5(JLON,KLEV))

        ZDIDP5(JLON)=ZU5(JLON,KLEV)+ZCD5(JLON)*Z3BC*ZPCDN5(JLON)
     &   *SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON))
        ZDID5(JLON)=1./ZDIDP5(JLON)

        ZDIHP5(JLON)=ZU5(JLON,KLEV)+ZCH5(JLON)*Z3BC*ZCDNH5(JLON)
     &   *SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON))
        ZDIH5(JLON)=1./ZDIHP5(JLON)

!     Computations for momentum of Cd and of its product by density
!     time wind speed.

        ZLOS5(JLON,KLEV,1)=ZCIS5(JLON,KLEV)*ZDS5(JLON,KLEV)
     &   /(ZU5(JLON,KLEV)*ZDS5(JLON,KLEV)
     &   +Z2B*ZSTAC5(JLON,KLEV))
        ZLOI5(JLON,KLEV,1)=ZU5(JLON,KLEV)
     &   -Z2B*ZSTA5(JLON,KLEV)*ZDID5(JLON)

        ZPCD5(JLON)=(ZLOI5(JLON,KLEV,1)
     &   +ZSTAB5(JLON)*(ZLOS5(JLON,KLEV,1)-ZLOI5(JLON,KLEV,1)))
     &   *ZPCDN5(JLON)/ZU5(JLON,KLEV)

!     The same for tempereture and humidity.

        ZLOS5(JLON,KLEV,2)=ZCIS5(JLON,KLEV)**2/(ZU5(JLON,KLEV)
     &   *ZCIS5(JLON,KLEV)
     &   +Z3B*ZSTAC5(JLON,KLEV)*ZDS5(JLON,KLEV))
        ZLOI5(JLON,KLEV,2)=ZU5(JLON,KLEV)
     &   -Z3B*ZSTA5(JLON,KLEV)*ZDIH5(JLON)

        ZPCH5(JLON)=(ZLOI5(JLON,KLEV,2)
     &   +ZSTAB5(JLON)*(ZLOS5(JLON,KLEV,2)-ZLOI5(JLON,KLEV,2)))
     &   *ZCDNH5(JLON)/ZU5(JLON,KLEV)

        PXDROV15(JLON)=1.
        PXHROV15(JLON)=1.

!     Anti-fibrillation "Girard-Delage" computation.

        IF (LLAFGD) THEN
          ZRI5(JLON,KLEV)=ZSTAC5(JLON,KLEV)/ZCIS5(JLON,KLEV)
          ZST5(JLON,KLEV)=-3.*EDB*ZRI5(JLON,KLEV)
     &     *(1.+1.5*EDD*ZRI5(JLON,KLEV))
     &     /(SQRT(1.+EDD*ZRI5(JLON,KLEV))
     &     +3.*EDB*ZRI5(JLON,KLEV)*(1.+EDD*ZRI5(JLON,KLEV)))
     &     *(1.-ZRI5(JLON,KLEV)*USURIC)
          ZSU5(JLON,KLEV)=-2.*EDB*ZRI5(JLON,KLEV)
     &     *(1.+0.5*EDD*ZRI5(JLON,KLEV))
     &     /((SQRT(1.+EDD*ZRI5(JLON,KLEV))
     &     +2.*EDB*ZRI5(JLON,KLEV))*(1.+EDD*ZRI5(JLON,KLEV)))
     &     *(1.-ZRI5(JLON,KLEV)*USURIC)

          ZCKD5(JLON)=ZCD5(JLON)*Z3BC*ZPCDN5(JLON)*SQRT(ZRZH5(JLON))
          ZCKH5(JLON)=ZCH5(JLON)*Z3BC*ZCDNH5(JLON)*SQRT(ZRZH5(JLON))

          ZRIS5(JLON,KLEV)=SQRT(MAX(ZEPS1,ZRI5(JLON,KLEV)))
          ZIT5(JLON,KLEV)=3.*EDB*ZRI5(JLON,KLEV)
     &     *(1.+0.5*ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     /((1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV)
     &     +3.*EDB*ZRI5(JLON,KLEV)))
          ZIU5(JLON,KLEV)=2.*EDB*ZRI5(JLON,KLEV)
     &     *(1.+0.5*ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     /((1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV)
     &     +2.*EDB*ZRI5(JLON,KLEV)))

          ZAT5(JLON,KLEV)=ZIT5(JLON,KLEV)
     &     +ZSTAB5(JLON)*(ZST5(JLON,KLEV)-ZIT5(JLON,KLEV))
          ZAU5(JLON,KLEV)=ZIU5(JLON,KLEV)
     &     +ZSTAB5(JLON)*(ZSU5(JLON,KLEV)-ZIU5(JLON,KLEV))

          ZBE5(JLON,KLEV)=3.+ZAT5(JLON,KLEV)-2.*ZAU5(JLON,KLEV)
          ZGA5(JLON,KLEV)=2.+2.*ZAT5(JLON,KLEV)-3.*ZAU5(JLON,KLEV)

          ZD15(JLON,KLEV)=0.5*ZBE5(JLON,KLEV)
     &     +SQRT(ABS(0.25*ZBE5(JLON,KLEV)*ZBE5(JLON,KLEV)
     &     -ZGA5(JLON,KLEV)))
          ZD25(JLON,KLEV)=2.*ZGA5(JLON,KLEV)/ZBE5(JLON,KLEV)
          ZDE5(JLON,KLEV)=ZD25(JLON,KLEV)
     &     +(ZD15(JLON,KLEV)-ZD25(JLON,KLEV))
     &     *MAX(0.,SIGN(1.,0.25*ZBE5(JLON,KLEV)*ZBE5(JLON,KLEV)
     &     -ZGA5(JLON,KLEV)))

          PXDROV5(JLON)=MAX(PXDROV15(JLON),XMULAF*0.5*ZDE5(JLON,KLEV))
          PXHROV5(JLON)=MAX(PXHROV15(JLON),XMULAF*0.5*ZDE5(JLON,KLEV))
        ENDIF

      ENDDO

      DO JLON=KIDIA,KFDIA

!     Computation of the exchange coefficients multiplied by density
!     and wind speed.

        PCDROV5(JLON)=ZPCD5(JLON)*ZU5(JLON,KLEV)*PAPRS5(JLON,KLEV)
     &   *ZRTI5(JLON,KLEV)

        PCHROV5(JLON)=ZPCH5(JLON)*ZU5(JLON,KLEV)*PAPRS5(JLON,KLEV)
     &   *ZRTI5(JLON,KLEV)
      ENDDO

!*
!     ------------------------------------------------------------------
!     0. 5 - Computation of vertical exchange coefficients,
!     as well as of the "anti-fibrillation" amplification
!     factors of the formers .

!*
!          Going to geopotential for asymptotic mixing lengths.


      ZGLU=RG*ALMAV
      ZGLT=ZGLU*ZRLTLU

!*
!           Passive loop on vertical levels.


      DO JLEV=KTDIA,KLEV-1

!*
!          Effective calculations.


        DO JLON=KIDIA,KFDIA

!     Geometric computations, the multiplying factor ZPFD (potentially
!     different of 1) for the diffusion's vertical profile depends upon
!     the choice of UHDIFV and BEDIFV.

          ZZ5(JLON,JLEV)=VKARMN*(0.5*(PAPHIF5(JLON,JLEV)
     &     +PAPHIF5(JLON,JLEV+1))-PAPHI5(JLON,KLEV)+PGZ0(JLON))
          ZPFD5(JLON,JLEV)=MAX(0.,BEDIFV+(1.-BEDIFV)
     &     /(1.+(ZDIFV*ZZ5(JLON,JLEV))**2))

          ZGLMU25(JLON,JLEV)=(ZZ5(JLON,JLEV)*ZGLU*ZPFD5(JLON,JLEV)
     &     /(ZGLU+ZZ5(JLON,JLEV)))**2
          ZGLMT25(JLON,JLEV)=(ZZ5(JLON,JLEV)*ZGLT*ZPFD5(JLON,JLEV)
     &     /(ZGLT+ZZ5(JLON,JLEV)))**2

          ZCK5(JLON,JLEV)=Z3BCF*(ZGLT*ZPFD5(JLON,JLEV)
     &     /(ZGLT+ZZ5(JLON,JLEV)))**2
          ZDPHI5(JLON,JLEV)=PAPHIF5(JLON,JLEV)-PAPHIF5(JLON,JLEV+1)

!     Wind shear.

          ZCIS5(JLON,JLEV)=MAX(ZEPS1,(PU5(JLON,JLEV)-PU5(JLON,JLEV+1))**
     &     2
     &     +(PV5(JLON,JLEV)-PV5(JLON,JLEV+1))**2)
          ZU5(JLON,JLEV)=SQRT(ZCIS5(JLON,JLEV))

!     Preliminary stability computation.

          ZDTETA5(JLON,JLEV)=ZR5(JLON,JLEV)*PT5(JLON,JLEV)
     &     -ZR5(JLON,JLEV+1)*PT5(JLON,JLEV+1)
     &     +RKAPPA*ZDPHI5(JLON,JLEV)

!     Correction for shallow convection (optional).

          IF (LCVPP) THEN
            ZAUX5(JLON,JLEV)=MIN(0.,PQ5(JLON,JLEV)-ZQSAT5(JLON,JLEV)
     &       -PQ5(JLON,JLEV+1)
     &       +ZQSAT5(JLON,JLEV+1))*(0.5*(ZLSCPE5(JLON,JLEV)
     &       +ZLSCPE5(JLON,JLEV+1)))*MAX(0.,SIGN(1.,RD
     &       *(PQ5(JLON,JLEV+1)-PQ5(JLON,JLEV)+(ZQSAT5(JLON,JLEV)
     &       -ZQSAT5(JLON,JLEV+1))*PAPRS5(JLON,JLEV)
     &       /PAPRS5(JLON,KLEV))*(0.5*(ZLSCPE5(JLON,JLEV)
     &       +ZLSCPE5(JLON,JLEV+1)))-ZDTETA5(JLON,JLEV)))
            ZZB5(JLON,JLEV)=SIGN(1.,RD
     &       *(PQ5(JLON,JLEV+1)-PQ5(JLON,JLEV)+(ZQSAT5(JLON,JLEV)
     &       -ZQSAT5(JLON,JLEV+1))*PAPRS5(JLON,JLEV)
     &       /PAPRS5(JLON,KLEV))*(0.5*(ZLSCPE5(JLON,JLEV)
     &       +ZLSCPE5(JLON,JLEV+1)))-ZDTETA5(JLON,JLEV))

            ZZC5(JLON,JLEV)=PQ5(JLON,JLEV)-ZQSAT5(JLON,JLEV)
     &       -PQ5(JLON,JLEV+1)+ZQSAT5(JLON,JLEV+1)
            IF (ZZC5(JLON,JLEV).LT.0) THEN
              ZZD5(JLON,JLEV)=ZZC5(JLON,JLEV)
            ELSE
              ZZD5(JLON,JLEV)=0.
            ENDIF

          ELSE
            ZAUX5(JLON,JLEV)=0.
          ENDIF

!     Stability computation.

          ZRTI5(JLON,JLEV)=2./(ZR5(JLON,JLEV)*PT5(JLON,JLEV)
     &     +ZR5(JLON,JLEV+1)*PT5(JLON,JLEV+1))
          ZSTAO5(JLON,JLEV)=ZDPHI5(JLON,JLEV)
     &     *(ZDTETA5(JLON,JLEV)+RD*ZAUX5(JLON,JLEV))*ZRTI5(JLON,JLEV)
          ZSTA5(JLON,JLEV)=ZSTAO5(JLON,JLEV)/(1.+MAX(0.,ZSTAO5(JLON,
     &     JLEV))
     &     *USURIC/ZCIS5(JLON,JLEV))

          ZRIN5(JLON,JLEV)=ZSTA5(JLON,JLEV)/ZCIS5(JLON,JLEV)
          ZIS=MAX(0.,SIGN(1.,ZSTA5(JLON,JLEV)))

          ZSTAC5(JLON,JLEV)=ABS(ZSTA5(JLON,JLEV))

!     Common computations for momentum and energy.

          ZDS5(JLON,JLEV)=SQRT(ZCIS5(JLON,JLEV)+EDD*ZSTAC5(JLON,JLEV))

!     Computations for the wind components.

          ZLOS5(JLON,JLEV,1)=ZCIS5(JLON,JLEV)*ZDS5(JLON,JLEV)
     &     /(ZU5(JLON,JLEV)*ZDS5(JLON,JLEV)
     &     +Z2B*ZSTAC5(JLON,JLEV))
          ZLOI5(JLON,JLEV,1)=ZU5(JLON,JLEV)-Z2B*ZSTA5(JLON,JLEV)
     &     /(ZU5(JLON,JLEV)+ZCK5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV)))

          PKUROV5(JLON,JLEV)=(ZLOI5(JLON,JLEV,1)
     &     +ZIS*(ZLOS5(JLON,JLEV,1)-ZLOI5(JLON,JLEV,1)))
     &     *ZGLMU25(JLON,JLEV)*PAPRS5(JLON,JLEV)
     &     *ZRTI5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2

!     Computations for temperature and humidity.

          ZLOS5(JLON,JLEV,2)=ZCIS5(JLON,JLEV)**2
     &     /(ZU5(JLON,JLEV)*ZCIS5(JLON,JLEV)
     &     +Z3B*ZSTAC5(JLON,JLEV)*ZDS5(JLON,JLEV))
          ZLOI5(JLON,JLEV,2)=ZU5(JLON,JLEV)-Z3B*ZSTA5(JLON,JLEV)
     &     /(ZU5(JLON,JLEV)+ZCK5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV)))

          PKTROV5(JLON,JLEV)=(ZLOI5(JLON,JLEV,2)
     &     +ZIS*(ZLOS5(JLON,JLEV,2)-ZLOI5(JLON,JLEV,2)))
     &     *ZGLMT25(JLON,JLEV)*PAPRS5(JLON,JLEV)
     &     *ZRTI5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2

          PXUROV15(JLON,JLEV)=1.
          PXTROV15(JLON,JLEV)=1.

!     Anti-fibrillation "Girard-Delage" computation.

          IF (LLAFGD) THEN
            ZRI5(JLON,JLEV)=ZSTAC5(JLON,JLEV)/ZCIS5(JLON,JLEV)

            ZST5(JLON,JLEV)=-3.*EDB*ZRI5(JLON,JLEV)
     &       *(1.+1.5*EDD*ZRI5(JLON,JLEV))
     &       /(SQRT(1.+EDD*ZRI5(JLON,JLEV))
     &       +3.*EDB*ZRI5(JLON,JLEV)*(1.+EDD*ZRI5(JLON,JLEV)))
     &       *(1.-ZRI5(JLON,JLEV)*USURIC)
            ZSU5(JLON,JLEV)=-2.*EDB*ZRI5(JLON,JLEV)
     &       *(1.+0.5*EDD*ZRI5(JLON,JLEV))
     &       /((SQRT(1.+EDD*ZRI5(JLON,JLEV))
     &       +2.*EDB*ZRI5(JLON,JLEV))*(1.+EDD*ZRI5(JLON,JLEV)))
     &       *(1.-ZRI5(JLON,JLEV)*USURIC)

            ZRIS5(JLON,JLEV)=SQRT(MAX(ZEPS1,ZRI5(JLON,JLEV)))
            ZIT5(JLON,JLEV)=3.*EDB*ZRI5(JLON,JLEV)
     &       *(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +3.*EDB*ZRI5(JLON,JLEV)))
            ZIU5(JLON,JLEV)=2.*EDB*ZRI5(JLON,JLEV)
     &       *(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +2.*EDB*ZRI5(JLON,JLEV)))

            ZAT5(JLON,JLEV)=ZIT5(JLON,JLEV)
     &       +ZIS*(ZST5(JLON,JLEV)-ZIT5(JLON,JLEV))
            ZAU5(JLON,JLEV)=ZIU5(JLON,JLEV)
     &       +ZIS*(ZSU5(JLON,JLEV)-ZIU5(JLON,JLEV))

            ZBE5(JLON,JLEV)=3.+ZAT5(JLON,JLEV)-2.*ZAU5(JLON,JLEV)
            ZGA5(JLON,JLEV)=2.+2.*ZAT5(JLON,JLEV)-3.*ZAU5(JLON,JLEV)

            ZD15(JLON,JLEV)=0.5*ZBE5(JLON,JLEV)
     &       +SQRT(ABS(0.25*ZBE5(JLON,JLEV)
     &       *ZBE5(JLON,JLEV)-ZGA5(JLON,JLEV)))
            ZD25(JLON,JLEV)=2.*ZGA5(JLON,JLEV)/ZBE5(JLON,JLEV)
            ZDE5(JLON,JLEV)=ZD25(JLON,JLEV)
     &       +(ZD15(JLON,JLEV)-ZD25(JLON,JLEV))
     &       *MAX(0.,SIGN(1.,0.25*ZBE5(JLON,JLEV)
     &       *ZBE5(JLON,JLEV)-ZGA5(JLON,JLEV)))

            PXUROV5(JLON,JLEV)=MAX(PXUROV15(JLON,JLEV)
     &       ,XMULAF*0.5*ZDE5(JLON,JLEV))
            PXTROV5(JLON,JLEV)=MAX(PXTROV15(JLON,JLEV)
     &       ,XMULAF*0.5*ZDE5(JLON,JLEV))

          ENDIF

        ENDDO

!*
!         End of the vertical loop.

      ENDDO
!*

!     INITIALIZATION OF THE LOCAL VARIABLES

      DO JLON=KIDIA,KFDIA
        ZCDNH(JLON)=0.
        ZDPHI(JLON)=0.
        ZRTI(JLON)=0.
        ZSTA(JLON)=0.
        ZU(JLON)=0.
        ZRS(JLON)=0.
        ZSTAB(JLON)=0.
        ZCP(JLON)=0.
        ZPCD(JLON)=0.
        ZPCDN(JLON)=0.
        ZPCH(JLON)=0.
        ZWSMX(JLON)=0.
        ZSTAC(JLON)=0.
        ZSTAO(JLON)=0.
      ENDDO

      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA
          ZLSCPE(JLON,JLEV)=0.
          ZQSAT(JLON,JLEV)=0.
          ZLH(JLON,JLEV)=0.
          ZR(JLON,JLEV)=0.
        ENDDO
      ENDDO

      ZEW1=0.
      ZESP1=0.
      ZRZD=0.
      ZRZH=0.
      ZCD=0.
      ZCH=0.
      ZCIS=0.
      ZDS=0.
      ZDID=0.
      ZDIH=0.
      ZDIDP=0.
      ZDIHP=0.
      ZLOS=0.
      ZLOI=0.
      ZRI=0.
      ZST=0.
      ZSU=0.
      ZCKD=0.
      ZCKH=0.
      ZIT=0.
      ZIU=0.
      ZAT=0.
      ZAU=0.
      ZBE=0.
      ZGA=0.
      ZD1=0.
      ZD2=0.
      ZDE=0.
      ZZ=0.
      ZPFD=0.
      ZGLMU2=0.
      ZGLMT2=0.
      ZCK=0.
      ZDTETA=0.
      ZAUX=0.
      ZZB=0.
      ZZC=0.
      ZZD=0.
      ZDI=0.
      ZRIS=0.

!*
!     ------------------------------------------------------------------
!     V - COMPUTATION OF VERTICAL EXCHANGE COEFFICIENTS,
!     AS WELL AS OF THE "ANTI-FIBRILLATION" AMPLIFICATION
!     FACTORS OF THE FORMERS .

!*
!          GOING TO GEOPOTENTIAL FOR ASYMPTOTIC MIXING LENGTHS.


      ZGLU=RG*ALMAV
      ZGLT=ZGLU*ZRLTLU

!*
!           PASSIVE LOOP ON VERTICAL LEVELS.


      DO JLEV=KLEV-1,KTDIA,-1

!*
!          EFFECTIVE CALCULATIONS.


        DO JLON=KIDIA,KFDIA
          ZIS=MAX(0.,SIGN(1.,ZSTA5(JLON,JLEV)))


!     ANTI-FIBRILLATION "GIRARD-DELAGE" COMPUTATION.

          IF (LLAFGD) THEN
            IF ((XMULAF*0.5*ZDE5(JLON,JLEV)).GT.PXTROV15(JLON,JLEV)) 
     &       THEN
              ZDE=ZDE+XMULAF*0.5*PXTROV(JLON,JLEV)
              PXTROV(JLON,JLEV)=0.
            ELSE
              PXTROV(JLON,JLEV)=PXTROV(JLON,JLEV)
            ENDIF

            IF ((XMULAF*0.5*ZDE5(JLON,JLEV)).GT.PXUROV15(JLON,JLEV)) 
     &       THEN
              ZDE=ZDE+XMULAF*0.5*PXUROV(JLON,JLEV)
              PXUROV(JLON,JLEV)=0.
            ELSE
              PXUROV(JLON,JLEV)=PXUROV(JLON,JLEV)
            ENDIF

            ZZZDE=0.25*ZBE5(JLON,JLEV)*ZBE5(JLON,JLEV)-ZGA5(JLON,JLEV)
            IF (ZZZDE.LT.0.) THEN
              ZD2=ZD2+ZDE
              ZDE=0.
            ELSE
              ZD1=ZD1+ZDE
              ZDE=0.
            ENDIF

            ZGA=ZGA+(2./ZBE5(JLON,JLEV))*ZD2
            ZBE=ZBE-(2.*ZGA5(JLON,JLEV)/ZBE5(JLON,JLEV)**2)*ZD2
            ZD2=0.

            ZZZD=0.25*ZBE5(JLON,JLEV)*ZBE5(JLON,JLEV)-ZGA5(JLON,JLEV)
            IF (ZZZD.GT.0) THEN
              ZBE=ZBE+(0.5+0.25*ZBE5(JLON,JLEV)
     &         /SQRT(0.25*ZBE5(JLON,JLEV)*ZBE5(JLON,JLEV)
     &         -ZGA5(JLON,JLEV)))*ZD1
              ZGA=ZGA-(0.5/SQRT(0.25*ZBE5(JLON,JLEV)*ZBE5(JLON,JLEV)
     &         -ZGA5(JLON,JLEV)))*ZD1
              ZD1=0.
            ELSE
              ZBE=ZBE+(0.5-0.25*ZBE5(JLON,JLEV)
     &         /SQRT(-0.25*ZBE5(JLON,JLEV)*ZBE5(JLON,JLEV)
     &         +ZGA5(JLON,JLEV)))*ZD1
              ZGA=ZGA+(0.5/SQRT(-0.25*ZBE5(JLON,JLEV)*ZBE5(JLON,JLEV)
     &         +ZGA5(JLON,JLEV)))*ZD1
              ZD1=0.
            ENDIF

            ZAT=ZAT+2.*ZGA
            ZAU=ZAU-3.*ZGA
            ZGA=0.

            ZAT=ZAT+ZBE
            ZAU=ZAU-2.*ZBE
            ZBE=0.

            ZIU=ZIU+ZAU
            ZSU=ZSU+ZIS*ZAU
            ZIU=ZIU-ZIS*ZAU
            ZAU=0.

            ZIT=ZIT+ZAT
            ZST=ZST+ZIS*ZAT
            ZIT=ZIT-ZIS*ZAT
            ZAT=0.

            ZRI=ZRI+(2.*EDB*(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +2.*EDB*ZRI5(JLON,JLEV)))
     &       -4.*EDB*EDB*ZRI5(JLON,JLEV)
     &       *(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +2.*EDB*ZRI5(JLON,JLEV)))**2)*ZIU
            ZRIS=ZRIS+(EDB*ZRI5(JLON,JLEV)*ZCK5(JLON,JLEV)
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +2.*EDB*ZRI5(JLON,JLEV)))
     &       -2.*EDB*ZRI5(JLON,JLEV)*ZCK5(JLON,JLEV)
     &       *(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(2.+2.*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +2.*EDB*ZRI5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +2.*EDB*ZRI5(JLON,JLEV)))**2)*ZIU
            ZCK=ZCK+(EDB*ZRI5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +2.*EDB*ZRI5(JLON,JLEV)))
     &       -2.*EDB*ZRI5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       *(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(2.+2.*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +2.*EDB*ZRI5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +2.*EDB*ZRI5(JLON,JLEV)))**2)*ZIU
            ZIU=0.

            ZRI=ZRI+(3.*EDB*(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +3.*EDB*ZRI5(JLON,JLEV)))
     &       -9.*EDB*EDB*ZRI5(JLON,JLEV)
     &       *(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +3.*EDB*ZRI5(JLON,JLEV)))**2)*ZIT
            ZRIS=ZRIS+(1.5*EDB*ZRI5(JLON,JLEV)*ZCK5(JLON,JLEV)
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +3.*EDB*ZRI5(JLON,JLEV)))
     &       -3.*EDB*ZRI5(JLON,JLEV)*ZCK5(JLON,JLEV)
     &       *(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(2.+2.*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +3.*EDB*ZRI5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +3.*EDB*ZRI5(JLON,JLEV)))**2)*ZIT
            ZCK=ZCK+(1.5*EDB*ZRI5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +3.*EDB*ZRI5(JLON,JLEV)))
     &       -3.*EDB*ZRI5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       *(1.+0.5*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(2.+2.*ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +3.*EDB*ZRI5(JLON,JLEV))
     &       /((1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV))
     &       *(1.+ZCK5(JLON,JLEV)*ZRIS5(JLON,JLEV)
     &       +3.*EDB*ZRI5(JLON,JLEV)))**2)*ZIT
            ZIT=0.

            IF (ZRI5(JLON,JLEV).GT.ZEPS1) THEN
              ZRI=ZRI+(0.5/SQRT(ZRI5(JLON,JLEV)))*ZRIS
              ZRIS=0.
            ELSE
              ZRIS=0.
            ENDIF

            ZRI=ZRI+((-2.*EDB-2.*EDB*EDD*ZRI5(JLON,JLEV))
     &       /((SQRT(1.+EDD*ZRI5(JLON,JLEV))+2.*EDB*ZRI5(JLON,JLEV))
     &       *(1.+EDD*ZRI5(JLON,JLEV)))
     &       +(EDB*EDD*ZRI5(JLON,JLEV)*(1.+0.5*EDD*ZRI5(JLON,JLEV))
     &       *(1.+EDD*ZRI5(JLON,JLEV))/SQRT(1.+EDD*ZRI5(JLON,JLEV))
     &       +4*EDB**2*ZRI5(JLON,JLEV)*(1.+0.5*EDD*ZRI5(JLON,JLEV))
     &       *(1.+EDD*ZRI5(JLON,JLEV))
     &       +2*EDB*EDD*ZRI5(JLON,JLEV)*(1.+0.5*EDD*ZRI5(JLON,JLEV))
     &       *(SQRT(1.+EDD*ZRI5(JLON,JLEV))+2.*EDB*ZRI5(JLON,JLEV)))
     &       /((SQRT(1.+EDD*ZRI5(JLON,JLEV))+2.*EDB*ZRI5(JLON,JLEV))
     &       *(1.+EDD*ZRI5(JLON,JLEV)))**2)
     &       *(1.-ZRI5(JLON,JLEV)*USURIC)*ZSU
            ZRI=ZRI+2.*EDB*ZRI5(JLON,JLEV)*(1.+0.5*EDD*ZRI5(JLON,JLEV))
     &       /((SQRT(1.+EDD*ZRI5(JLON,JLEV))+2.*EDB*ZRI5(JLON,JLEV))
     &       *(1.+EDD*ZRI5(JLON,JLEV)))*USURIC*ZSU
            ZSU=0.

            ZRI=ZRI+((-3.*EDB-9.*EDB*EDD*ZRI5(JLON,JLEV))
     &       /(SQRT(1.+EDD*ZRI5(JLON,JLEV))+3.*EDB*ZRI5(JLON,JLEV)
     &       *(1.+EDD*ZRI5(JLON,JLEV)))+(1.5*EDB*EDD*ZRI5(JLON,JLEV)
     &       *(1.+1.5*EDD*ZRI5(JLON,JLEV))/SQRT(1.+EDD*ZRI5(JLON,JLEV))
     &       +9.*EDB**2*ZRI5(JLON,JLEV)*(1.+1.5*EDD*ZRI5(JLON,JLEV))
     &       *(1.+EDD*ZRI5(JLON,JLEV))+9.*EDB**2*EDD*ZRI5(JLON,JLEV)**2
     &       *(1.+1.5*EDD*ZRI5(JLON,JLEV)))
     &       /(SQRT(1.+EDD*ZRI5(JLON,JLEV))+3.*EDB*ZRI5(JLON,JLEV)
     &       *(1.+EDD*ZRI5(JLON,JLEV)))**2)
     &       *(1.-ZRI5(JLON,JLEV)*USURIC)*ZST
            ZRI=ZRI+3.*EDB*ZRI5(JLON,JLEV)*(1.+1.5*EDD*ZRI5(JLON,JLEV))
     &       /(SQRT(1.+EDD*ZRI5(JLON,JLEV))+3.*EDB*ZRI5(JLON,JLEV)
     &       *(1.+EDD*ZRI5(JLON,JLEV)))*USURIC*ZST
            ZST=0.

            ZSTAC(JLON)=ZSTAC(JLON)+ZRI/ZCIS5(JLON,JLEV)
            ZCIS=ZCIS-(ZSTAC5(JLON,JLEV)/ZCIS5(JLON,JLEV)**2)*ZRI
            ZRI=0.

          ENDIF

          PXTROV(JLON,JLEV)=0.
          PXUROV(JLON,JLEV)=0.


!     COMPUTATIONS FOR TEMPERATURE AND HUMIDITY.

          IF (LSMOOTHA.AND.((ZRIN5(JLON,JLEV).GE.(-2.))
     &       .AND.(ZRIN5(JLON,JLEV).LE.2.))) THEN
            PKTROV(JLON,JLEV)=PKTROV(JLON,JLEV)/10.
            PKUROV(JLON,JLEV)=PKUROV(JLON,JLEV)/10.
          ENDIF  

          ZLOI=ZLOI+((1.-ZIS)*ZGLMT25(JLON,JLEV)*PAPRS5(JLON,JLEV)
     &     *ZRTI5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2)*PKTROV(JLON,JLEV)
          ZLOS=ZLOS+(ZIS*ZGLMT25(JLON,JLEV)*PAPRS5(JLON,JLEV)
     &     *ZRTI5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2)*PKTROV(JLON,JLEV)
          ZGLMT2=ZGLMT2+((ZLOI5(JLON,JLEV,2)
     &     +ZIS*(ZLOS5(JLON,JLEV,2)-ZLOI5(JLON,JLEV,2)))
     &     *PAPRS5(JLON,JLEV)*ZRTI5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2)
     &     *PKTROV(JLON,JLEV)
          ZRTI(JLON)=ZRTI(JLON)+((ZLOI5(JLON,JLEV,2)
     &     +ZIS*(ZLOS5(JLON,JLEV,2)-ZLOI5(JLON,JLEV,2)))
     &     *ZGLMT25(JLON,JLEV)
     &     *PAPRS5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2)*PKTROV(JLON,JLEV)
          PAPRS(JLON,JLEV)=PAPRS(JLON,JLEV)+((ZLOI5(JLON,JLEV,2)
     &     +ZIS*(ZLOS5(JLON,JLEV,2)-ZLOI5(JLON,JLEV,2)))
     &     *ZGLMT25(JLON,JLEV)*ZRTI5(JLON,JLEV)
     &     /ZDPHI5(JLON,JLEV)**2)*PKTROV(JLON,JLEV)
          ZDPHI(JLON)=ZDPHI(JLON)-(2.*(ZLOI5(JLON,JLEV,2)+ZIS
     &     *(ZLOS5(JLON,JLEV,2)-ZLOI5(JLON,JLEV,2)))*ZGLMT25(JLON,JLEV)
     &     *PAPRS5(JLON,JLEV)*ZRTI5(JLON,JLEV)
     &     /ZDPHI5(JLON,JLEV)**3)*PKTROV(JLON,JLEV)
          PKTROV(JLON,JLEV)=0.

          ZU(JLON)=ZU(JLON)+(1.+Z3B*ZSTA5(JLON,JLEV)
     &     /(ZU5(JLON,JLEV)
     &     +ZCK5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV)))**2)*ZLOI
          ZSTA(JLON)=ZSTA(JLON)
     &     -(Z3B/(ZU5(JLON,JLEV)
     &     +ZCK5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV))))*ZLOI
          ZCK=ZCK+(Z3B*ZSTA5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV)) 
     &     /(ZU5(JLON,JLEV)
     &     +ZCK5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV)))**2)*ZLOI
          ZSTAC(JLON)=ZSTAC(JLON)
     &     +(0.5*Z3B*ZSTA5(JLON,JLEV)*ZCK5(JLON,JLEV)
     &     /(SQRT(ZSTAC5(JLON,JLEV))
     &     *(ZU5(JLON,JLEV)+ZCK5(JLON,JLEV)
     &     *SQRT(ZSTAC5(JLON,JLEV)))**2))*ZLOI
          ZLOI=0.

          ZCIS=ZCIS+(ZCIS5(JLON,JLEV)*(ZCIS5(JLON,JLEV)*ZU5(JLON,JLEV)
     &     +2.*Z3B*ZSTAC5(JLON,JLEV)*ZDS5(JLON,JLEV))
     &     /(ZU5(JLON,JLEV)*ZCIS5(JLON,JLEV)
     &     +Z3B*ZSTAC5(JLON,JLEV)*ZDS5(JLON,JLEV))**2)*ZLOS
          ZU(JLON)=ZU(JLON)-(ZCIS5(JLON,JLEV)**3
     &     /(ZU5(JLON,JLEV)*ZCIS5(JLON,JLEV)
     &     +Z3B*ZSTAC5(JLON,JLEV)*ZDS5(JLON,JLEV))**2)*ZLOS
          ZSTAC(JLON)=ZSTAC(JLON)-(Z3B*ZCIS5(JLON,JLEV)**2
     &     *ZDS5(JLON,JLEV)
     &     /(ZU5(JLON,JLEV)*ZCIS5(JLON,JLEV)
     &     +Z3B*ZSTAC5(JLON,JLEV)*ZDS5(JLON,JLEV))**2)*ZLOS
          ZDS=ZDS-(Z3B*ZCIS5(JLON,JLEV)**2*ZSTAC5(JLON,JLEV)
     &     /(ZU5(JLON,JLEV)*ZCIS5(JLON,JLEV)
     &     +Z3B*ZSTAC5(JLON,JLEV)*ZDS5(JLON,JLEV))**2)*ZLOS
          ZLOS=0.

!     COMPUTATIONS FOR THE WIND COMPONENTS.

          ZLOI=ZLOI+((1.-ZIS)*ZGLMU25(JLON,JLEV)*PAPRS5(JLON,JLEV)
     &     *ZRTI5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2)*PKUROV(JLON,JLEV)
          ZLOS=ZLOS+(ZIS*ZGLMU25(JLON,JLEV)*PAPRS5(JLON,JLEV)
     &     *ZRTI5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2)*PKUROV(JLON,JLEV)
          ZGLMU2=ZGLMU2+((ZLOI5(JLON,JLEV,1)
     &     +ZIS*(ZLOS5(JLON,JLEV,1)-ZLOI5(JLON,JLEV,1)))
     &     *PAPRS5(JLON,JLEV)*ZRTI5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2)
     &     *PKUROV(JLON,JLEV)
          ZRTI(JLON)=ZRTI(JLON)+((ZLOI5(JLON,JLEV,1)
     &     +ZIS*(ZLOS5(JLON,JLEV,1)-ZLOI5(JLON,JLEV,1)))
     &     *ZGLMU25(JLON,JLEV)
     &     *PAPRS5(JLON,JLEV)/ZDPHI5(JLON,JLEV)**2)*PKUROV(JLON,JLEV)
          PAPRS(JLON,JLEV)=PAPRS(JLON,JLEV)+((ZLOI5(JLON,JLEV,1)
     &     +ZIS*(ZLOS5(JLON,JLEV,1)-ZLOI5(JLON,JLEV,1)))
     &     *ZGLMU25(JLON,JLEV)*ZRTI5(JLON,JLEV)
     &     /ZDPHI5(JLON,JLEV)**2)*PKUROV(JLON,JLEV)
          ZDPHI(JLON)=ZDPHI(JLON)-(2.*(ZLOI5(JLON,JLEV,1)+ZIS
     &     *(ZLOS5(JLON,JLEV,1)-ZLOI5(JLON,JLEV,1)))*ZGLMU25(JLON,JLEV)
     &     *PAPRS5(JLON,JLEV)*ZRTI5(JLON,JLEV)
     &     /ZDPHI5(JLON,JLEV)**3)*PKUROV(JLON,JLEV)
          PKUROV(JLON,JLEV)=0.

          ZU(JLON)=ZU(JLON)+(1.+Z2B*ZSTA5(JLON,JLEV)
     &     /(ZU5(JLON,JLEV)
     &     +ZCK5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV)))**2)*ZLOI
          ZSTA(JLON)=ZSTA(JLON)
     &     -(Z2B/(ZU5(JLON,JLEV)
     &     +ZCK5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV))))*ZLOI
          ZCK=ZCK+(Z2B*ZSTA5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV)) 
     &     /(ZU5(JLON,JLEV)
     &     +ZCK5(JLON,JLEV)*SQRT(ZSTAC5(JLON,JLEV)))**2)*ZLOI
          ZSTAC(JLON)=ZSTAC(JLON)
     &     +(0.5*Z2B*ZSTA5(JLON,JLEV)*ZCK5(JLON,JLEV)
     &     /(SQRT(ZSTAC5(JLON,JLEV))
     &     *(ZU5(JLON,JLEV)+ZCK5(JLON,JLEV)
     &     *SQRT(ZSTAC5(JLON,JLEV)))**2))*ZLOI
          ZLOI=0.

          ZCIS=ZCIS+(ZDS5(JLON,JLEV)/(ZU5(JLON,JLEV)*ZDS5(JLON,JLEV)
     &     +Z2B*ZSTAC5(JLON,JLEV)))*ZLOS
          ZDS=ZDS+(Z2B*ZSTAC5(JLON,JLEV)*ZCIS5(JLON,JLEV)
     &     /(ZU5(JLON,JLEV)*ZDS5(JLON,JLEV)+Z2B*ZSTAC5(JLON,JLEV))**2)
     &     *ZLOS
          ZU(JLON)=ZU(JLON)-(ZCIS5(JLON,JLEV)*ZDS5(JLON,JLEV)**2
     &     /(ZU5(JLON,JLEV)*ZDS5(JLON,JLEV)+Z2B*ZSTAC5(JLON,JLEV))**2)
     &     *ZLOS
          ZSTAC(JLON)=ZSTAC(JLON)-(Z2B*ZCIS5(JLON,JLEV)*ZDS5(JLON,JLEV)
     &     /(ZU5(JLON,JLEV)*ZDS5(JLON,JLEV)+Z2B*ZSTAC5(JLON,JLEV))**2)
     &     *ZLOS
          ZLOS=0.

!     COMMON COMPUTATIONS FOR MOMENTUM AND ENERGY.

          ZCIS=ZCIS+(0.5/SQRT(ZCIS5(JLON,JLEV)+EDD*ZSTAC5(JLON,JLEV)))
     &     *ZDS
          ZSTAC(JLON)=ZSTAC(JLON)+(0.5*EDD/SQRT(ZCIS5(JLON,JLEV)
     &     +EDD*ZSTAC5(JLON,JLEV)))*ZDS
          ZDS=0.

!     STABILITY COMPUTATION

          IF (ZSTA5(JLON,JLEV).GT.0.) THEN
            ZSTA(JLON)=ZSTA(JLON)+ZSTAC(JLON)
            ZSTAC(JLON)=0.
          ELSE
            ZSTA(JLON)=ZSTA(JLON)-ZSTAC(JLON)
            ZSTAC(JLON)=0.
          ENDIF   

          IF (ZSTAO5(JLON,JLEV).GT.0.) THEN
            ZCIS=ZCIS+((ZSTAO5(JLON,JLEV)/(ZCIS5(JLON,JLEV)
     &       +USURIC*ZSTAO5(JLON,JLEV)))
     &       -(ZSTAO5(JLON,JLEV)*ZCIS5(JLON,JLEV)
     &       /(ZCIS5(JLON,JLEV)+USURIC*ZSTAO5(JLON,JLEV))**2))
     &       *ZSTA(JLON)
            ZSTA(JLON)=((ZCIS5(JLON,JLEV)/(ZCIS5(JLON,JLEV)
     &       +USURIC*ZSTAO5(JLON,JLEV)))
     &       -(USURIC*ZSTAO5(JLON,JLEV)*ZCIS5(JLON,JLEV)
     &       /(ZCIS5(JLON,JLEV)+USURIC*ZSTAO5(JLON,JLEV))**2))
     &       *ZSTA(JLON)
          ELSE
            ZSTA(JLON)=ZSTA(JLON)
          ENDIF

          ZDPHI(JLON)=ZDPHI(JLON)+(ZDTETA5(JLON,JLEV)+RD*ZAUX5(JLON,
     &     JLEV))
     &     *ZRTI5(JLON,JLEV)*ZSTA(JLON)
          ZDTETA=ZDTETA+ZDPHI5(JLON,JLEV)*ZRTI5(JLON,JLEV)*ZSTA(JLON)
          ZAUX=ZAUX+RD*ZDPHI5(JLON,JLEV)*ZRTI5(JLON,JLEV)*ZSTA(JLON)
          ZRTI(JLON)=ZRTI(JLON)+(ZDTETA5(JLON,JLEV)+RD*ZAUX5(JLON,JLEV))
     &     *ZDPHI5(JLON,JLEV)*ZSTA(JLON)
          ZSTA(JLON)=0.

          PT(JLON,JLEV)=PT(JLON,JLEV)-2.*ZR5(JLON,JLEV)*ZRTI(JLON)
     &     /(ZR5(JLON,JLEV)*PT5(JLON,JLEV)+ZR5(JLON,JLEV+1)
     &     *PT5(JLON,JLEV+1))**2
          ZR(JLON,JLEV)=ZR(JLON,JLEV)-2.*PT5(JLON,JLEV)*ZRTI(JLON)
     &     /(ZR5(JLON,JLEV)*PT5(JLON,JLEV)+ZR5(JLON,JLEV+1)
     &     *PT5(JLON,JLEV+1))**2
          PT(JLON,JLEV+1)=PT(JLON,JLEV+1)-2.*ZR5(JLON,JLEV+1)*ZRTI(JLON)
     &     /(ZR5(JLON,JLEV)*PT5(JLON,JLEV)+ZR5(JLON,JLEV+1)
     &     *PT5(JLON,JLEV+1))**2
          ZR(JLON,JLEV+1)=ZR(JLON,JLEV+1)-2.*PT5(JLON,JLEV+1)*ZRTI(JLON)
     &     /(ZR5(JLON,JLEV)*PT5(JLON,JLEV)+ZR5(JLON,JLEV+1)
     &     *PT5(JLON,JLEV+1))**2
          ZRTI(JLON)=0.

!     CORRECTION FOR SHALLOW CONVECTION (OPTIONAL).

          IF (LCVPP) THEN
            ZZB=ZZB+ZZD5(JLON,JLEV)*0.5
     &       *(ZLSCPE5(JLON,JLEV)+ZLSCPE5(JLON,JLEV+1))*ZAUX
            ZLSCPE(JLON,JLEV)=ZLSCPE(JLON,JLEV)
     &       +ZZD5(JLON,JLEV)*0.5*ZZB5(JLON,JLEV)*ZAUX
            ZLSCPE(JLON,JLEV+1)=ZLSCPE(JLON,JLEV+1)
     &       +ZZD5(JLON,JLEV)*0.5*ZZB5(JLON,JLEV)*ZAUX
            ZZD=ZZD+0.5*(ZLSCPE5(JLON,JLEV)+ZLSCPE5(JLON,JLEV+1))
     &       *ZZB5(JLON,JLEV)*ZAUX
            ZAUX=0.

            IF (ZZC5(JLON,JLEV).LT.0) THEN
              ZZC=ZZC+ZZD
              ZZD=0.
            ELSE
              ZZD=0.
            ENDIF

            PQ(JLON,JLEV)=PQ(JLON,JLEV)+ZZC
            ZQSAT(JLON,JLEV)=ZQSAT(JLON,JLEV)-ZZC
            PQ(JLON,JLEV+1)=PQ(JLON,JLEV+1)-ZZC
            ZQSAT(JLON,JLEV+1)=ZQSAT(JLON,JLEV+1)+ZZC
            ZZC=0.

            ZZB=0.

          ELSE
            ZAUX=0.
          ENDIF

!     PRELIMINARY STABILITY COMPUTATION.

          PT(JLON,JLEV)=PT(JLON,JLEV)+ZR5(JLON,JLEV)*ZDTETA
          ZR(JLON,JLEV)=ZR(JLON,JLEV)+PT5(JLON,JLEV)*ZDTETA
          PT(JLON,JLEV+1)=PT(JLON,JLEV+1)-ZR5(JLON,JLEV+1)*ZDTETA
          ZR(JLON,JLEV+1)=ZR(JLON,JLEV+1)-PT5(JLON,JLEV+1)*ZDTETA
          ZDPHI(JLON)=ZDPHI(JLON)+RKAPPA*ZDTETA
          ZDTETA=0.

!     WIND SHEAR.

          ZCIS=ZCIS+ZU(JLON)/(2.*SQRT(ZCIS5(JLON,JLEV)))
          ZU(JLON)=0.

          ZXX=(PU5(JLON,JLEV)-PU5(JLON,JLEV+1))**2
     &     +(PV5(JLON,JLEV)-PV5(JLON,JLEV+1))**2
          IF (ZXX.GT.ZEPS1) THEN
            PU(JLON,JLEV)=PU(JLON,JLEV)
     &       +2.*(PU5(JLON,JLEV)-PU5(JLON,JLEV+1))*ZCIS
            PU(JLON,JLEV+1)=PU(JLON,JLEV+1)
     &       -2.*(PU5(JLON,JLEV)-PU5(JLON,JLEV+1))*ZCIS
            PV(JLON,JLEV)=PV(JLON,JLEV)
     &       +2.*(PV5(JLON,JLEV)-PV5(JLON,JLEV+1))*ZCIS
            PV(JLON,JLEV+1)=PV(JLON,JLEV+1)
     &       -2.*(PV5(JLON,JLEV)-PV5(JLON,JLEV+1))*ZCIS
            ZCIS=0.
          ELSE
            ZCIS=0.
          ENDIF

!     GEOMETRIC COMPUTATIONS, THE MULTIPLYING FACTOR ZPFD (POTENTIALLY
!     DIFFERENT OF 1) FOR THE DIFFUSION'S VERTICAL PROFILE DEPENDS UPON
!     THE CHOICE OF UHDIFV AND BEDIFV.

          PAPHIF(JLON,JLEV)=PAPHIF(JLON,JLEV)+ZDPHI(JLON)
          PAPHIF(JLON,JLEV+1)=PAPHIF(JLON,JLEV+1)-ZDPHI(JLON)
          ZDPHI(JLON)=0.

          ZPFD=ZPFD+(2.*Z3BCF*ZGLT**2*ZPFD5(JLON,JLEV)
     &     /(ZGLT+ZZ5(JLON,JLEV))**2)*ZCK
          ZZ=ZZ-(2.*Z3BCF*ZGLT**2*ZPFD5(JLON,JLEV)**2
     &     /(ZGLT+ZZ5(JLON,JLEV))**3)*ZCK
          ZCK=0.

          ZZ=ZZ+(2.*ZGLT**3*ZZ5(JLON,JLEV)*ZPFD5(JLON,JLEV)**2
     &     /(ZGLT+ZZ5(JLON,JLEV))**3)*ZGLMT2
          ZPFD=ZPFD+(2.*ZGLT**2*ZZ5(JLON,JLEV)**2*ZPFD5(JLON,JLEV)
     &     /(ZGLT+ZZ5(JLON,JLEV))**2)*ZGLMT2
          ZGLMT2=0.

          ZZ=ZZ+(2.*ZGLU**3*ZZ5(JLON,JLEV)*ZPFD5(JLON,JLEV)**2
     &     /(ZGLU+ZZ5(JLON,JLEV))**3)*ZGLMU2
          ZPFD=ZPFD+(2.*ZGLU**2*ZZ5(JLON,JLEV)**2*ZPFD5(JLON,JLEV)
     &     /(ZGLU+ZZ5(JLON,JLEV))**2)*ZGLMU2
          ZGLMU2=0.

          ZZZPF=BEDIFV+(1.-BEDIFV)/(1.+(ZDIFV*ZZ5(JLON,JLEV))**2)
          IF (ZZZPF.GT.0.) THEN
            ZZ=ZZ-(2.*(1.-BEDIFV)*ZDIFV**2.*ZZ5(JLON,JLEV)
     &       /(1.+(ZDIFV*ZZ5(JLON,JLEV))**2)**2)*ZPFD
            ZPFD=0.
          ELSE
            ZPFD=0.
          ENDIF

          PAPHIF(JLON,JLEV)=PAPHIF(JLON,JLEV)+VKARMN*0.5*ZZ
          PAPHIF(JLON,JLEV+1)=PAPHIF(JLON,JLEV+1)+VKARMN*0.5*ZZ
          PAPHI(JLON,KLEV)=PAPHI(JLON,KLEV)-VKARMN*ZZ
          ZZ=0.

        ENDDO

!*
!         END OF THE VERTICAL LOOP.

      ENDDO

!*
!     ------------------------------------------------------------------
!     IV - COMPUTATION OF SURFACE EXCHANGE COEFFICIENTS PLUS THEIR
!     AMPLIFICATION  FACTOR IF "ANTI-FIBRILLATION" IS ACTIVATED .

!*
!           GOING TO GEOPOTENTIAL FOR CONSTANTS RELATIVE TO ROUGHNESS
!     LENGTH IN CASE OF SNOW COVER.


      Z0CR=RG*ALRCN1
      Z0CRIW=1./(RG*ALRCN2)

!*
      DO JLON=KIDIA,KFDIA

!     COMPUTATION OF THE EXCHANGE COEFFICIENTS MULTIPLIED BY DENSITY
!     AND WIND SPEED.

        IF (LSMOOTHA.AND.((ZRIN5(JLON,KLEV).GE.(-2.))
     &     .AND.(ZRIN5(JLON,KLEV).LE.2.))) THEN
          PCHROV(JLON)=PCHROV(JLON)/10.
          PCDROV(JLON)=PCDROV(JLON)/10.
        ENDIF  

        ZPCH(JLON)=ZPCH(JLON)+ZU5(JLON,KLEV)*PAPRS5(JLON,KLEV)
     &   *ZRTI5(JLON,KLEV)*PCHROV(JLON)
        ZU(JLON)=ZU(JLON)+ZPCH5(JLON)*PAPRS5(JLON,KLEV)*ZRTI5(JLON,KLEV)
     &   *PCHROV(JLON)
        ZRTI(JLON)=ZRTI(JLON)+ZPCH5(JLON)*ZU5(JLON,KLEV)
     &   *PAPRS5(JLON,KLEV)*PCHROV(JLON)
        PAPRS(JLON,KLEV)=PAPRS(JLON,KLEV)+ZPCH5(JLON)*ZU5(JLON,KLEV)
     &   *ZRTI5(JLON,KLEV)*PCHROV(JLON)
        PCHROV(JLON)=0.

        ZPCD(JLON)=ZPCD(JLON)+ZU5(JLON,KLEV)*PAPRS5(JLON,KLEV)
     &   *ZRTI5(JLON,KLEV)*PCDROV(JLON)
        ZU(JLON)=ZU(JLON)+ZPCD5(JLON)*PAPRS5(JLON,KLEV)*ZRTI5(JLON,KLEV)
     &   *PCDROV(JLON)
        ZRTI(JLON)=ZRTI(JLON)+ZPCD5(JLON)*ZU5(JLON,KLEV)
     &   *PAPRS5(JLON,KLEV)*PCDROV(JLON)
        PAPRS(JLON,KLEV)=PAPRS(JLON,KLEV)+ZPCD5(JLON)*ZU5(JLON,KLEV)
     &   *ZRTI5(JLON,KLEV)*PCDROV(JLON)
        PCDROV(JLON)=0.
      ENDDO

!*
!          EFFECTIVE CALCULATIONS OF THE SURFACE CHARACTERISTICS.

! - TEMPORARY(S) 1D .

! ZPCDN     : EXCHANGE COEF. AT SURFACE LEVEL IN NEUTRAL CONDITION.
! ZRS       : GASS CONSTANT FOR AIR AT THE SURFACE.


      DO JLON=KIDIA,KFDIA

        ZRS(JLON)=RD+ZRVMD*PQS(JLON)

!     ANTI-FIBRILLATION "GIRARD-DELAGE" COMPUTATION.

        IF (LLAFGD) THEN
          IF ((XMULAF*0.5*ZDE5(JLON,KLEV)).GT.PXHROV15(JLON)) THEN
            ZDE=ZDE+XMULAF*0.5*PXHROV(JLON)
            PXHROV(JLON)=0.
          ELSE
            PXHROV(JLON)=PXHROV(JLON)
          ENDIF

          IF ((XMULAF*0.5*ZDE5(JLON,KLEV)).GT.PXDROV15(JLON)) THEN
            ZDE=ZDE+XMULAF*0.5*PXDROV(JLON)
            PXDROV(JLON)=0.
          ELSE
            PXDROV(JLON)=PXDROV(JLON)
          ENDIF

          ZZZDE=0.25*ZBE5(JLON,KLEV)*ZBE5(JLON,KLEV)-ZGA5(JLON,KLEV)
          IF (ZZZDE.LT.0.) THEN
            ZD2=ZD2+ZDE
            ZDE=0.
          ELSE
            ZD1=ZD1+ZDE
            ZDE=0.
          ENDIF

          ZGA=ZGA+(2./ZBE5(JLON,KLEV))*ZD2
          ZBE=ZBE-(2.*ZGA5(JLON,KLEV)/ZBE5(JLON,KLEV)**2)*ZD2
          ZD2=0.

          ZZZD=0.25*ZBE5(JLON,KLEV)*ZBE5(JLON,KLEV)-ZGA5(JLON,KLEV)
          IF (ZZZD.GT.0) THEN
            ZBE=ZBE+(0.5+0.25*ZBE5(JLON,KLEV)
     &       /SQRT(0.25*ZBE5(JLON,KLEV)*ZBE5(JLON,KLEV)
     &       -ZGA5(JLON,KLEV)))*ZD1
            ZGA=ZGA-(0.5/SQRT(0.25*ZBE5(JLON,KLEV)*ZBE5(JLON,KLEV)
     &       -ZGA5(JLON,KLEV)))*ZD1
            ZD1=0.
          ELSE
            ZBE=ZBE+(0.5-0.25*ZBE5(JLON,KLEV)
     &       /SQRT(-0.25*ZBE5(JLON,KLEV)*ZBE5(JLON,KLEV)
     &       +ZGA5(JLON,KLEV)))*ZD1
            ZGA=ZGA+(0.5/SQRT(-0.25*ZBE5(JLON,KLEV)*ZBE5(JLON,KLEV)
     &       +ZGA5(JLON,KLEV)))*ZD1
            ZD1=0.
          ENDIF

          ZAT=ZAT+2.*ZGA
          ZAU=ZAU-3.*ZGA
          ZGA=0.

          ZAT=ZAT+ZBE
          ZAU=ZAU-2.*ZBE
          ZBE=0.

          ZIU=ZIU+ZAU
          ZSTAB(JLON)=ZSTAB(JLON)+(ZSU5(JLON,KLEV)-ZIU5(JLON,KLEV))*ZAU
          ZSU=ZSU+ZSTAB5(JLON)*ZAU
          ZIU=ZIU-ZSTAB5(JLON)*ZAU
          ZAU=0.

          ZIT=ZIT+ZAT
          ZSTAB(JLON)=ZSTAB(JLON)+(ZST5(JLON,KLEV)-ZIT5(JLON,KLEV))*ZAT
          ZST=ZST+ZSTAB5(JLON)*ZAT
          ZIT=ZIT-ZSTAB5(JLON)*ZAT
          ZAT=0.

          ZRI=ZRI+(2.*EDB*(1.+0.5*ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     /((1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV)
     &     +2.*EDB*ZRI5(JLON,KLEV)))
     &     -4.*EDB*EDB*ZRI5(JLON,KLEV)
     &     *(1.+0.5*ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     /((1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV)
     &     +2.*EDB*ZRI5(JLON,KLEV)))**2)*ZIU
          ZRIS=ZRIS+(EDB*ZRI5(JLON,KLEV)*ZCKD5(JLON)
     &     /((1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV)
     &     +2.*EDB*ZRI5(JLON,KLEV)))
     &     -2.*EDB*ZRI5(JLON,KLEV)*ZCKD5(JLON)
     &     *(1.+0.5*ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(2.+2.*ZCKD5(JLON)*ZRIS5(JLON,KLEV)
     &     +2.*EDB*ZRI5(JLON,KLEV))
     &     /((1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV)
     &     +2.*EDB*ZRI5(JLON,KLEV)))**2)*ZIU
          ZCKD=ZCKD+(EDB*ZRI5(JLON,KLEV)*ZRIS5(JLON,KLEV)
     &     /((1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV)
     &     +2.*EDB*ZRI5(JLON,KLEV)))
     &     -2.*EDB*ZRI5(JLON,KLEV)*ZRIS5(JLON,KLEV)
     &     *(1.+0.5*ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(2.+2.*ZCKD5(JLON)*ZRIS5(JLON,KLEV)
     &     +2.*EDB*ZRI5(JLON,KLEV))
     &     /((1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKD5(JLON)*ZRIS5(JLON,KLEV)
     &     +2.*EDB*ZRI5(JLON,KLEV)))**2)*ZIU
          ZIU=0.

          ZRI=ZRI+(3.*EDB*(1.+0.5*ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     /((1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV)
     &     +3.*EDB*ZRI5(JLON,KLEV)))
     &     -9.*EDB*EDB*ZRI5(JLON,KLEV)
     &     *(1.+0.5*ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     /((1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV)
     &     +3.*EDB*ZRI5(JLON,KLEV)))**2)*ZIT
          ZRIS=ZRIS+(1.5*EDB*ZRI5(JLON,KLEV)*ZCKH5(JLON)
     &     /((1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV)
     &     +3.*EDB*ZRI5(JLON,KLEV)))
     &     -3.*EDB*ZRI5(JLON,KLEV)*ZCKH5(JLON)
     &     *(1.+0.5*ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(2.+2.*ZCKH5(JLON)*ZRIS5(JLON,KLEV)
     &     +3.*EDB*ZRI5(JLON,KLEV))
     &     /((1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV)
     &     +3.*EDB*ZRI5(JLON,KLEV)))**2)*ZIT
          ZCKH=ZCKH+(1.5*EDB*ZRI5(JLON,KLEV)*ZRIS5(JLON,KLEV)
     &     /((1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV)
     &     +3.*EDB*ZRI5(JLON,KLEV)))
     &     -3.*EDB*ZRI5(JLON,KLEV)*ZRIS5(JLON,KLEV)
     &     *(1.+0.5*ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(2.+2.*ZCKH5(JLON)*ZRIS5(JLON,KLEV)
     &     +3.*EDB*ZRI5(JLON,KLEV))
     &     /((1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV))
     &     *(1.+ZCKH5(JLON)*ZRIS5(JLON,KLEV)
     &     +3.*EDB*ZRI5(JLON,KLEV)))**2)*ZIT
          ZIT=0.

          IF (ZRI5(JLON,KLEV).GT.ZEPS1) THEN
            ZRI=ZRI+(0.5/SQRT(ZRI5(JLON,KLEV)))*ZRIS
            ZRIS=0.
          ELSE
            ZRIS=0.
          ENDIF

          ZCH=ZCH+Z3BC*ZCDNH5(JLON)*SQRT(ZRZH5(JLON))*ZCKH
          ZCDNH(JLON)=ZCDNH(JLON)+Z3BC*ZCH5(JLON)*SQRT(ZRZH5(JLON))*ZCKH
          ZRZH=ZRZH+(Z3BC*ZCH5(JLON)*ZCDNH5(JLON)
     &     /(2.*SQRT(ZRZH5(JLON))))*ZCKH
          ZCKH=0.

          ZCD=ZCD+Z3BC*ZPCDN5(JLON)*SQRT(ZRZH5(JLON))*ZCKD
          ZPCDN(JLON)=ZPCDN(JLON)+Z3BC*ZCD5(JLON)*SQRT(ZRZH5(JLON))*ZCKD
          ZRZH=ZRZH+(Z3BC*ZCD5(JLON)*ZPCDN5(JLON)
     &     /(2.*SQRT(ZRZH5(JLON))))*ZCKD
          ZCKD=0.

          ZRI=ZRI+((-2.*EDB-2.*EDB*EDD*ZRI5(JLON,KLEV))
     &     /((SQRT(1.+EDD*ZRI5(JLON,KLEV))+2.*EDB*ZRI5(JLON,KLEV))
     &     *(1.+EDD*ZRI5(JLON,KLEV)))
     &     +(EDB*EDD*ZRI5(JLON,KLEV)*(1.+0.5*EDD*ZRI5(JLON,KLEV))
     &     *(1.+EDD*ZRI5(JLON,KLEV))/SQRT(1.+EDD*ZRI5(JLON,KLEV))
     &     +4*EDB**2*ZRI5(JLON,KLEV)*(1.+0.5*EDD*ZRI5(JLON,KLEV))
     &     *(1.+EDD*ZRI5(JLON,KLEV))
     &     +2*EDB*EDD*ZRI5(JLON,KLEV)*(1.+0.5*EDD*ZRI5(JLON,KLEV))
     &     *(SQRT(1.+EDD*ZRI5(JLON,KLEV))+2.*EDB*ZRI5(JLON,KLEV)))
     &     /((SQRT(1.+EDD*ZRI5(JLON,KLEV))+2.*EDB*ZRI5(JLON,KLEV))
     &     *(1.+EDD*ZRI5(JLON,KLEV)))**2)
     &     *(1.-ZRI5(JLON,KLEV)*USURIC)*ZSU
          ZRI=ZRI+2.*EDB*ZRI5(JLON,KLEV)*(1.+0.5*EDD*ZRI5(JLON,KLEV))
     &     /((SQRT(1.+EDD*ZRI5(JLON,KLEV))+2.*EDB*ZRI5(JLON,KLEV))
     &     *(1.+EDD*ZRI5(JLON,KLEV)))*USURIC*ZSU
          ZSU=0.

          ZRI=ZRI+((-3.*EDB-9.*EDB*EDD*ZRI5(JLON,KLEV))
     &     /(SQRT(1.+EDD*ZRI5(JLON,KLEV))+3.*EDB*ZRI5(JLON,KLEV)
     &     *(1.+EDD*ZRI5(JLON,KLEV)))+(1.5*EDB*EDD*ZRI5(JLON,KLEV)
     &     *(1.+1.5*EDD*ZRI5(JLON,KLEV))/SQRT(1.+EDD*ZRI5(JLON,KLEV))
     &     +9.*EDB**2*ZRI5(JLON,KLEV)*(1.+1.5*EDD*ZRI5(JLON,KLEV))
     &     *(1.+EDD*ZRI5(JLON,KLEV))+9.*EDB**2*EDD*ZRI5(JLON,KLEV)**2
     &     *(1.+1.5*EDD*ZRI5(JLON,KLEV)))
     &     /(SQRT(1.+EDD*ZRI5(JLON,KLEV))+3.*EDB*ZRI5(JLON,KLEV)
     &     *(1.+EDD*ZRI5(JLON,KLEV)))**2)
     &     *(1.-ZRI5(JLON,KLEV)*USURIC)*ZST
          ZRI=ZRI+3.*EDB*ZRI5(JLON,KLEV)*(1.+1.5*EDD*ZRI5(JLON,KLEV))
     &     /(SQRT(1.+EDD*ZRI5(JLON,KLEV))+3.*EDB*ZRI5(JLON,KLEV)
     &     *(1.+EDD*ZRI5(JLON,KLEV)))*USURIC*ZST
          ZST=0.

          ZSTAC(JLON)=ZSTAC(JLON)+ZRI/ZCIS5(JLON,KLEV)
          ZCIS=ZCIS-(ZSTAC5(JLON,KLEV)/ZCIS5(JLON,KLEV)**2)*ZRI
          ZRI=0.

        ENDIF

!     COMPUTATION FOR TEMPERATURE AND HUMIDITY.

        PXHROV(JLON)=0.
        PXDROV(JLON)=0.

        ZLOI=ZLOI+((1.-ZSTAB5(JLON))*ZCDNH5(JLON)/ZU5(JLON,KLEV))
     &   *ZPCH(JLON)
        ZSTAB(JLON)=ZSTAB(JLON)+((ZLOS5(JLON,KLEV,2)-ZLOI5(JLON,KLEV,2))
     &   *ZCDNH5(JLON)/ZU5(JLON,KLEV))*ZPCH(JLON)
        ZLOS=ZLOS+(ZSTAB5(JLON)*ZCDNH5(JLON)/ZU5(JLON,KLEV))*ZPCH(JLON)
        ZCDNH(JLON)=ZCDNH(JLON)+((ZLOI5(JLON,KLEV,2)+ZSTAB5(JLON)
     &   *(ZLOS5(JLON,KLEV,2)-ZLOI5(JLON,KLEV,2)))
     &   /ZU5(JLON,KLEV))*ZPCH(JLON)
        ZU(JLON)=ZU(JLON)-((ZLOI5(JLON,KLEV,2)+ZSTAB5(JLON)
     &   *(ZLOS5(JLON,KLEV,2)-ZLOI5(JLON,KLEV,2)))*ZCDNH5(JLON)
     &   /ZU5(JLON,KLEV)**2)*ZPCH(JLON)
        ZPCH(JLON)=0.

        ZU(JLON)=ZU(JLON)+ZLOI
        ZDIH=ZDIH-Z3B*ZSTA5(JLON,KLEV)*ZLOI
        ZSTA(JLON)=ZSTA(JLON)-Z3B*ZDIH5(JLON)*ZLOI
        ZLOI=0.

        ZCIS=ZCIS+(ZCIS5(JLON,KLEV)*(ZCIS5(JLON,KLEV)*ZU5(JLON,KLEV)
     &   +2.*Z3B*ZSTAC5(JLON,KLEV)*ZDS5(JLON,KLEV))
     &   /(ZU5(JLON,KLEV)*ZCIS5(JLON,KLEV)
     &   +Z3B*ZSTAC5(JLON,KLEV)*ZDS5(JLON,KLEV))**2)*ZLOS
        ZU(JLON)=ZU(JLON)-(ZCIS5(JLON,KLEV)**3
     &   /(ZU5(JLON,KLEV)*ZCIS5(JLON,KLEV)
     &   +Z3B*ZSTAC5(JLON,KLEV)*ZDS5(JLON,KLEV))**2)*ZLOS
        ZSTAC(JLON)=ZSTAC(JLON)-(Z3B*ZCIS5(JLON,KLEV)**2*ZDS5(JLON,KLEV)
     &   /(ZU5(JLON,KLEV)*ZCIS5(JLON,KLEV)
     &   +Z3B*ZSTAC5(JLON,KLEV)*ZDS5(JLON,KLEV))**2)*ZLOS
        ZDS=ZDS-(Z3B*ZCIS5(JLON,KLEV)**2*ZSTAC5(JLON,KLEV)
     &   /(ZU5(JLON,KLEV)*ZCIS5(JLON,KLEV)
     &   +Z3B*ZSTAC5(JLON,KLEV)*ZDS5(JLON,KLEV))**2)*ZLOS
        ZLOS=0.


!     COMPUTATIONS FOR MOMENTUM OF CD AND OF ITS PRODUCT BY DENSITY
!     TIME WIND SPEED.

        ZLOI=ZLOI+((1.-ZSTAB5(JLON))*ZPCDN5(JLON)/ZU5(JLON,KLEV))
     &   *ZPCD(JLON)
        ZSTAB(JLON)=ZSTAB(JLON)+((ZLOS5(JLON,KLEV,1)-ZLOI5(JLON,KLEV,1))
     &   *ZPCDN5(JLON)/ZU5(JLON,KLEV))*ZPCD(JLON)
        ZLOS=ZLOS+(ZSTAB5(JLON)*ZPCDN5(JLON)/ZU5(JLON,KLEV))*ZPCD(JLON)
        ZPCDN(JLON)=ZPCDN(JLON)+((ZLOI5(JLON,KLEV,1)+ZSTAB5(JLON)
     &   *(ZLOS5(JLON,KLEV,1)-ZLOI5(JLON,KLEV,1)))
     &   /ZU5(JLON,KLEV))*ZPCD(JLON)
        ZU(JLON)=ZU(JLON)-((ZLOI5(JLON,KLEV,1)+ZSTAB5(JLON)
     &   *(ZLOS5(JLON,KLEV,1)-ZLOI5(JLON,KLEV,1)))*ZPCDN5(JLON)
     &   /ZU5(JLON,KLEV)**2)*ZPCD(JLON)
        ZPCD(JLON)=0.

        ZU(JLON)=ZU(JLON)+ZLOI
        ZDID=ZDID-Z2B*ZSTA5(JLON,KLEV)*ZLOI
        ZSTA(JLON)=ZSTA(JLON)-Z2B*ZDID5(JLON)*ZLOI
        ZLOI=0.

        ZCIS=ZCIS+(ZDS5(JLON,KLEV)/(ZU5(JLON,KLEV)*ZDS5(JLON,KLEV)
     &   +Z2B*ZSTAC5(JLON,KLEV)))*ZLOS
        ZDS=ZDS+(Z2B*ZSTAC5(JLON,KLEV)*ZCIS5(JLON,KLEV)
     &   /(ZU5(JLON,KLEV)*ZDS5(JLON,KLEV)+Z2B*ZSTAC5(JLON,KLEV))**2)
     &   *ZLOS
        ZU(JLON)=ZU(JLON)-(ZCIS5(JLON,KLEV)*ZDS5(JLON,KLEV)**2
     &   /(ZU5(JLON,KLEV)*ZDS5(JLON,KLEV)+Z2B*ZSTAC5(JLON,KLEV))**2)
     &   *ZLOS
        ZSTAC(JLON)=ZSTAC(JLON)-(Z2B*ZCIS5(JLON,KLEV)*ZDS5(JLON,KLEV)
     &   /(ZU5(JLON,KLEV)*ZDS5(JLON,KLEV)+Z2B*ZSTAC5(JLON,KLEV))**2)
     &   *ZLOS
        ZLOS=0.

!     COMMON COMPUTATIONS FOR MOMENTUM AND ENERGY.

        ZDIHP=ZDIHP-ZDIH/ZDIHP5(JLON)**2
        ZDIH=0.

        ZU(JLON)=ZU(JLON)+ZDIHP
        ZCH=ZCH+Z3BC*ZCDNH5(JLON)*SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON))
     &   *ZDIHP
        ZCDNH(JLON)=ZCDNH(JLON)+Z3BC*ZCH5(JLON)
     &   *SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON))*ZDIHP
        ZRZH=ZRZH+(0.5*Z3BC*ZCH5(JLON)*ZCDNH5(JLON)*ZSTAC5(JLON,KLEV)
     &   /SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON)))*ZDIHP
        ZSTAC(JLON)=ZSTAC(JLON)+(0.5*Z3BC*ZCH5(JLON)*ZCDNH5(JLON)
     &   *ZRZH5(JLON)
     &   /SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON)))*ZDIHP
        ZDIHP=0.

        ZDIDP=ZDIDP-ZDID/ZDIDP5(JLON)**2
        ZDID=0.

        ZU(JLON)= ZU(JLON)+ZDIDP
        ZCD=ZCD+Z3BC*ZPCDN5(JLON)*SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON))
     &   *ZDIDP
        ZPCDN(JLON)=ZPCDN(JLON)+Z3BC*ZCD5(JLON)
     &   *SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON))*ZDIDP
        ZRZH=ZRZH+(0.5*Z3BC*ZCD5(JLON)*ZPCDN5(JLON)*ZSTAC5(JLON,KLEV)
     &   /SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON)))*ZDIDP
        ZSTAC(JLON)=ZSTAC(JLON)+(0.5*Z3BC*ZCD5(JLON)*ZPCDN5(JLON)
     &   *ZRZH5(JLON)
     &   /SQRT(ZSTAC5(JLON,KLEV)*ZRZH5(JLON)))*ZDIDP
        ZDIDP=0.

        ZCIS=ZCIS+(0.5/SQRT(ZCIS5(JLON,KLEV)+EDD*ZSTAC5(JLON,KLEV)))
     &   *ZDS
        ZSTAC(JLON)=ZSTAC(JLON)+(0.5*EDD/SQRT(ZCIS5(JLON,KLEV)
     &   +EDD*ZSTAC5(JLON,KLEV)))*ZDS
        ZDS=0.


!     STABILITY COMPUTATION.

! - TEMPORARY(S) 1D .

! ZRTI      : INVERSE OF R*T.
! ZSTA      : APPROXIMATION OF DELTA(PHI)*DELTA(LN(THETA)).

        IF (ZSTA5(JLON,KLEV).GT.0.) THEN
          ZSTA(JLON)=ZSTA(JLON)+ZSTAC(JLON)
          ZSTAC(JLON)=0.
        ELSE
          ZSTA(JLON)=ZSTA(JLON)-ZSTAC(JLON)
          ZSTAC(JLON)=0.
        ENDIF   

        ZSTAB(JLON)=0.

        IF (ZSTAO5(JLON,KLEV).GT.0.) THEN
          ZCIS=ZCIS+((ZSTAO5(JLON,KLEV)/(ZCIS5(JLON,KLEV)
     &     +USURIC*ZSTAO5(JLON,KLEV)))
     &     -(ZSTAO5(JLON,KLEV)*ZCIS5(JLON,KLEV)
     &     /(ZCIS5(JLON,KLEV)+USURIC*ZSTAO5(JLON,KLEV))**2))
     &     *ZSTA(JLON)
          ZSTA(JLON)=((ZCIS5(JLON,KLEV)/(ZCIS5(JLON,KLEV)
     &     +USURIC*ZSTAO5(JLON,KLEV)))
     &     -(USURIC*ZSTAO5(JLON,KLEV)*ZCIS5(JLON,KLEV)
     &     /(ZCIS5(JLON,KLEV)+USURIC*ZSTAO5(JLON,KLEV))**2))
     &     *ZSTA(JLON)
        ELSE
          ZSTA(JLON)=ZSTA(JLON)
        ENDIF

        ZDPHI(JLON)=ZDPHI(JLON)+(ZR5(JLON,KLEV)*PT5(JLON,KLEV)
     &   +RKAPPA*ZDPHI5(JLON,KLEV)-ZRS(JLON)*PTS(JLON))
     &   *ZRTI5(JLON,KLEV)*ZSTA(JLON)
        PT(JLON,KLEV)=PT(JLON,KLEV)+ZDPHI5(JLON,KLEV)*ZR5(JLON,KLEV)
     &   *ZRTI5(JLON,KLEV)*ZSTA(JLON)
        ZR(JLON,KLEV)=ZR(JLON,KLEV)+ZDPHI5(JLON,KLEV)*PT5(JLON,KLEV)
     &   *ZRTI5(JLON,KLEV)*ZSTA(JLON)
        ZDPHI(JLON)=ZDPHI(JLON)+RKAPPA*ZDPHI5(JLON,KLEV)
     &   *ZRTI5(JLON,KLEV)*ZSTA(JLON)
        ZRTI(JLON)=ZRTI(JLON)+(ZR5(JLON,KLEV)*PT5(JLON,KLEV)
     &   +RKAPPA*ZDPHI5(JLON,KLEV)-ZRS(JLON)*PTS(JLON))
     &   *ZDPHI5(JLON,KLEV)*ZSTA(JLON)
        ZSTA(JLON)=0.

        PT(JLON,KLEV)=PT(JLON,KLEV)-(2.*ZR5(JLON,KLEV)
     &   /(ZR5(JLON,KLEV)*PT5(JLON,KLEV)
     &   +RKAPPA*ZDPHI5(JLON,KLEV)+ZRS(JLON)*PTS(JLON))**2)
     &   *ZRTI(JLON)
        ZR(JLON,KLEV)=ZR(JLON,KLEV)-(2.*PT5(JLON,KLEV)
     &   /(ZR5(JLON,KLEV)*PT5(JLON,KLEV)
     &   +RKAPPA*ZDPHI5(JLON,KLEV)+ZRS(JLON)*PTS(JLON))**2)
     &   *ZRTI(JLON)
        ZDPHI(JLON)=ZDPHI(JLON)-(2.*RKAPPA/(ZR5(JLON,KLEV)*PT5(JLON,
     &   KLEV)
     &   +RKAPPA*ZDPHI5(JLON,KLEV)+ZRS(JLON)*PTS(JLON))**2)
     &   *ZRTI(JLON)
        ZRTI(JLON)=0.


!     WIND SHEAR.

! - TEMPORARY(S) 1D .

! ZU        : SURFACE WIND SPEED.
! ZPCD      : EXCHANGE COEFFICIENT AT SURFACE LEVEL FOR U AND V.

        ZCIS=ZCIS+ZU(JLON)/(2.*SQRT(ZCIS5(JLON,KLEV)))
        ZU(JLON)=0.

        IF ((PU5(JLON,KLEV)**2+PV5(JLON,KLEV)**2).GT.ZEPS1) THEN
          PU(JLON,KLEV)=PU(JLON,KLEV)+2.*PU5(JLON,KLEV)*ZCIS
          PV(JLON,KLEV)=PV(JLON,KLEV)+2.*PV5(JLON,KLEV)*ZCIS
          ZCIS=0.
        ELSE
          ZCIS=0.
        ENDIF


!     PRELIMINARY COMPUTATIONS NECESSARY FOR THE DETERMINATION OF
!     EXCHANGE COEFFICIENTS CD AND CH

! - TEMPORARY(S) 1D .

! ZCDNH     : NEUTRAL SURFACE THERMAL EXCHANGE COEFFICIENT.

        ZCH=0.
        ZCD=0.

        ZPCDN(JLON)=ZPCDN(JLON)+ZCDNH(JLON)
        ZCDNH(JLON)=0.

        ZRZD=ZRZD+ZRZH
        ZRZH=0.

!     GEOMETRIC CALCULATIONS.

        ZRZD=ZRZD-(2.*VKARMN**2/(ZRZD5(JLON)*LOG(ZRZD5(JLON))**3))
     &   *ZPCDN(JLON)
        ZPCDN(JLON)=0.

        ZDPHI(JLON)=ZDPHI(JLON)+ZRZD/PGZ0(JLON)
        ZRZD=0.

      ENDDO

!*
!          COMPUTATION OF THE THICKNESS OF THE SBL (IN GEOPOTENTIAL).

! - TEMPORARY(S) 2D .

! ZDPHI     : GEOPOTENTIAL THICKNESS OF THE SURFACE LEVEL.


      DO JLON=KIDIA,KFDIA
        PAPHIF(JLON,KLEV)=PAPHIF(JLON,KLEV)+ZDPHI(JLON)
        PAPHI(JLON,KLEV)=PAPHI(JLON,KLEV)-ZDPHI(JLON)
        ZDPHI(JLON)=0.
      ENDDO


!*
!     ----------------------------------------------------------------
!     III - COMPUTATION OF SPECIFIC HUMIDITY OF SATURATION AND
!     EFFECTIVE RATIO OF L AND Cp FOR CONDENSATION/EVAPORATION
!     COMPUTATION OF GASS CONSTANT FOR AIR


! - TEMPORARY(S) 2D (1:KLEV) .

! ZLH       : LATENT HEAT
! ZQSAT     : SPECIFIC HUMIDITY OF SATURATION
! ZLSCPE    : EFFECTIVE RATIO OF L AND Cp FOR CONDENSATION/EVAPORATION
! ZR       : GASS CONSTANT FOR AIR

! - TEMPORARY 1D

! ZCP       : VALUE OF ATMOSPHERIC Cp



      DO JLEV=KTDIA,KLEV
        DO JLON=KIDIA,KFDIA

!     SNOW OPTION DEPENDENT COMPUTATIONS.

          IF (LNEIGE) THEN
            ZDELTA=MAX(0.,SIGN(1.,RTT-PT5(JLON,JLEV)))
          ELSE
            ZDELTA=0.
          ENDIF

!     COMPUTATION OF Qsat(PT)


          ZESP1=ZESP1+FOQSAD(ZQSAT(JLON,JLEV),ZESP15(JLON,JLEV))
          ZQSAT(JLON,JLEV)=0.

          ZEW1=ZEW1+ZESP1/PAPRSF5(JLON,JLEV)
          PAPRSF(JLON,JLEV)=PAPRSF(JLON,JLEV)
     &     -(ZEW15(JLON,JLEV)/PAPRSF5(JLON,JLEV)**2)*ZESP1
          ZESP1=0.

          PT(JLON,JLEV)=PT(JLON,JLEV)+FOEWAD (ZEW1,PT5(JLON,JLEV),
     &     ZDELTA)
          ZEW1=0.

!     COMPUTATION OF EFFECTIVE RATIO OF L AND Cp FOR COND./EVAP.

          ZLH(JLON,JLEV)=ZLH(JLON,JLEV)+ZLSCPE(JLON,JLEV)/ZCP5(JLON,
     &     JLEV)
          ZCP(JLON)=ZCP(JLON)-(ZLH5(JLON,JLEV)/ZCP5(JLON,JLEV)**2)
     &     *ZLSCPE(JLON,JLEV)
          ZLSCPE(JLON,JLEV)=0.

!     CALL TO THE DEFINED FUNCTION TO COMPUTE LH.

          PT(JLON,JLEV)=PT(JLON,JLEV)+FOLHAD (ZLH(JLON,JLEV),ZDELTA)
          ZLH(JLON,JLEV)=0.

          PQ(JLON,JLEV)=PQ(JLON,JLEV)-RD*ZR(JLON,JLEV)
          PQ(JLON,JLEV)=PQ(JLON,JLEV)+RV*ZR(JLON,JLEV)
          ZR(JLON,JLEV)=0.

          PQ(JLON,JLEV)=PQ(JLON,JLEV)-RCPD*ZCP(JLON)
          PQ(JLON,JLEV)=PQ(JLON,JLEV)+RCPV*ZCP(JLON)
          ZCP(JLON)=0.

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ACTSECAD
