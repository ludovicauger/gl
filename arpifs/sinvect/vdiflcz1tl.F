!-----------------------------------------------------------------------
      SUBROUTINE VDIFLCZ1TL (KIDIA, KFDIA, KLON, KLEV
     &                   ,PTSPHY
     &                   ,PITM
! TIME 5 VARIABLES:
     &              ,PAPHI5
     &              ,PAPHIF5, PCP5, PR5, PRDELP5
     &              ,PU5, PV5, PT5, PAPH5
! TIME 0 VARIABLES:
     &              ,PAPHI
     &              ,PAPHIF, PCP, PR, PRDELP
     &              ,PU0, PV0, PT0, PAPH0
! OUTPUT UPDATED VARIABLES:
     &                   ,PUT1,PVT1,PTT1)
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOEVDF   , ONLY : RLAM     ,RKAP
      USE YOMCST   , ONLY : RG
      USE YOPHLC   , ONLY : ALPHA    ,LZMCON

      IMPLICIT LOGICAL (L)

      INTEGER KIDIA, KFDIA, KLON, KLEV
      REAL    PTSPHY

      REAL    PAPH5(KLON,KLEV+1)
      REAL    PAPHI5(KLON,0:KLEV)
      REAL    PAPHIF5(KLON,KLEV), PCP5(KLON,KLEV), PR5(KLON,KLEV)
     &       ,PRDELP5(KLON,KLEV)
     &       ,PU5(KLON,KLEV), PV5(KLON,KLEV), PT5(KLON,KLEV)

      REAL    PAPH0(KLON,KLEV+1)
      REAL    PAPHI(KLON,0:KLEV)
      REAL    PAPHIF(KLON,KLEV), PCP(KLON,KLEV), PR(KLON,KLEV)
     &       ,PRDELP(KLON,KLEV)
     &       ,PU0(KLON,KLEV), PV0(KLON,KLEV), PT0(KLON,KLEV)
      REAL    PUT1(KLON,KLEV), PVT1(KLON,KLEV)
     &       ,PTT1(KLON,KLEV)

      REAL    PITM(KLON)


!**** *VDIFLCZTL* - SURFACE DRAG AND VERTICAL DIFFUSION SCHEME
!                   TANGENT LINEAR VERSION

!     PURPOSE.
!     --------
!         TO COMPUTE THE FLUXES OF U, V, S=CP*T+PHI AND Q DUE TO THE VERTICAL
!     DIFFUSION AND THE SURFACE DRAG.

!     INTERFACE.
!     ----------
!        *CALL* *VDIFLCZTL(......)


!     PARAMETER DESCRIPTION                                   UNITS
!     --------- -----------                                   -----

!     INPUT ARGUMENTS
!     ---------------

!     DIMENSIONS:

!     KIDIA, KFDIA : START/END OF HORIZONTAL LOOP  (1, IPROF IN *CPG*).
!     KLON         : HORIZONTAL DIMENSION (NPROMA IN *CPG*).
!     KLEV         : END OF VERTICAL LOOP AND VERTICAL DIMENSION
!                    (NFLEV IN *CPG*).


!     INPUT PARAMETERS AT T-1 (REAL) OR CONSTANT IN TIME:

!     PTSPHY        DOUBLE TIME STEP
!     PU0          X-VELOCITY COMPONENT                          M/S
!     PV0          Y-VELOCITY COMPONENT                          M/S
!     PT0          TEMPERATURE                                   K
!     PAPH0        PRESSURE ON HALF LEVELS                       PA
!        NB: THE INDEX GOES 1:KLEV+1 INSTEAD OF 0:KLEV FOR EASY OF COMPUTATION
!     PAPHI         GEOPOTENTIAL HEIGHT ON HALF-LEVELS
!     PAPHIF        GEOPOTENTIAL HEIGHT ON FULL LEVELS
!     PRDELP        INVERSE OF PDELP (LAYER THICKNESS IN PRESSURE UNITS)
!     PCP           SPECIFIC HEAT AT CONSTANT PRESSURE FOR AIR (Cpd(1-q)+Cpv*q)
!     PR            GAS CONSTANT FOR AIR (Rd(1-q)+Rv*q)
!     PITM          LAND/SEA MASK


!     LOCAL VARIABLES (REAL):

!     ZCPTGZ        DRY STATIC ENERGY
!     ZGEO0        GEOPOTENTIAL                                  M2/S2
!     ZRHO          DENSITY
!     ZRDPHIF       INVERSE OF THE THICKNESS BETWEEN FULL LEVELS
!                   (IN GEOPOTENTIAL HEIGHT UNITS)
!     ZSOL          VARIABLES AT TIME T+1 AFTER VERTICAL DIFFUSION
!     ZM            TRIDIAGONAL MATRIX FOR THE VERTICAL DIFFUSION SCHEME
!     ZRHS          RIGHT HAND SIDE OF THE TRIDIAGONAL PROBLEM


!     OUTPUT PARAMETERS (REAL):

!     PUT1          UPDATED U-COMPONENT
!     PVT1          UPDATED V-COMPONENT
!     PTT1          UPDATED TEMPERATURE


!     VARIABLES IN COMMON:

!     YOMVDF       CONSTANTS FOR VERT DIFF (RLAM, RKAP)
!     YOMCST       CONSTANTS FOR PHYSICS (RD, RV, RCPD, RCPV)
!     YOEPHY       LOGICAL SWITHCHES FOR PHYSICS (LEPHYS, LEVDIF)
!     YOMLEG       LEGENDRE POLYNOMIALS


!     METHOD.
!     -------
!         MIXING LENGHT THEORY IS APPLIED TO COMPUTE THE EXCHANGE
!     COEFFICIENT FOR VERT DIFFUSION. VERT DIFF IS APPLIED TO
!     U, V AND S=CP*T+PHI.
!     TEMPORARY: NO VERT DIFF ON S.


!     EXTERNALS.
!     ----------
!     NONE


!     REFERENCE.
!     ----------
!     SEE LITERATURE (HOLTON OR HALTINER-WILLIAMS).


!     AUTHOR
!     ------
!     FROM VDIF (IFS_CY6) WRITTEN BY OLIVIER TALAGRAND - 22 SEPTEMBER 1988
!     NEW VERSION FOR IFS_CY10 BY:

!     ROBERTO BUIZZA   *ECMWF*


!     MODIFICATIONS
!     -------------
!     ORIGINAL: 2 JUNE 1992

!     -----------------------------------------------------------------

!*    0. LOCAL VARIABLES.
!     -------------------

      PARAMETER (JPDIMZM=3)

      REAL ZRHO5(KLON,0:KLEV)
      REAL ZCPTGZ5(KLON,KLEV),ZGEO5(KLON,KLEV)
      REAL ZRDPHIF5(KLON,KLEV-1)
     &    ,ZL5(KLON,KLEV-1)
     &    ,ZRI25(KLON,KLEV-1)
      REAL ZM5(JPDIMZM*KLON,KLEV,-1:1)
      REAL ZSOL5(JPDIMZM*KLON,KLEV)

      REAL ZRHO(KLON,0:KLEV)
      REAL ZCPTGZ0(KLON,KLEV),ZGEO0(KLON,KLEV)
      REAL ZRDPHIF(KLON,KLEV-1)
      REAL ZSOL(JPDIMZM*KLON,KLEV)
      REAL ZCON(JPDIMZM*KLON,KLEV)

      REAL ZFC(KLEV)
      REAL ZRHS(JPDIMZM*KLON,KLEV)

!     -----------------------------------------------------------------

!*    1. INITIALIZE CONSTANTS.
!     ------------------------
      ZKAPPA=1.

!     1.1 PHYSICAL CONSTANTS


!     ASYMPTOTYC MIXING LENGHT

      ZLAM=RLAM/2.

!     LAND AND SEA ROUGHNESS

      ZLANDZ0=0.05
      ZSEAZ0=0.0005
      ZRGLAM=1./(RG*ZLAM)

!     TIME STEP

      ZDT=PTSPHY
      ZRATIODT=2.0
      ZHALFDT=MAX( (PTSPHY/ZRATIODT) , 1. )
      WRITE(NULOUT,'('' >> VDIFLCZ1TL: ZDT= '',E16.6)') ZDT
      WRITE(NULOUT,'('' >> VDIFLCZ1TL: ZHALFDT= '',E16.6)') ZHALFDT

!     PARAMETERS FOR THE TIME SCHEME

      ZALPHA = ALPHA
      ZBETA  = 1. - ZALPHA

!     1.2 ARGUMENTS FOR CALLING SUBROUTINE TRIDIA

      IFIRST=JPDIMZM*(KIDIA-1)+1
      IEND=JPDIMZM*KFDIA
      IDIM=JPDIMZM*KLON

!     1.3 VERTICAL FUNCTION FOR VERT DIFF

      INUL=4
      DO JLEV=1,KLEV
        ZZZ=(KLEV-JLEV)/(KLEV-INUL)
        IF(JLEV.GT.INUL) ZFC(JLEV) = 1. - ZZZ**2
        IF(JLEV.LE.INUL) ZFC(JLEV)=0.
      ENDDO

!     1.4 COEFFICIENTS FOR F(RI)

      ZX0 = 0.2
      ZA1 =-3./(2.*ZX0*ZX0*SQRT(ZX0))
      ZB1 = 5./(2.*ZX0*SQRT(ZX0))
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!     TRAJECTORY COMPUTATIONS
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*    2. DEFINE VARIABLES AND INITIALIZATION OF ZM5.
!     ----------------------------------------------

!     2.2 DEFINE S=CP(Q)*T+GZ


      DO JK=1,KLEV
        DO JLON=KIDIA,KFDIA
          ZGEO5(JLON,JK)=PAPHIF5(JLON,JK)-PAPHI5(JLON,KLEV)
          ZCPTGZ5(JLON,JK)=ZGEO5(JLON,JK)+PT5(JLON,JK)*PCP5(JLON,JK)
        ENDDO
      ENDDO

!     2.3 INVERSE OF THE FULL LEVEL GEOPOTENTIAL DIFFERENCES


      DO JLEV=1,KLEV-1
        DO JLON=KIDIA,KFDIA
          ZRDPHIF5(JLON,JLEV)=1./(PAPHIF5(JLON,JLEV+1)-PAPHIF5(JLON,
     &     JLEV))
        ENDDO
      ENDDO

!      2.4 DENSITY
!          RHO = P/(R*T)
!            R = (RD(1-Q)+RV*Q)


      DO JLEV=1,KLEV-1
        DO JLON=KIDIA,KFDIA
          ZRHO5(JLON,JLEV)=PAPH5(JLON,JLEV+1) /
     &     ( 0.5 * (PT5(JLON,JLEV)   * PR5(JLON,JLEV)  +
     &     PT5(JLON,JLEV+1) * PR5(JLON,JLEV+1)) )
        ENDDO
      ENDDO

      DO JLON=KIDIA,KFDIA
        ZRHO5(JLON,0)=PAPH5(JLON,1)/
     &   ( PT5(JLON,1)*PR5(JLON,1) )
        ZRHO5(JLON,KLEV)=PAPH5(JLON,KLEV+1)/
     &   ( PT5(JLON,KLEV)*PR5(JLON,KLEV) )
      ENDDO

!     2.5 INITIALIZE ZM5 AND RHS


      DO JLEV=1,KLEV
        DO JLON=KIDIA,KFDIA
          IU=JPDIMZM*(JLON-1)+1
          IV=IU+1
          IS=IU+2

          ZM5(IU,JLEV,-1)=0.
          ZM5(IU,JLEV, 0)=1.
          ZM5(IU,JLEV, 1)=0.

          ZRHS(IU,JLEV)=0.
          ZRHS(IV,JLEV)=0.
          ZRHS(IS,JLEV)=0.
        ENDDO
      ENDDO
!     -----------------------------------------------------------------

!*    3. LOOP ON INTERMEDIARY LEVELS.
!     -------------------------------
      DO JLEV=1,KLEV-1

        DO JLON=KIDIA,KFDIA
          IU=JPDIMZM*(JLON-1)+1
          IV=IU+1
          IS=IU+2

!     COMPUTATION OF THE DIFFUSION COEFFICIENT

!     -----------------------------------------------------------------
          IF(.NOT.LZMCON) THEN
!     -----------------------------------------------------------------

!         - MIXING LENGHT: L = K*PHI / (1+ K*PHI/(LAMBDA*G) )
!           WHERE PHI IS REFERRED TO THE SURFACE

            ZL5(JLON,JLEV) = RKAP*ZGEO5(JLON,JLEV)/
     &       ( 1. + ZRGLAM*RKAP*ZGEO5(JLON,JLEV) )

!         - DIFFUSION COEFFICIENT: K = L**2 * |DU/DZ| * (1+RI)**1/2
!           WHERE: RI = - (G * D(THETA)/dZ) / (THETA * |DU/DZ|**2)
!               THETA = POTENTIAL TEMPERATURE

            ZRIU = ( (PU5(JLON,JLEV+1) - PU5(JLON,JLEV))
     &       *(PU5(JLON,JLEV+1) - PU5(JLON,JLEV))
     &       +(PV5(JLON,JLEV+1) - PV5(JLON,JLEV))
     &       *(PV5(JLON,JLEV+1) - PV5(JLON,JLEV)) ) *
     &       ZRDPHIF5(JLON,JLEV)*ZRDPHIF5(JLON,JLEV)

            ZDSDPH = ( PCP5(JLON,JLEV+1)*PT5(JLON,JLEV+1) -
     &       PCP5(JLON,JLEV)  *PT5(JLON,JLEV)   ) *
     &       ZRDPHIF5(JLON,JLEV) + 1.

            ZRICPT = - 2.*ZDSDPH/
     &       ( PCP5(JLON,JLEV+1)*PT5(JLON,JLEV+1) +
     &       PCP5(JLON,JLEV)  *PT5(JLON,JLEV)   )

            ZRI25(JLON,JLEV) = ZRIU + ZRICPT

            IF(ZRI25(JLON,JLEV).GT.ZX0) THEN
              ZRI5 = RG * SQRT(ZRI25(JLON,JLEV))
            ELSEIF(ZRI25(JLON,JLEV).LE.ZX0.AND.
     &       ZRI25(JLON,JLEV).GE.0)      THEN
              ZRI5 = RG * ( ZA1 * ZRI25(JLON,JLEV)**3 +
     &         ZB1 * ZRI25(JLON,JLEV)**2 )
            ELSE
              ZRI5 = 0.
            ENDIF

            ZK = RG*RG*ZHALFDT*ZL5(JLON,JLEV)*ZL5(JLON,JLEV)*
     &       ZRI5*ZRHO5(JLON,JLEV)*ZRDPHIF5(JLON,JLEV)

            ZKU  = ZK*PRDELP5(JLON,JLEV)
            ZKL  = ZK*PRDELP5(JLON,JLEV+1)
!     -----------------------------------------------------------------
          ELSE
!     -----------------------------------------------------------------

!     VERT DIFF WITH CONSTANT COEFFICIENT

            ZKU = - ZKAPPA * ZHALFDT * ZFC(JLEV+1)
            ZKL = - ZKAPPA * ZHALFDT * ZFC(JLEV)
!     -----------------------------------------------------------------
          ENDIF
!     -----------------------------------------------------------------
          ZM5(IU,JLEV,0)    = ZM5(IU,JLEV,0)    - ZALPHA * ZKU
          ZM5(IU,JLEV,1)    = ZM5(IU,JLEV,1)    + ZALPHA * ZKU
          ZM5(IU,JLEV+1,-1) = ZM5(IU,JLEV+1,-1) + ZALPHA * ZKL
          ZM5(IU,JLEV+1,0)  = ZM5(IU,JLEV+1,0)  - ZALPHA * ZKL

!     DEFINE THE RHS OF THE TRIDIAGONAL PROBLEM

          ZRHS(IU,JLEV) = ZRHS(IU,JLEV)
     &     - ZKU * PU5(JLON,JLEV+1)
     &     + ZKU * PU5(JLON,JLEV)
          ZRHS(IU,JLEV+1) = ZRHS(IU,JLEV+1)
     &     + ZKL * PU5(JLON,JLEV+1)
     &     - ZKL * PU5(JLON,JLEV)

          ZRHS(IV,JLEV) = ZRHS(IV,JLEV)
     &     - ZKU * PV5(JLON,JLEV+1)
     &     + ZKU * PV5(JLON,JLEV)
          ZRHS(IV,JLEV+1) = ZRHS(IV,JLEV+1)
     &     + ZKL * PV5(JLON,JLEV+1)
     &     - ZKL * PV5(JLON,JLEV)

          ZRHS(IS,JLEV) = ZRHS(IS,JLEV)
     &     - ZKU * ZCPTGZ5(JLON,JLEV+1)
     &     + ZKU * ZCPTGZ5(JLON,JLEV)
          ZRHS(IS,JLEV+1) = ZRHS(IS,JLEV+1)
     &     + ZKL * ZCPTGZ5(JLON,JLEV+1)
     &     - ZKL * ZCPTGZ5(JLON,JLEV)

        ENDDO
      ENDDO
!     -----------------------------------------------------------------

!*    4. AS IN 3.: FILL IN DRY STATIC ZM.
!     -----------------------------------


!     4.1 DRY STATIC ENERGY


      DO JK=-1,1
        DO JLEV=1,KLEV
          DO JLON=KIDIA,KFDIA
            IU=JPDIMZM*(JLON-1)+1
            IS=IU+2
            ZM5(IS,JLEV,JK) = ZM5(IU,JLEV,JK)
          ENDDO
        ENDDO
      ENDDO
!     -----------------------------------------------------------------

!*    5. MOMENTUM FLUX THROUGH SURFACE.
!     ---------------------------------


      DO JLON=KIDIA,KFDIA
        IU=JPDIMZM*(JLON-1)+1
        IV=IU+1

!     COMPUTATION OF THE DRAG COEFFICIENT

!     -----------------------------------------------------------------
        IF(.NOT.LZMCON) THEN
!     -----------------------------------------------------------------

!         - SURFACE STRESS: TAU = CD * |DU/DZ|
!           WHERE: CD = RHO * L**2 * |DU/DZ| = RHO * USTAR**2
!           WITH:  USTAR = (CD * DU/DT) / RHO = CONSTANT
!                      L = K * (Z-Z0)
!           THAT IS: USTAR = (K/(LN(1+Z/Z0)) * U

          ZZ0=PITM(JLON)*ZLANDZ0+(1.-PITM(JLON))*ZSEAZ0
          ZRGZ0 = 1./(RG*ZZ0)

          ZCD=RKAP/LOG(1.+ZGEO5(JLON,KLEV)*ZRGZ0)
          ZCD2 = ZCD*ZCD

          ZFLU = RG*ZHALFDT * PRDELP5(JLON,KLEV) *
     &     ZCD2*ZRHO5(JLON,KLEV) *
     &     SQRT( PU5(JLON,KLEV)*PU5(JLON,KLEV) +
     &     PV5(JLON,KLEV)*PV5(JLON,KLEV) )
!     -----------------------------------------------------------------
        ELSE
!     -----------------------------------------------------------------

!     SURFACE DRAG WITH CONSTANT COEFFICIENT

          ZFLU = + ZKAPPA * ZDT * ZFC(KLEV)
!     -----------------------------------------------------------------
        ENDIF
!     -----------------------------------------------------------------

!     ADD SURFACE DRAG TO THE ZM MATRIX AT LEVEL KLEV FOR U-COMPONENT

        ZM5(IU,KLEV,0) = ZM5(IU,KLEV,0) + ZALPHA * ZFLU

!     ADD TERM TO THE RHS

        ZRHS(IU,KLEV)=ZRHS(IU,KLEV) - ZFLU * PU5(JLON,KLEV)
        ZRHS(IV,KLEV)=ZRHS(IV,KLEV) - ZFLU * PV5(JLON,KLEV)

      ENDDO
!     -----------------------------------------------------------------

!*    6. FILL IN V-DIFF
!     ------------------


      DO JLEV=1,KLEV

        DO JLON=KIDIA,KFDIA
          IU = JPDIMZM*(JLON -1) + 1
          IV = IU + 1
          IS = IU + 2

!     V-MATRICES

          ZM5(IV,JLEV,-1) = ZM5(IU,JLEV,-1)
          ZM5(IV,JLEV, 0) = ZM5(IU,JLEV, 0)
          ZM5(IV,JLEV, 1) = ZM5(IU,JLEV, 1)

!     ADD TERM TO THE RHS

          ZRHS(IU,JLEV) = PU5(JLON,JLEV)     + ZBETA * ZRHS(IU,JLEV)
          ZRHS(IV,JLEV) = PV5(JLON,JLEV)     + ZBETA * ZRHS(IV,JLEV)
          ZRHS(IS,JLEV) = ZCPTGZ5(JLON,JLEV) + ZBETA * ZRHS(IS,JLEV)
        ENDDO

      ENDDO
!     -----------------------------------------------------------------

!*    7. SOLVE LINEAR SYSTEMS AND COMPUTE TENDENCIES.
!     -----------------------------------------------


      CALL TRIDIALCZ(ZM5,ZRHS,ZSOL5,KLEV,IDIM,IFIRST,IEND)
!     -----------------------------------------------------------------

!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
!     8. PERTURBATIONS
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------


!     9. DEFINE S=CP(Q)*T+GZ.
!     ------------------------


      DO JK=1,KLEV
        DO JLON=KIDIA,KFDIA
          ZGEO0(JLON,JK)=PAPHIF(JLON,JK)-PAPHI(JLON,KLEV)
          ZCPTGZ0(JLON,JK)=ZGEO0(JLON,JK)+PT5(JLON,JK) * PCP(JLON,JK)+
     &     PT0(JLON,JK) * PCP5(JLON,JK)
        ENDDO
      ENDDO

!     10.INVERSE OF THE FULL LEVEL GEOPOTENTIAL DIFFERENCES.
!     ------------------------------------------------------


      DO JLEV=1,KLEV-1
        DO JLON=KIDIA,KFDIA
          ZRDPHIF(JLON,JLEV)=-(PAPHIF(JLON,JLEV+1) - PAPHIF(JLON,
     &     JLEV)) *
     &     ZRDPHIF5(JLON,JLEV)*ZRDPHIF5(JLON,JLEV)
        ENDDO
      ENDDO

!     11. DENSITY


      DO JLEV=1,KLEV-1
        DO JLON=KIDIA,KFDIA
          ZTU5=PT5(JLON,JLEV)   * PR5(JLON,JLEV)
          ZTL5=PT5(JLON,JLEV+1) * PR5(JLON,JLEV+1)

          ZTU=PT5(JLON,JLEV)   * PR(JLON,JLEV) +
     &     PT0(JLON,JLEV)    * PR5(JLON,JLEV)
          ZTL=PT5(JLON,JLEV+1) * PR(JLON,JLEV+1) +
     &     PT0(JLON,JLEV+1)  * PR5(JLON,JLEV+1)

          ZRHO(JLON,JLEV) = PAPH0(JLON,JLEV+1)/(0.5*(ZTU5+ZTL5)) -
     &     ( PAPH5(JLON,JLEV+1)/(0.5*(ZTU5+ZTL5)) ) *
     &     ( (ZTU+ZTL)/(ZTU5+ZTL5) )
        ENDDO
      ENDDO

      DO JLON=KIDIA,KFDIA
        ZT15 = PT5(JLON,1)*PR5(JLON,1)
        ZTKLEV5 = PT5(JLON,KLEV)*PR5(JLON,KLEV)

        ZT1  = PT5(JLON,1)*PR(JLON,1) + PT0(JLON,1)*PR5(JLON,1)
        ZTKLEV = PT5(JLON,KLEV) * PR(JLON,KLEV) +
     &   PT0(JLON,KLEV)  * PR5(JLON,KLEV)

        ZRHO(JLON,0) = PAPH0(JLON,1)/ZT15 -
     &   (PAPH5(JLON,1)/ZT15) * (ZT1/ZT15)
        ZRHO(JLON,KLEV) = PAPH0(JLON,KLEV+1)/ZTKLEV5 -
     &   (PAPH5(JLON,KLEV+1)/ZTKLEV5) * (ZTKLEV/ZTKLEV5)
      ENDDO

!*    12. INITIALIZE ZCON AND RHS.
!     ----------------------------


      DO JLEV=1,KLEV
        DO JLON=KIDIA,KFDIA
          IU=JPDIMZM*(JLON-1)+1
          IV=IU+1
          IS=IU+2
          ZCON(IU,JLEV)=0.
          ZCON(IV,JLEV)=0.
          ZCON(IS,JLEV)=0.

          ZRHS(IU,JLEV) = 0.
          ZRHS(IV,JLEV) = 0.
          ZRHS(IS,JLEV) = 0.
        ENDDO
      ENDDO
!     -----------------------------------------------------------------

!*    13. LOOP ON INTERMEDIARY LEVELS.
!     -------------------------------

      DO JLEV=1,KLEV-1

        DO JLON=KIDIA,KFDIA
          IU=JPDIMZM*(JLON-1)+1
          IV=IU+1
          IS=IU+2

!     COMPUTATION OF THE DIFFUSION COEFFICIENT

!     -----------------------------------------------------------------
          IF(.NOT.LZMCON) THEN
!     -----------------------------------------------------------------

!         - MIXING LENGHT: L = K*PHI / (1+ K*PHI/(LAMBDA*G) )
!           WHERE PHI IS REFERRED TO THE SURFACE

            ZCPTU5 = PCP5(JLON,JLEV  )*PT5(JLON,JLEV  )
            ZCPTL5 = PCP5(JLON,JLEV+1)*PT5(JLON,JLEV+1)
            ZDSDPH5 = (ZCPTL5-ZCPTU5)*ZRDPHIF5(JLON,JLEV) + 1.
            ZRICPT5 = - 2. * ZDSDPH5/(ZCPTU5+ZCPTL5)
            IF(ZRI25(JLON,JLEV).GT.ZX0) THEN
              ZRI5 = RG * SQRT(ZRI25(JLON,JLEV))
            ELSEIF(ZRI25(JLON,JLEV).LE.ZX0.AND.
     &       ZRI25(JLON,JLEV).GE.0)      THEN
              ZRI5 = RG * ( ZA1 * ZRI25(JLON,JLEV)**3 +
     &         ZB1 * ZRI25(JLON,JLEV)**2 )
            ELSE
              ZRI5 = 0.
            ENDIF
            ZK5 = RG*RG*ZHALFDT *ZL5(JLON,JLEV)*ZL5(JLON,JLEV)*
     &       ZRI5*ZRHO5(JLON,JLEV)*ZRDPHIF5(JLON,JLEV)
            ZKU5 = ZK5*PRDELP5(JLON,JLEV)
            ZKL5 = ZK5*PRDELP5(JLON,JLEV+1)

!     MIXING LENGHT

            ZL = - ZL5(JLON,JLEV) *
     &       ( (ZRGLAM*RKAP*ZGEO0(JLON,JLEV))/
     &       (1.+ZRGLAM*RKAP*ZGEO5(JLON,JLEV)) )
     &       + ( (RKAP*ZGEO0(JLON,JLEV))/
     &       (1.+ZRGLAM*RKAP*ZGEO5(JLON,JLEV)) )

!         - DIFFUSION COEFFICIENT: K = L**2 * |DU/DZ| * (1+RI)**1/2
!           WHERE: RI = - (G * D(THETA)/dZ) / (THETA * |DU/DZ|**2)
!               THETA = POTENTIAL TEMPERATURE

            ZRIU = 2. * ( ( PU5(JLON,JLEV+1) - PU5(JLON,JLEV) )
     &       *( PU0(JLON,JLEV+1) - PU0(JLON,JLEV) )
     &       +( PV5(JLON,JLEV+1) - PV5(JLON,JLEV) )
     &       *( PV0(JLON,JLEV+1) - PV0(JLON,JLEV) ) )
     &       * ZRDPHIF5(JLON,JLEV) * ZRDPHIF5(JLON,JLEV)
     &       + 2. * ( ( PU5(JLON,JLEV+1) - PU5(JLON,JLEV) )
     &       *( PU5(JLON,JLEV+1) - PU5(JLON,JLEV) )
     &       +( PV5(JLON,JLEV+1) - PV5(JLON,JLEV) )
     &       *( PV5(JLON,JLEV+1) - PV5(JLON,JLEV) ) )
     &       * ZRDPHIF5(JLON,JLEV) * ZRDPHIF(JLON,JLEV)

            ZCPTU = PCP5(JLON,JLEV  ) * PT0(JLON,JLEV  ) +
     &       PCP(JLON,JLEV   ) * PT5(JLON,JLEV  )
            ZCPTL = PCP5(JLON,JLEV+1) * PT0(JLON,JLEV+1) +
     &       PCP(JLON,JLEV+1)  * PT5(JLON,JLEV+1)

            ZDSDPH = (ZCPTL5-ZCPTU5) * ZRDPHIF(JLON,JLEV) +
     &       (ZCPTL-ZCPTU)   * ZRDPHIF5(JLON,JLEV)

            ZRICPT = - 2. * ( ZDSDPH/(ZCPTU5+ZCPTL5) -
     &       (ZDSDPH5*(ZCPTU+ZCPTL)) /
     &       ((ZCPTU5+ZCPTL5)*(ZCPTU5+ZCPTL5)) )

            ZRI2=ZRIU+ZRICPT
            IF(ZRI25(JLON,JLEV).GT.ZX0) THEN
              ZRI = 0.5*RG*ZRI2/SQRT(ZRI25(JLON,JLEV))
            ELSEIF(ZRI25(JLON,JLEV).LE.ZX0.AND.
     &       ZRI25(JLON,JLEV).GE.0)      THEN
              ZRI  = RG * (3. * ZA1 * ZRI2 * ZRI25(JLON,JLEV)**2 +
     &         2. * ZB1 * ZRI2 * ZRI25(JLON,JLEV)    )
            ELSE
              ZRI = 0.
            ENDIF

            ZK = RG*RG*ZHALFDT *
     &       ( 2.*ZL5(JLON,JLEV)*ZL*
     &       ZRI5*ZRHO5(JLON,JLEV)*ZRDPHIF5(JLON,JLEV)
     &       + ZL5(JLON,JLEV)*ZL5(JLON,JLEV)*
     &       ZRI*ZRHO5(JLON,JLEV)*ZRDPHIF5(JLON,JLEV)
     &       + ZL5(JLON,JLEV)*ZL5(JLON,JLEV)*
     &       ZRI5*ZRHO(JLON,JLEV)*ZRDPHIF5(JLON,JLEV)
     &       + ZL5(JLON,JLEV)*ZL5(JLON,JLEV)*
     &       ZRI5*ZRHO5(JLON,JLEV)*ZRDPHIF(JLON,JLEV) )

            ZKU  = ZK5*PRDELP(JLON,JLEV)   + ZK*PRDELP5(JLON,JLEV)
            ZKL  = ZK5*PRDELP(JLON,JLEV+1) + ZK*PRDELP5(JLON,JLEV+1)
!     -----------------------------------------------------------------
          ELSE
!     -----------------------------------------------------------------

!     VERT DIFF WITH CONSTANT COEFFICIENT

            ZKU5 = - ZKAPPA * ZHALFDT * ZFC(JLEV+1)
            ZKL5 = - ZKAPPA * ZHALFDT * ZFC(JLEV)



            ZKU = 0.
            ZKL = 0.
!     -----------------------------------------------------------------
          ENDIF
!     -----------------------------------------------------------------

!     DEFINE THE RHS OF THE TRIDIAGONAL PROBLEM

!     -----------------------------------------------------------------
          ZRHS(IU,JLEV) = ZRHS(IU,JLEV)
     &     - ZKU5 * PU0(JLON,JLEV+1)
     &     + ZKU5 * PU0(JLON,JLEV)
          ZRHS(IU,JLEV+1) = ZRHS(IU,JLEV+1)
     &     + ZKL5 * PU0(JLON,JLEV+1)
     &     - ZKL5 * PU0(JLON,JLEV)

          ZRHS(IV,JLEV) = ZRHS(IV,JLEV)
     &     - ZKU5 * PV0(JLON,JLEV+1)
     &     + ZKU5 * PV0(JLON,JLEV)
          ZRHS(IV,JLEV+1) = ZRHS(IV,JLEV+1)
     &     + ZKL5 * PV0(JLON,JLEV+1)
     &     - ZKL5 * PV0(JLON,JLEV)

          ZRHS(IS,JLEV) = ZRHS(IS,JLEV)
     &     - ZKU5 * ZCPTGZ0(JLON,JLEV+1)
     &     + ZKU5 * ZCPTGZ0(JLON,JLEV)
          ZRHS(IS,JLEV+1) = ZRHS(IS,JLEV+1)
     &     + ZKL5 * ZCPTGZ0(JLON,JLEV+1)
     &     - ZKL5 * ZCPTGZ0(JLON,JLEV)

!     DEFINE THE CONTRIBUTION TO THE RHS EQUATION DUE TO THE TRAJESTORY

          ZCON(IU,JLEV) = ZCON(IU,JLEV)
     &     - ZKU * ( ZALPHA * ZSOL5(IU,JLEV+1) +
     &     ZBETA  * PU5(JLON,JLEV+1) )
     &     + ZKU * ( ZALPHA * ZSOL5(IU,JLEV) +
     &     ZBETA  * PU5(JLON,JLEV) )
          ZCON(IU,JLEV+1) = ZCON(IU,JLEV+1)
     &     + ZKL * ( ZALPHA * ZSOL5(IU,JLEV+1) +
     &     ZBETA  * PU5(JLON,JLEV+1) )
     &     - ZKL * ( ZALPHA * ZSOL5(IU,JLEV) +
     &     ZBETA  * PU5(JLON,JLEV) )

          ZCON(IV,JLEV) = ZCON(IV,JLEV)
     &     - ZKU * ( ZALPHA * ZSOL5(IV,JLEV+1) +
     &     ZBETA  * PV5(JLON,JLEV+1) )
     &     + ZKU * ( ZALPHA * ZSOL5(IV,JLEV) +
     &     ZBETA  * PV5(JLON,JLEV) )
          ZCON(IV,JLEV+1) = ZCON(IV,JLEV+1)
     &     + ZKL * ( ZALPHA * ZSOL5(IV,JLEV+1) +
     &     ZBETA  * PV5(JLON,JLEV+1) )
     &     - ZKL * ( ZALPHA * ZSOL5(IV,JLEV) +
     &     ZBETA  * PV5(JLON,JLEV) )

          ZCON(IS,JLEV) = ZCON(IS,JLEV)
     &     - ZKU * ( ZALPHA * ZSOL5(IS,JLEV+1)     +
     &     ZBETA  * ZCPTGZ5(JLON,JLEV+1) )
     &     + ZKU * ( ZALPHA * ZSOL5(IS,JLEV)     +
     &     ZBETA  * ZCPTGZ5(JLON,JLEV) )
          ZCON(IS,JLEV+1) = ZCON(IS,JLEV+1)
     &     + ZKL * ( ZALPHA * ZSOL5(IS,JLEV+1)     +
     &     ZBETA  * ZCPTGZ5(JLON,JLEV+1) )
     &     - ZKL * ( ZALPHA * ZSOL5(IS,JLEV)     +
     &     ZBETA  * ZCPTGZ5(JLON,JLEV) )

        ENDDO
      ENDDO
!     -----------------------------------------------------------------

!*    15. MOMENTUM FLUX THROUGH SURFACE.
!     ----------------------------------


      DO JLON=KIDIA,KFDIA
        IU=JPDIMZM*(JLON-1)+1
        IV=IU+1

!     COMPUTATION OF THE DRAG COEFFICIENT

!     -----------------------------------------------------------------
        IF(.NOT.LZMCON) THEN
!     -----------------------------------------------------------------

!         - SURFACE STRESS: TAU = CD * |DU/DZ|
!           WHERE: CD = RHO * L**2 * |DU/DZ| = RHO * USTAR**2
!           WITH:  USTAR = (CD * DU/DT) / RHO = CONSTANT
!                      L = K * (Z-Z0)
!           THAT IS: USTAR = (K/(LN(1+Z/Z0)) * U

          ZZ0=PITM(JLON)*ZLANDZ0+(1.-PITM(JLON))*ZSEAZ0
          ZRGZ0 = 1./(RG*ZZ0)

          ZCD5 = RKAP/LOG(1.+ZGEO5(JLON,KLEV)*ZRGZ0)
          ZCD25 = ZCD5*ZCD5
          ZFL25 = SQRT( PU5(JLON,KLEV)*PU5(JLON,KLEV) +
     &     PV5(JLON,KLEV)*PV5(JLON,KLEV) )
          ZFLU5= RG*ZHALFDT * PRDELP5(JLON,KLEV) *
     &     ZCD25*ZRHO5(JLON,KLEV) * ZFL25



          ZCD = - ( RKAP*ZGEO0(JLON,KLEV)*ZRGZ0 ) /
     &     ( ( (LOG(1.+ZGEO5(JLON,KLEV)*ZRGZ0))**2 ) *
     &     ( 1.+ZGEO5(JLON,KLEV)*ZRGZ0 )            )

          ZCD2 = 2.*ZCD5*ZCD

          ZFL2 = ( PU5(JLON,KLEV)*PU0(JLON,KLEV) +
     &     PV5(JLON,KLEV)*PV0(JLON,KLEV) ) / ZFL25

          ZFLU = RG*ZHALFDT *
     &     ( PRDELP(JLON,KLEV) * ZCD25 * ZRHO5(JLON,KLEV) * ZFL25
     &     + PRDELP5(JLON,KLEV) * ZCD2 * ZRHO5(JLON,KLEV) * ZFL25
     &     + PRDELP5(JLON,KLEV) * ZCD25 * ZRHO(JLON,KLEV) * ZFL25
     &     + PRDELP5(JLON,KLEV) * ZCD25 * ZRHO5(JLON,KLEV) * ZFL2 )
!     -----------------------------------------------------------------
        ELSE
!     -----------------------------------------------------------------

!     SURFACE DRAG WITH CONSTANT COEFFICIENT

          ZFLU5 = + ZKAPPA * ZDT * ZFC(KLEV)
          ZFLU = 0.
!     -----------------------------------------------------------------
        ENDIF
!     -----------------------------------------------------------------

!     ADD TERM TO THE RHS

        ZRHS(IU,KLEV)=ZRHS(IU,KLEV) - ZFLU5 * PU0(JLON,KLEV)
        ZRHS(IV,KLEV)=ZRHS(IV,KLEV) - ZFLU5 * PV0(JLON,KLEV)

!     TRAJECTORY CONTRIBUTIONS

        ZCON(IU,KLEV) = ZCON(IU,KLEV)
     &   - ZFLU * ( ZALPHA * ZSOL5(IU,KLEV) +
     &   ZBETA  * PU5(JLON,KLEV) )
        ZCON(IV,KLEV) = ZCON(IV,KLEV)
     &   - ZFLU * ( ZALPHA * ZSOL5(IV,KLEV) +
     &   ZBETA  * PV5(JLON,KLEV) )
      ENDDO
!     -----------------------------------------------------------------

!     17. COMPUTE THE RHS FOR THE TIME-9 VARIABLES TRIDIAGONAL PROBLEM


      DO JLEV=1,KLEV
        DO JLON=KIDIA,KFDIA
          IU = JPDIMZM*(JLON -1) + 1
          IV = IU + 1
          IS = IU + 2
          ZRHS(IU,JLEV) = PU0(JLON,JLEV)
     &     + ZBETA * ZRHS(IU,JLEV) + ZCON(IU,JLEV)
          ZRHS(IV,JLEV) = PV0(JLON,JLEV)
     &     + ZBETA * ZRHS(IV,JLEV) + ZCON(IV,JLEV)
          ZRHS(IS,JLEV) = ZCPTGZ0(JLON,JLEV)
     &     + ZBETA * ZRHS(IS,JLEV) + ZCON(IS,JLEV)
        ENDDO
      ENDDO
!     -----------------------------------------------------------------

!     18. SOLVE THE TRIDIAGONAL PROBLEM FOR THE TIME-9 VARIABLES
!     ----------------------------------------------------------

      CALL TRIDIALCZ(ZM5,ZRHS,ZSOL,KLEV,IDIM,IFIRST,IEND)
!     -----------------------------------------------------------------

!     20. INCREMENTS COMPUTATION
!         - CP IS CONSTANT SINCE Q HAS NO VERT DIFF
!         - GEOM1 IS CONSIDERED CONSTANT
!         - ZSOL5 ARE THE TIME-5 VARIABLES AT TIME T+DT


      DO JLEV=1,KLEV

        DO JLON=KIDIA,KFDIA
          IU = JPDIMZM*(JLON -1) + 1
          IV = IU + 1
          IS = IU + 2

!     COMPUTE INCREMENTS DUE TO VERT DIFF
!     (TEMPERATURE INCREMENTS IN IS POSITION)

          ZSOL(IU,JLEV) =  ZSOL(IU,JLEV) - PU0(JLON,JLEV)
          ZSOL(IV,JLEV) =  ZSOL(IV,JLEV) - PV0(JLON,JLEV)
          ZSOL(IS,JLEV) = ( ZSOL(IS,JLEV)-ZGEO0(JLON,JLEV) )
     &     / PCP5(JLON,JLEV)
     &     - ( PCP(JLON,JLEV) * (ZSOL5(IS,JLEV)-ZGEO5(JLON,JLEV)) )
     &     / ( PCP5(JLON,JLEV)*PCP5(JLON,JLEV) )
     &     - PT0(JLON,JLEV)
        ENDDO

      ENDDO
!     -----------------------------------------------------------------

!     21. UPDATE VARIABLES


      DO JLEV=1,KLEV

        DO JLON=KIDIA,KFDIA
          IU = JPDIMZM*(JLON -1) + 1
          IV = IU + 1
          IS = IU + 2

          PUT1(JLON,JLEV) = PUT1(JLON,JLEV)+ZRATIODT*ZSOL(IU,JLEV)
          PVT1(JLON,JLEV) = PVT1(JLON,JLEV)+ZRATIODT*ZSOL(IV,JLEV)
          PTT1(JLON,JLEV) = PTT1(JLON,JLEV)+ZRATIODT*ZSOL(IS,JLEV)

        ENDDO
      ENDDO
!     -----------------------------------------------------------------
 9910 FORMAT(' >> VDIFLCZTL: CONTROL')
 9920 FORMAT(' JLON,JLEV,IU,IV,IS= ',5(1X,I4))
 9930 FORMAT(' U-COMPONENT: T-1, T+1= ',2(1X,E16.6))
 9931 FORMAT(' V-COMPONENT: T-1, T+1= ',2(1X,E16.6))
 9932 FORMAT(' STATIC ENER: T-1, T+1= ',2(1X,E16.6))
 9934 FORMAT(' TEMPERATURE: T-1, T+1= ',2(1X,E16.6))
 9971 FORMAT(' U-COMP ZM= ',(1X,E16.6))
 9972 FORMAT(' V-COMP ZM= ',(1X,E16.6))
 9973 FORMAT(' STA EN ZM= ',(1X,E16.6))
!     -----------------------------------------------------------------
      RETURN
      END SUBROUTINE VDIFLCZ1TL
!     -----------------------------------------------------------------

