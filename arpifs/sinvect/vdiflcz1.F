!-----------------------------------------------------------------------
      SUBROUTINE VDIFLCZ1 (KIDIA, KFDIA, KLON, KLEV
     &                   ,PTSPHY
     &                   ,PITM
! TIME T VARIABLES:
     &              ,PAPHI
     &              ,PAPHIF, PCP, PR, PRDELP
     &              ,PU0, PV0, PT0, PAPH0
! OUTPUT UPDATED VARIABLES:
     &                   ,PUT1,PVT1,PTT1)
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOEVDF   , ONLY : RLAM     ,RKAP
      USE YOMCST   , ONLY : RG
      USE YOPHLC   , ONLY : ALPHA    ,LCZDEB   ,LZMCON

      IMPLICIT LOGICAL (L)

      INTEGER KIDIA, KFDIA, KLON, KLEV
      REAL    PTSPHY
      REAL    PAPH0(KLON,KLEV+1)
      REAL    PAPHI(KLON,0:KLEV)
      REAL    PAPHIF(KLON,KLEV), PCP(KLON,KLEV), PR(KLON,KLEV)
     &       ,PRDELP(KLON,KLEV)
     &       ,PU0(KLON,KLEV), PV0(KLON,KLEV), PT0(KLON,KLEV)
      REAL    PITM(KLON)

      REAL    PUT1(KLON,KLEV), PVT1(KLON,KLEV)
     &       ,PTT1(KLON,KLEV)

!**** *VDIFLCZ* - SURFACE DRAG AND VERTICAL DIFFUSION SCHEME


!     PURPOSE.
!     --------
!         TO COMPUTE THE FLUXES OF U, V, S=CP*T+PHI AND Q DUE TO THE VERTICAL
!     DIFFUSION AND THE SURFACE DRAG.

!     INTERFACE.
!     ----------
!        *CALL* *VDIFLCZ(......)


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

!     ROBERTO BUIZZA and FRANCO MOLTENI  *ECMWF*


!     MODIFICATIONS
!     -------------
!     ORIGINAL: 2 JUNE 1992

!     -----------------------------------------------------------------

!*    0. LOCAL VARIABLES.
!     -------------------

      PARAMETER (JPDIMZM=3)
      REAL ZRHO(KLON,0:KLEV)
      REAL ZCPTGZ0(KLON,KLEV),ZGEO0(KLON,KLEV)
      REAL ZRDPHIF(KLON,KLEV-1)
      REAL ZM(JPDIMZM*KLON,KLEV,-1:1)
      REAL ZSOL(JPDIMZM*KLON,KLEV)
     &    ,ZRHS(JPDIMZM*KLON,KLEV)
      REAL ZFC(KLEV)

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
      WRITE(NULOUT,'('' >> VDIFLCZ1: ZDT= '',E16.6)') ZDT
      WRITE(NULOUT,'('' >> VDIFLCZ1: ZHALFDT= '',E16.6)') ZHALFDT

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
!     -----------------------------------------------------------------

!     2. DEFINE VARIABLES.
!     --------------------

!     2.1 DEFINE S=CP(Q)*T+GZ


      DO JLEV=1,KLEV
        DO JLON=KIDIA,KFDIA
          ZGEO0(JLON,JLEV)=PAPHIF(JLON,JLEV)-PAPHI(JLON,KLEV)
          ZCPTGZ0(JLON,JLEV)=ZGEO0(JLON,JLEV)+PT0(JLON,JLEV)*PCP(JLON,
     &     JLEV)
        ENDDO
      ENDDO

!     2.2 INVERSE OF THE FULL LEVEL GEOPOTENTIAL DIFFERENCES


      DO JLEV=1,KLEV-1
        DO JLON=KIDIA,KFDIA
          ZRDPHIF(JLON,JLEV)=1./(PAPHIF(JLON,JLEV+1) - PAPHIF(JLON,
     &     JLEV))
        ENDDO
      ENDDO

!      2.3 DENSITY
!          RHO = P/(R*T)
!            R = (RD(1-Q)+RV*Q)


      DO JLEV=1,KLEV-1
        DO JLON=KIDIA,KFDIA
          ZRHO(JLON,JLEV)=PAPH0(JLON,JLEV+1) /
     &     ( 0.5 * (PT0(JLON,JLEV)   * PR(JLON,JLEV)  +
     &     PT0(JLON,JLEV+1) * PR(JLON,JLEV+1)) )
        ENDDO
      ENDDO

      DO JLON=KIDIA,KFDIA
        ZRHO(JLON,0)=PAPH0(JLON,1)/
     &   ( PT0(JLON,1)*PR(JLON,1) )
        ZRHO(JLON,KLEV)=PAPH0(JLON,KLEV+1)/
     &   ( PT0(JLON,KLEV)*PR(JLON,KLEV) )
      ENDDO

!     2.4 INITIALIZE ZM AND RHS


      DO JLEV=1,KLEV
        DO JLON=KIDIA,KFDIA
          IU=JPDIMZM*(JLON-1)+1
          IV=IU+1
          IS=IU+2
          ZM(IU,JLEV,-1)=0.
          ZM(IU,JLEV, 0)=1.
          ZM(IU,JLEV, 1)=0.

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

            ZL = RKAP*ZGEO0(JLON,JLEV)/
     &       ( 1. + ZRGLAM*RKAP*ZGEO0(JLON,JLEV) )

!         - DIFFUSION COEFFICIENT: K = L**2 * |DU/DZ| * (1+RI)**1/2
!           WHERE: RI = - (G * D(THETA)/dZ) / (THETA * |DU/DZ|**2)
!               THETA = POTENTIAL TEMPERATURE

            ZRIU = ( (PU0(JLON,JLEV+1) - PU0(JLON,JLEV))
     &       *(PU0(JLON,JLEV+1) - PU0(JLON,JLEV))
     &       +(PV0(JLON,JLEV+1) - PV0(JLON,JLEV))
     &       *(PV0(JLON,JLEV+1) - PV0(JLON,JLEV)) ) *
     &       ZRDPHIF(JLON,JLEV)*ZRDPHIF(JLON,JLEV)

            ZDSDPH = ( PCP(JLON,JLEV+1)*PT0(JLON,JLEV+1) -
     &       PCP(JLON,JLEV)  *PT0(JLON,JLEV)   ) *
     &       ZRDPHIF(JLON,JLEV) + 1.

            ZRICPT = - 2.*ZDSDPH/
     &       ( PCP(JLON,JLEV+1)*PT0(JLON,JLEV+1) +
     &       PCP(JLON,JLEV)  *PT0(JLON,JLEV)   )

            ZRI2 = ZRIU + ZRICPT

            IF(ZRI2.GT.ZX0) THEN
              ZRI = RG * SQRT(ZRI2)
            ELSEIF(ZRI2.LE.ZX0.AND.ZRI2.GE.0) THEN
              ZRI = RG * ( ZA1 * ZRI2**3 + ZB1 * ZRI2**2 )
            ELSE
              ZRI = 0.
            ENDIF

            ZK=RG*RG*ZHALFDT*ZL*ZL*ZRI*ZRHO(JLON,JLEV)*ZRDPHIF(JLON,
     &       JLEV)

            ZKU  = ZK*PRDELP(JLON,JLEV)
            ZKL  = ZK*PRDELP(JLON,JLEV+1)
!     -----------------------------------------------------------------
          ELSE
!     -----------------------------------------------------------------

!     VERT DIFF WITH CONSTANT COEFFICIENT

            ZKU = - ZKAPPA * ZHALFDT * ZFC(JLEV+1)
            ZKL = - ZKAPPA * ZHALFDT * ZFC(JLEV)
!     -----------------------------------------------------------------
          ENDIF
!     -----------------------------------------------------------------
          IF(LCZDEB) THEN
            IF(ZKU.NE.0.) THEN
              WRITE(NULOUT,9920) JLON,KLEV,IU
              WRITE(NULOUT,'('' >> VDIFLCZ1: ZKU, ZKL='',
     &         2(1X,E16.6))') ZKU,ZKL
            ENDIF
          ENDIF
!     -----------------------------------------------------------------
          ZM(IU,JLEV,0)    = ZM(IU,JLEV,0)    - ZALPHA * ZKU
          ZM(IU,JLEV,1)    = ZM(IU,JLEV,1)    + ZALPHA * ZKU
          ZM(IU,JLEV+1,-1) = ZM(IU,JLEV+1,-1) + ZALPHA * ZKL
          ZM(IU,JLEV+1,0)  = ZM(IU,JLEV+1,0)  - ZALPHA * ZKL

!     DEFINE THE RHS OF THE TRIDIAGONAL PROBLEM

          ZRHS(IU,JLEV) = ZRHS(IU,JLEV)
     &     - ZKU * PU0(JLON,JLEV+1)
     &     + ZKU * PU0(JLON,JLEV)
          ZRHS(IU,JLEV+1) = ZRHS(IU,JLEV+1)
     &     + ZKL * PU0(JLON,JLEV+1)
     &     - ZKL * PU0(JLON,JLEV)

          ZRHS(IV,JLEV) = ZRHS(IV,JLEV)
     &     - ZKU * PV0(JLON,JLEV+1)
     &     + ZKU * PV0(JLON,JLEV)
          ZRHS(IV,JLEV+1) = ZRHS(IV,JLEV+1)
     &     + ZKL * PV0(JLON,JLEV+1)
     &     - ZKL * PV0(JLON,JLEV)

          ZRHS(IS,JLEV) = ZRHS(IS,JLEV)
     &     - ZKU * ZCPTGZ0(JLON,JLEV+1)
     &     + ZKU * ZCPTGZ0(JLON,JLEV)
          ZRHS(IS,JLEV+1) = ZRHS(IS,JLEV+1)
     &     + ZKL * ZCPTGZ0(JLON,JLEV+1)
     &     - ZKL * ZCPTGZ0(JLON,JLEV)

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
            ZM(IS,JLEV,JK) = ZM(IU,JLEV,JK)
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
!        ZTEST=(1.+ZGEO0(JLON,KLEV)*ZRGZ0)
!        IF(ZTEST.LE.1.) THEN
!           WRITE(NULOUT,'('' >> VDIFLCZ1: ZTEST.LE.1'')')
!           WRITE(NULOUT,'('' JLON, ZGEO0,ZTEST= '',I3,2(1X,E16.6))')
!    2       JLON,ZGEO0(JLON,KLEV),ZTEST
!           ZTEST=2.
!        ENDIF
!        ZCD=RKAP/LOG(ZTEST)
          ZCD=RKAP/LOG(1.+ZGEO0(JLON,KLEV)*ZRGZ0)
          ZCD2 = ZCD*ZCD

          ZFLU = RG*ZHALFDT * PRDELP(JLON,KLEV) *
     &     ZCD2*ZRHO(JLON,KLEV) *
     &     SQRT( PU0(JLON,KLEV)*PU0(JLON,KLEV) +
     &     PV0(JLON,KLEV)*PV0(JLON,KLEV) )
!     -----------------------------------------------------------------
        ELSE
!     -----------------------------------------------------------------

!     SURFACE DRAG WITH CONSTANT COEFFICIENT

          ZFLU = + ZKAPPA * ZDT * ZFC(KLEV)
!     -----------------------------------------------------------------
        ENDIF
!     -----------------------------------------------------------------
        IF(LCZDEB) THEN
          IF(ZFLU.NE.0.) THEN
            WRITE(NULOUT,9920) JLON,KLEV,IU
            WRITE(NULOUT,'('' >> VDIFLCZ1: ZFLU='',
     &         1(1X,E16.6))') ZFLU
          ENDIF
        ENDIF

!     ADD SURFACE DRAG TO THE ZM MATRIX AT LEVEL KLEV FOR U-COMPONENT

        ZM(IU,KLEV,0) = ZM(IU,KLEV,0) + ZALPHA * ZFLU

!     ADD TERM TO THE RHS

        ZRHS(IU,KLEV)=ZRHS(IU,KLEV) - ZFLU * PU0(JLON,KLEV)
        ZRHS(IV,KLEV)=ZRHS(IV,KLEV) - ZFLU * PV0(JLON,KLEV)
      ENDDO
!     -----------------------------------------------------------------

!*    6. FILL IN V-DIFF AND RHS.
!     --------------------------


      DO JLEV=1,KLEV

        DO JLON=KIDIA,KFDIA
          IU = JPDIMZM*(JLON -1) + 1
          IV = IU + 1
          IS = IU + 2

!     V-MATRICES

          ZM(IV,JLEV,-1) = ZM(IU,JLEV,-1)
          ZM(IV,JLEV, 0) = ZM(IU,JLEV, 0)
          ZM(IV,JLEV, 1) = ZM(IU,JLEV, 1)

!     ADD TERM TO THE RHS

          ZRHS(IU,JLEV) = PU0(JLON,JLEV)     + ZBETA * ZRHS(IU,JLEV)
          ZRHS(IV,JLEV) = PV0(JLON,JLEV)     + ZBETA * ZRHS(IV,JLEV)
          ZRHS(IS,JLEV) = ZCPTGZ0(JLON,JLEV) + ZBETA * ZRHS(IS,JLEV)
        ENDDO

      ENDDO
!     -----------------------------------------------------------------

!*    7. SOLVE LINEAR SYSTEMS AND COMPUTE TENDENCIES.
!     -----------------------------------------------

!     -----------------------------------------------------------------

!     7.1 CONTROL

! 710 CONTINUE
!     WRITE (NULOUT,FMT='('' >> VDIFLCZ: LABEL 710'')')

!     DO 711 JLEV=1,KLEV

!     DO 712 JLON=KIDIA,KFDIA
!     IU = JPDIMZM*(JLON -1) + 1
!     IV = IU + 1
!     IS = IU + 2
!     IF(ZM(IU,JLEV,0).EQ.0) THEN
!        WRITE(NULOUT,9920) JLON,JLEV,IU,IV,IS
!        WRITE(NULOUT,9971) ZM(IU,JLEV,0)
!     ENDIF
!     IF(ZM(IV,JLEV,0).EQ.0) THEN
!        WRITE(NULOUT,9920) JLON,JLEV,IU,IV,IS
!        WRITE(NULOUT,9972) ZM(IV,JLEV,0)
!     ENDIF
!     IF(ZM(IS,JLEV,0).EQ.0) THEN
!        WRITE(NULOUT,9920) JLON,JLEV,IU,IV,IS
!        WRITE(NULOUT,9973) ZM(IS,JLEV,0)
!     ENDIF
! 712 CONTINUE
! 711 CONTINUE
!     -----------------------------------------------------------------

!     SOLVE THE TRIDIAGONAL PROBLEM

      CALL TRIDIALCZ(ZM,ZRHS,ZSOL,KLEV,IDIM,IFIRST,IEND)
!     -----------------------------------------------------------------

!     8. INCREMENTS COMPUTATION


      DO JLEV=1,KLEV

        DO JLON=KIDIA,KFDIA
          IU = JPDIMZM*(JLON -1) + 1
          IV = IU + 1
          IS = IU + 2

!     COMPUTE INCREMENTS DUE TO VDIFLCZ
!     (TEMPERATURE INCREMENTS IN IS POSITION)

          ZSOL(IU,JLEV) =  ZSOL(IU,JLEV)-PU0(JLON,JLEV)
          ZSOL(IV,JLEV) =  ZSOL(IV,JLEV)-PV0(JLON,JLEV)
          ZSOL(IS,JLEV) = (ZSOL(IS,JLEV)-ZGEO0(JLON,JLEV))/PCP(JLON,
     &     JLEV)
     &     - PT0(JLON,JLEV)
        ENDDO

      ENDDO
!     -----------------------------------------------------------------

!     8.1 CONTROL

      IF(LCZDEB) THEN
        WRITE (NULOUT,FMT='('' >> VDIFLCZ1: LABEL 810'')')
        WRITE(NULOUT,9910)
        DO JLEV=1,KLEV

          DO JLON=KIDIA,KFDIA
            IF((JLON.GE.10.AND.JLON.LE.12).AND.JLEV.EQ.16) THEN
              WRITE(NULOUT,9920) JLON,JLEV
              WRITE(NULOUT,9930) PUT1(JLON,JLEV)
              WRITE(NULOUT,9931) PVT1(JLON,JLEV)
              WRITE(NULOUT,9932) PTT1(JLON,JLEV)
            ENDIF
          ENDDO
        ENDDO
      ENDIF
!     -----------------------------------------------------------------

!     9. UPDATE VARIABLES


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
      WRITE (NULOUT,FMT='('' >> VDIFLCZ1: LABEL 901'')')
!     -----------------------------------------------------------------

!     10. CONTROL

      WRITE (NULOUT,FMT='('' >> VDIFLCZ1: LABEL 1000'')')

      WRITE(NULOUT,9910)
      DO JLEV=1,KLEV

        DO JLON=KIDIA,KFDIA
!CCC
!CCC    IF(JLEV.GE.KLEV-1.AND.(JLON.GE.10.AND.JLON.LE.20)) THEN
!CCC
          IF((JLON.GE.10.AND.JLON.LE.12).AND.JLEV.EQ.16) THEN
            WRITE(NULOUT,9920) JLON,JLEV
            WRITE(NULOUT,9940) PUT1(JLON,JLEV)
            WRITE(NULOUT,9941) PVT1(JLON,JLEV)
            WRITE(NULOUT,9942) PTT1(JLON,JLEV)
          ENDIF
        ENDDO
      ENDDO
!     -----------------------------------------------------------------
 9910 FORMAT(' >> VDIFLCZ1: CONTROL')
 9920 FORMAT(' JLON,JLEV= ',2(1X,I4))
 9930 FORMAT(' U-COMPONENT: T-1= ',1(1X,E16.6))
 9931 FORMAT(' V-COMPONENT: T-1= ',1(1X,E16.6))
 9932 FORMAT(' TEMPERATURE: T-1= ',1(1X,E16.6))
 9940 FORMAT(' U-COMPONENT: T+1= ',1(1X,E16.6))
 9941 FORMAT(' V-COMPONENT: T+1= ',1(1X,E16.6))
 9942 FORMAT(' TEMPERATURE: T+1= ',1(1X,E16.6))
 9971 FORMAT(' U-COMP ZM= ',(1X,E16.6))
 9972 FORMAT(' V-COMP ZM= ',(1X,E16.6))
 9973 FORMAT(' STA EN ZM= ',(1X,E16.6))
!     -----------------------------------------------------------------
      RETURN
      END SUBROUTINE VDIFLCZ1
!     -----------------------------------------------------------------

