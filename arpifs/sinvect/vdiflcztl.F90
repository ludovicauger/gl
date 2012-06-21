!-----------------------------------------------------------------------
SUBROUTINE VDIFLCZTL (KIDIA, KFDIA, KLON, KLEV,&
 & PTSTEP,&
 & PITM,&
 ! TIME 5 VARIABLES:
 & PAPHI5,&
 & PAPHIF5, PCP5, PR5, PRDELP5,&
 & PU5, PV5, PT5, PAPH5,&
 ! TIME 0 VARIABLES:
 & PAPHI,&
 & PAPHIF, PCP, PR, PRDELP,&
 & PU0, PV0, PT0, PAPH0,&
 ! TIME 9 VARIABLES:
 & PU9, PV9, PT9,&
 ! OUTPUT UPDATED VARIABLES:
 & PUT1,PVT1,PTT1)  
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOEVDF   , ONLY : RLAM     ,RKAP
USE YOMCST   , ONLY : RG       ,RD       ,RCPD
USE YOPHLC   , ONLY : AH0      ,USTARL   ,USTARS   ,ALANDZ0  ,&
 & ASEAZ0   ,LVDFLC   ,LSDRLC   ,LZMCON   ,LKEXP    ,&
 & LVDFDS   ,LSDRDS  
USE YOMGEM   , ONLY : VALH     ,VBH      ,VP00

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTEP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PITM(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI5(KLON,0:KLEV) 
REAL(KIND=JPRB)                  :: PAPHIF5(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PCP5(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PR5(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRDELP5(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PU5(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PV5(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PT5(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PAPH5(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHIF(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PCP(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PR(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PRDELP(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PU0(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PV0(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PT0(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PAPH0(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU9(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV9(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT9(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KLON,KLEV) 
!**** *VDIFLCZTL* - SURFACE DRAG AND VERTICAL DIFFUSION SCHEME
!                   TANGENT LINEAR VERSION

!     PURPOSE.
!     --------
!         TO COMPUTE THE FLUXES OF U, V, S=CP*T+PHI AND Q DUE TO THE VERTICAL
!     DIFFUSION AND THE SURFACE DRAG.

!     NB: Either vertical diffusion or surface drag can be applied to
!         U,V only, or to U,V and dse, but not to dse only.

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
!                    (NFLEVG IN *CPG*).

!     INPUT PARAMETERS AT T-1 (REAL) OR CONSTANT IN TIME:

!     PTSTEP        DOUBLE TIME STEP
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
!     ZSOL          VARIABLES AT TIME T+1 AFTER VERTICAL DIFFUSION
!     ZM            TRIDIAGONAL MATRIX FOR THE VERTICAL DIFFUSION SCHEME
!     ZRHS          RIGHT HAND SIDE OF THE TRIDIAGONAL PROBLEM

!     OUTPUT PARAMETERS (REAL):

!     PUT1          UPDATED U-COMPONENT
!     PVT1          UPDATED V-COMPONENT
!     PTT1          UPDATED TEMPERATURE

!     VARIABLES IN COMMON:

!     YOEVDF       CONSTANTS FOR VERT DIFF (RLAM, RKAP)
!     YOMCST       CONSTANTS FOR PHYSICS (RD, RV, RCPD, RCPV)
!     YOMLUN       OUTPUT UNITS
!     YOPHLC       LOGICAL SWITCHES AND PARAMETERS FOR THE SIMPLE PHYSICS
!     YOMGEM       VERTICAL COORDINATE DEFINITION (VALH, VBH, VP00)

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
!     MODIFICATION: 25 SEPTEMBER 1992
!                   28.02.94 R Buizza - Constant Cp in dse definition
!                                     - Additional switch for drag on dse (LSDRDS)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     -----------------------------------------------------------------

!*    0. LOCAL VARIABLES.
!     -------------------

INTEGER(KIND=JPIM) :: JPDIMZM
PARAMETER (JPDIMZM=3)

REAL(KIND=JPRB) :: ZM5(JPDIMZM*KLON,KLEV,-1:1)
REAL(KIND=JPRB) :: ZCPTGZ9(KLON,KLEV),ZGEO0(KLON,KLEV)
REAL(KIND=JPRB) :: ZSOL(JPDIMZM*KLON,KLEV)
REAL(KIND=JPRB) :: ZRHS(JPDIMZM*KLON,KLEV)
REAL(KIND=JPRB) :: ZPS(KLON)
REAL(KIND=JPRB) :: ZPLEV(KLON,0:KLEV), ZPLEVF(KLON,KLEV)
REAL(KIND=JPRB) :: ZZLEV(KLON,0:KLEV), ZZLEVF(KLON,KLEV)
REAL(KIND=JPRB) :: ZRDELPF(KLON,KLEV)

INTEGER(KIND=JPIM) :: IDIM, IEND, IFIRST, IS, IU, IV, JK, JLEV, JLON

REAL(KIND=JPRB) :: ZCON1, ZCON2, ZDELTA, ZDT, ZFC, ZFLU, ZGAMMAD,&
 & ZH0, ZH1, ZK, ZKL, ZKU, ZL, ZLAM, ZP0, ZRDELTA, &
 & ZRDELZ, ZRDELZF, ZRLAM, ZRZ0, ZT0, &
 & ZUSTAR, ZZ0  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "tridialcz.intfb.h"

!     -----------------------------------------------------------------

!*    1. INITIALIZE CONSTANTS.
!     ------------------------

!     1.1 PHYSICAL CONSTANTS

!     ASYMPTOTYC MIXING LENGHT

IF (LHOOK) CALL DR_HOOK('VDIFLCZTL',0,ZHOOK_HANDLE)
ZLAM=RLAM/2.0_JPRB

!     CONSTANTS TO COMPUTE THE VERT DIFF IF(LZMCON)

ZRLAM=1.0_JPRB/ZLAM
ZT0=288.15_JPRB
ZGAMMAD=RG/RCPD
ZDELTA=RCPD/RD
ZRDELTA=1.0_JPRB/ZDELTA
ZP0=VP00
ZCON1=ZGAMMAD/(RG*ZT0)
ZCON2=ZT0/ZGAMMAD
ZH0=AH0
ZH1=8.000_JPRB

!     1.2 ARGUMENTS FOR CALLING SUBROUTINE TRIDIA

IFIRST=JPDIMZM*(KIDIA-1)+1
IEND=JPDIMZM*KFDIA
IDIM=JPDIMZM*KLON

!     1.3 TIME STEP

ZDT=PTSTEP

!     1.4 Control land-sea mask

!     PRINT *,'>> SUB VDIFLCZ: PRINT PITM'
!     PRINT *,'KIDIA,KFDIA: ',KIDIA,KFDIA 
!     PRINT *,PITM
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!     TRAJECTORY COMPUTATIONS
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*    2. DEFINE VARIABLES AND INITIALIZATION OF ZM5.
!     ----------------------------------------------

!     2.1 DEFINE S=CP(Q)*T+GZ

!     2.4 INITIALIZATION.

DO JLEV=1,KLEV
  DO JLON=KIDIA,KFDIA
    IU=JPDIMZM*(JLON-1)+1
    IV=IU+1
    IS=IU+2
    ZM5(IU,JLEV,-1)=0.0_JPRB
    ZM5(IU,JLEV, 0)=1.0_JPRB
    ZM5(IU,JLEV, 1)=0.0_JPRB

    ZRHS(IU,JLEV)=0.0_JPRB
    ZRHS(IV,JLEV)=0.0_JPRB
    ZRHS(IS,JLEV)=0.0_JPRB
  ENDDO
ENDDO

!     2.5 VARIABLES IF(LZMCON)

IF(LZMCON) THEN
  DO JLON=KIDIA,KFDIA
    ZPS(JLON)=ZP0*( (1.0_JPRB-ZCON1*PAPHI5(JLON,KLEV))**(ZDELTA) )
  ENDDO

!     PRESSURE ON THE HALF LEVELS

  DO JLEV=0,KLEV
    DO JLON=KIDIA,KFDIA
      ZPLEV(JLON,JLEV)=VALH(JLEV)+VBH(JLEV)*ZPS(JLON)
    ENDDO
  ENDDO

!    PRESSURE ON THE FULL LEVELS

  DO JLEV=1,KLEV
    DO JLON=KIDIA,KFDIA
      ZPLEVF(JLON,JLEV)=0.5_JPRB*(ZPLEV(JLON,JLEV-1)+ZPLEV(JLON,JLEV) )
    ENDDO
  ENDDO

!    HEIGHT OF THE HALF LEVELS

  DO JLEV=0,KLEV
    DO JLON=KIDIA,KFDIA
      ZZLEV(JLON,JLEV) = ZCON2*( 1.0_JPRB-(ZPLEV(JLON,JLEV)/ZP0)**(ZRDELTA) )
    ENDDO
  ENDDO

!    HEIGHT OF THE FULL LEVELS ABOVE THE SURFACE

  DO JLEV=1,KLEV
    DO JLON=KIDIA,KFDIA
      ZZLEVF(JLON,JLEV) = ZCON2*&
       & ( 1.0_JPRB-(ZPLEVF(JLON,JLEV)/ZP0)**(ZRDELTA) )&
       & - ZZLEV(JLON,KLEV)  
    ENDDO
  ENDDO

!    HEIGHT OF THE HALF LEVELS ABOVE THE SURFACE

  DO JLEV=0,KLEV
    DO JLON=KIDIA,KFDIA
      ZZLEV(JLON,JLEV) = ZZLEV(JLON,JLEV)-ZZLEV(JLON,KLEV)
    ENDDO
  ENDDO

!     INVERSE OF THE THICKNESS AT FULL LEVELS (IN PRESSURE)

  DO JLEV=1,KLEV
    DO JLON=KIDIA,KFDIA
      ZRDELPF(JLON,JLEV) =1.0_JPRB/(ZPLEV(JLON,JLEV)-ZPLEV(JLON,JLEV-1))
    ENDDO
  ENDDO
ENDIF
!     -----------------------------------------------------------------

!*    3. VERTICAL DIFFUSION.
!     ----------------------
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
IF(LVDFLC) THEN
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------

  IF(.NOT.LZMCON) THEN
!     -----------------------------------------------------------------
    WRITE(NULOUT,'('' >> VDIFLCZTL: TL NOT CODED '')')
    IF (LHOOK) CALL DR_HOOK('VDIFLCZTL',1,ZHOOK_HANDLE)
    RETURN
  ENDIF
!     -----------------------------------------------------------------
  DO JLEV=1,KLEV-1

    DO JLON=KIDIA,KFDIA
      IU=JPDIMZM*(JLON-1)+1

!     COMPUTATION OF THE DIFFUSION COEFFICIENT

!     -----------------------------------------------------------------

!     VERT DIFF WITH CONSTANT COEFFICIENT

!     COMPUTE THE REFERENCE VALUE FOR USTAR

      ZUSTAR=PITM(JLON)*USTARL+(1.0_JPRB-PITM(JLON))*USTARS

      IF(.NOT.LKEXP) THEN

!     Vert diff coefficient: RHO*K=R0*EXP(-Z/ZH1)*USTAR*ZL*(1-Z/H0)
!                            WITH R0=1, H1=8.000

        IF(ZZLEV(JLON,JLEV) <= ZH0) THEN
          ZL = RKAP*ZZLEV(JLON,JLEV)/( 1.0_JPRB + ZRLAM*RKAP*ZZLEV(JLON,JLEV) )
          ZRDELZ   = 1.0_JPRB/(ZZLEVF(JLON,JLEV+1)-ZZLEVF(JLON,JLEV))
          ZFC =  (1.0_JPRB-(ZZLEV(JLON,JLEV)/ZH0))*EXP(-ZZLEV(JLON,JLEV)/ZH1)
          ZK  = RG*ZDT*ZL*ZFC*ZUSTAR*ZRDELZ
        ELSE
          ZK  = 0.0_JPRB
        ENDIF
      ELSE

!     Vert diff coefficient: RHO*K=R0*EXP(-Z/H0)*USTAR*ZL

        ZL = RKAP*ZZLEV(JLON,JLEV)/( 1.0_JPRB + ZRLAM*RKAP*ZZLEV(JLON,JLEV) )
        ZRDELZ   = 1.0_JPRB/(ZZLEVF(JLON,JLEV+1)-ZZLEVF(JLON,JLEV))
        ZFC =  EXP(-ZZLEV(JLON,JLEV)/ZH0)
        ZK  = RG*ZDT*ZL*ZFC*ZUSTAR*ZRDELZ
      ENDIF

      ZKU  = ZK*ZRDELPF(JLON,JLEV)
      ZKL  = ZK*ZRDELPF(JLON,JLEV+1)
!     -----------------------------------------------------------------
      ZM5(IU,JLEV,0) = ZM5(IU,JLEV,0) - ZKU
      ZM5(IU,JLEV,1) = ZM5(IU,JLEV,1) + ZKU
      ZM5(IU,JLEV+1,-1) = ZM5(IU,JLEV+1,-1) + ZKL
      ZM5(IU,JLEV+1,0) = ZM5(IU,JLEV+1,0) - ZKL

    ENDDO
  ENDDO
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
ENDIF
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------

!*    4. AS IN 3.: FILL IN DRY STATIC ZM.
!     -----------------------------------

!     4.1 DRY STATIC ENERGY

IF(.NOT.LSDRDS) THEN

!     NO surface drag on dse

  DO JK=-1,1
    DO JLEV=1,KLEV
      DO JLON=KIDIA,KFDIA
        IU=JPDIMZM*(JLON-1)+1
        IS=IU+2
        ZM5(IS,JLEV,JK) = ZM5(IU,JLEV,JK)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*    5. MOMENTUM FLUX THROUGH SURFACE.
!     ---------------------------------

!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
IF(LSDRLC) THEN
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------

  DO JLON=KIDIA,KFDIA
    IU=JPDIMZM*(JLON-1)+1

!     COMPUTATION OF THE DRAG COEFFICIENT

!     -----------------------------------------------------------------

!     SURFACE DRAG WITH CONSTANT COEFFICIENT

    ZUSTAR=PITM(JLON)*USTARL+(1.0_JPRB-PITM(JLON))*USTARS
    ZZ0=PITM(JLON)*ALANDZ0+(1.0_JPRB-PITM(JLON))*ASEAZ0
    ZRZ0 = 1.0_JPRB/ZZ0
    ZL=RKAP*ZZLEVF(JLON,KLEV)/LOG(1.0_JPRB+ZZLEVF(JLON,KLEV)*ZRZ0)
    ZRDELZF  = 1.0_JPRB/ZZLEVF(JLON,KLEV)
    ZFLU = RG*ZDT*ZL*ZUSTAR*ZRDELZF*ZRDELPF(JLON,KLEV)
!     -----------------------------------------------------------------

!     ADD SURFACE DRAG TO THE ZM MATRIX AT LEVEL KLEV FOR U-COMPONENT

!MH      IF(LCZDEB) THEN
!MH         IF(ZFLU.NE.0.) THEN
!MH            WRITE(NULOUT,9920) JLON,KLEV,IU
!MH            WRITE(NULOUT,'('' >> VDIFLCZTL: TRAJ ZFLU='',
!MH     2         1(1X,E16.6))') ZFLU
!MH         ENDIF
!MH      ENDIF
    ZM5(IU,KLEV,0) = ZM5(IU,KLEV,0) + ZFLU

  ENDDO
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
ENDIF
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------

!*    6. FILL IN V-DIFF AND DEFINE THE RHS FOR THE TRIDIAGONAL PROBLEM.
!     -----------------------------------------------------------------

DO JLEV=1,KLEV

  DO JLON=KIDIA,KFDIA
    IU = JPDIMZM*(JLON -1) + 1
    IV = IU + 1
    IS = IU + 2

!     V-MATRICES

    ZM5(IV,JLEV,-1) = ZM5(IU,JLEV,-1)
    ZM5(IV,JLEV, 0) = ZM5(IU,JLEV, 0)
    ZM5(IV,JLEV, 1) = ZM5(IU,JLEV, 1)

    IF(LSDRDS) THEN

!     Surface drag on dse

      ZM5(IS,JLEV,-1) = ZM5(IU,JLEV,-1)
      ZM5(IS,JLEV, 0) = ZM5(IU,JLEV, 0)
      ZM5(IS,JLEV, 1) = ZM5(IU,JLEV, 1)
    ENDIF

  ENDDO

ENDDO
!     -----------------------------------------------------------------

!*    7. SOLVE LINEAR SYSTEMS AND COMPUTE TENDENCIES.
!     -----------------------------------------------

! 700 CONTINUE

!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
!     PERTURBATIONS
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*    10. INITIALIZATION.
!     ------------------

DO JLEV=1,KLEV
  DO JLON=KIDIA,KFDIA
    IU=JPDIMZM*(JLON-1)+1
    IV=IU+1
    IS=IU+2
    ZRHS(IU,JLEV)=0.0_JPRB
    ZRHS(IV,JLEV)=0.0_JPRB
    ZRHS(IS,JLEV)=0.0_JPRB
  ENDDO
ENDDO

!     11. DEFINE S=CP(Q)*T+GZ.
!     ------------------------

DO JK=1,KLEV
  DO JLON=KIDIA,KFDIA
    ZGEO0(JLON,JK)=PAPHIF(JLON,JK)-PAPHI(JLON,KLEV)
    ZCPTGZ9(JLON,JK)=ZGEO0(JLON,JK)+PT9(JLON,JK) * RCPD
  ENDDO
ENDDO
!     -----------------------------------------------------------------

!     17. COMPUTE THE RHS FOR THE TIME-9 VARIABLES TRIDIAGONAL PROBLEM

DO JLEV=1,KLEV
  DO JLON=KIDIA,KFDIA
    IU = JPDIMZM*(JLON -1) + 1
    IV = IU + 1
    IS = IU + 2

    ZRHS(IU,JLEV) = PU9(JLON,JLEV)
    ZRHS(IV,JLEV) = PV9(JLON,JLEV)
    ZRHS(IS,JLEV) = ZCPTGZ9(JLON,JLEV)

  ENDDO
ENDDO
!     -----------------------------------------------------------------

!     18. SOLVE THE TRIDIAGONAL PROBLEM FOR THE TIME-9 VARIABLES
!     ----------------------------------------------------------

CALL TRIDIALCZ(ZM5,ZRHS,ZSOL,KLEV,IDIM,IFIRST,IEND)

!     NOW ZSOL ARE THE UPDATED TIME-9 VARIABLES AFTER VERT DIFF

!     -----------------------------------------------------------------

!     19. CONTROL

!1900 CONTINUE
!     WRITE (NULOUT,FMT='('' >> VDIFLCZTL: LABEL 1900'')')

!     WRITE(NULOUT,9910)
!     DO 1901 JLEV=1,KLEV

!     DO 1902 JLON=KIDIA,KFDIA
!CCC
!CCC    IF(JLEV.GE.KLEV-1.AND.(JLON.GE.10.AND.JLON.LE.20)) THEN
!CCC
!     IF((JLON.GE.10.AND.JLON.LE.15)) THEN
!        IU = JPDIMZM*(JLON -1) + 1
!        IV = IU + 1
!        IS = IU + 2
!        ZTEMPM1=(ZCPTGZ(JLON,JLEV)-ZGEO0(JLON,JLEV))/PCP(JLON,JLEV)
!        ZTEMP=(ZSOL(IS,JLEV)-ZGEO0(JLON,JLEV))/PCP(JLON,JLEV)
!        WRITE(NULOUT,9920) JLON,JLEV,IU,IV,IS
!        WRITE(NULOUT,9930) PU0(JLON,JLEV), ZSOL(IU,JLEV)
!        WRITE(NULOUT,9931) PV0(JLON,JLEV), ZSOL(IV,JLEV)
!        WRITE(NULOUT,9932) ZCPTGZ(JLON,JLEV), ZSOL(IS,JLEV)
!        WRITE(NULOUT,9934) ZTEMPM1,ZTEMP
!     ENDIF
!1902 CONTINUE
!1901 CONTINUE
!     -----------------------------------------------------------------

!     20. INCREMENTS COMPUTATION
!         - CP IS CONSTANT SINCE Q HAS NO VERT DIFF
!         - GEOM1 IS CONSIDERED CONSTANT

DO JLEV=1,KLEV

  DO JLON=KIDIA,KFDIA
    IU = JPDIMZM*(JLON -1) + 1
    IV = IU + 1
    IS = IU + 2

!     COMPUTE INCREMENTS DUE TO VERT DIFF
!     (TEMPERATURE INCREMENTS IN IS POSITION)

    ZSOL(IU,JLEV) = (ZSOL(IU,JLEV)-PU9(JLON,JLEV))
    ZSOL(IV,JLEV) = (ZSOL(IV,JLEV)-PV9(JLON,JLEV))
    ZSOL(IS,JLEV) = ( ZSOL(IS,JLEV)-ZGEO0(JLON,JLEV) ) / RCPD- PT9(JLON,JLEV)
  ENDDO

ENDDO
!     -----------------------------------------------------------------

!     21. UPDATE VARIABLES

DO JLEV=1,KLEV

  DO JLON=KIDIA,KFDIA
    IU = JPDIMZM*(JLON -1) + 1
    IV = IU + 1
    IS = IU + 2

    PUT1(JLON,JLEV) = PUT1(JLON,JLEV)+ZSOL(IU,JLEV)
    PVT1(JLON,JLEV) = PVT1(JLON,JLEV)+ZSOL(IV,JLEV)

    IF(LVDFDS) PTT1(JLON,JLEV) = PTT1(JLON,JLEV)+ZSOL(IS,JLEV)

  ENDDO
ENDDO
!     -----------------------------------------------------------------
9910 FORMAT(' >> VDIFLCZTL: CONTROL')
9919 FORMAT(' JLON,JLEV= ',2(1X,I4))
9920 FORMAT(' JLON,JLEV,IU= ',3(1X,I4))
9921 FORMAT(' JLON,JLEV,IV= ',3(1X,I4))
9922 FORMAT(' JLON,JLEV,IS= ',3(1X,I4))
9930 FORMAT(' U-COMPONENT: T-1, T+1= ',2(1X,E16.6))
9931 FORMAT(' V-COMPONENT: T-1, T+1= ',2(1X,E16.6))
9932 FORMAT(' STATIC ENER: T-1, T+1= ',2(1X,E16.6))
9934 FORMAT(' TEMPERATURE: T-1, T+1= ',2(1X,E16.6))
9971 FORMAT(' U-COMP ZM= ',(1X,E16.6))
9972 FORMAT(' V-COMP ZM= ',(1X,E16.6))
9973 FORMAT(' STA EN ZM= ',(1X,E16.6))
!     -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VDIFLCZTL',1,ZHOOK_HANDLE)
END SUBROUTINE VDIFLCZTL
!     -----------------------------------------------------------------

