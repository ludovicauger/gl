SUBROUTINE ELARMESAD(KSTGLO,KST,KPROF,KSTABUF,LDSETTLS,&
 & PINDX,PINDY,PGMDTX,PGMDTY,PB1,PB15,PB2,&
 & PINC,KINC,KDIM1,KDIM2,&
 & PLSDEPI,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PSCO,PLEV,PCCO,KL0,KLOCK,&
 & PSCO5,PLEV5,PCCO5,PLSCAW5,POUT5)

!**** *ELARMESAD - semi-LAgrangian scheme (adjoint code):
!                Research of the origin point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the origin point "O" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles for spherical geometry.
!      In ELARMES(AD) the trajectories are straight lines on the plane.

!**   Interface.
!     ----------
!        *CALL* *ELARMESAD(...)

!        Explicit arguments :
!        --------------------

!          KSTGLO  - global offset into nproma buffer.
!          KST     - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the NPROMA arrays.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PGMDTX  - m * DELTA t / DELTA x.
!          PGMDTY  - m * DELTA t / DELTA y.
!          PB1     - SLBUF1-buffer for interpolations.
!          PB15    - SLBUF1-buffer for interpolations (trajectory).
!          PB2     - SLBUF2-buf to communicate info from non lag. to lag. dyn.
!          KDIM1,KDIM2 - dimensions of KINC, PINC
!          KINC    - addresses of interpolation increments in global buffer
!          PINC    - interpolation increments to global buffer (vector only)
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PCOLON  - cosine of the grid-point longitude on the computational sphere.
!          PSILON  - sine of the grid-point longitude on the computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
!          PSCO    - information about geographic position of interpol. point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PCCO    - information about comput. space position of interpol. point.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLOCK   - ??? (used for OpenMP purposes).

!        TRAJECTORY:
!          PSCO5   - cf. PSCO                                       (in)
!          PLEV5   - cf. PLEV                                       (in)
!          PCCO5   - cf. PCCO                                       (in)
!          PLSCAW5 - cf. PLSCAW                                     (in)
!          POUT5   -  equal to zero if O inside the computational   (in)
!                     domain, otherwise contains:
!                     +1 increment if O is out of the C+I zone in x direction,
!                     +2 increment if O is out of the C+I zone in y direction,
!                     +4 increment if O is bellow or above the model atmosphere.
!                    Note: TL/AD od POUT is always zero. Hence not coded.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCINAAD.
!        Is called by LAPINEAAD (3D model)
!        Attention: some input dummies apparently relevant to the spherical
!        geometry are still present due to the call to LARCINAAD, even if they
!        are not really used.

!     Reference.
!     ----------

!     Author.
!     -------
!        F. Vana

!     Modifications.
!     --------------
!        Original : SEPTEMBER 2006
!        Modifications:
!        F. Vana 08-Jan-2007 KDEP array for vectorized adjoint
!        F. Vana 14-Aug-2008 arguments update for LARCINAAD
!        K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!        F. Vana :     11-Dec-2008 OpenMP for vector platforms
!        K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!        K. Yessad (Nov 2009): keep LLO.OR.LELTRA=T only.
!        K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK

USE YOMDIM    , ONLY : NFLEVG   ,NPROMA   ,NFLSA    ,NFLEN    ,NDGSAH   ,&
 & NDGENH   ,NDLUNG   ,NDLUXG   ,NDGUNG   ,NDGUXG   ,NRLEVX
USE YOMDYN    , ONLY : NITMP    ,LELTRA   ,VETAON   ,VETAOX
USE YOMGEM    , ONLY : VETAH    ,VETAF
USE YOMMP     , ONLY : NASLB1
USE YOMRIP    , ONLY : RTDT
USE YOMSC2    , ONLY : NFLDSLB1 ,NFLDSLB15,NFLDSLB2
USE YOMSEP    , ONLY : NVSEPC   ,NVSEPL
USE PTRSLB1   , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0
USE PTRSLB15  , ONLY : MSLB1UR05,MSLB1VR05,MSLB1WR05
USE PTRSLB2   , ONLY : MSLB2URL ,MSLB2VRL ,MSLB2WRL
USE INTDYN_MOD, ONLY : YYTCCO   ,YYTSCO   ,YYTRSCAW ,YYTLSCAW

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(NDGSAH:NDGENH)
LOGICAL           ,INTENT(IN)    :: LDSETTLS
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMDTX(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMDTY(NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB15(NASLB1,NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(NPROMA,NFLDSLB2)
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM1
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM2
INTEGER(KIND=JPIM),INTENT(INOUT) :: KINC(KDIM1,KDIM2,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PINC(KDIM1,KDIM2,NITMP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(NDGSAH:NDGENH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO(NPROMA,NFLEVG,YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO(NPROMA,NFLEVG,YYTCCO%NDIM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(NPROMA,NFLEVG,0:3,NITMP)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOCK(8)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO5(NPROMA,NFLEVG,YYTSCO%NDIM,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(NPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO5(NPROMA,NFLEVG,YYTCCO%NDIM,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLSCAW5(NPROMA,NFLEVG,YYTLSCAW%NDIM,NITMP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POUT5(NPROMA,NFLEVG,NITMP)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IROT, ITIP, JITER, JLEV, JROF, IINC

LOGICAL :: LLO
LOGICAL :: LLSLHD,LLSLHDQUAD
LOGICAL :: LLOCK_UP

REAL(KIND=JPRB) :: ZDGUN, ZDGUX, ZDLUN, ZDLUX
REAL(KIND=JPRB) :: ZINDX, ZINDY, ZINEZ, ZINEZV(NPROMA)
REAL(KIND=JPRB) :: ZLEVO
REAL(KIND=JPRB) :: ZPU, ZPV
REAL(KIND=JPRB) :: ZTXO, ZTYO

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZUF(NPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZVF(NPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZWF(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLSCAW(NPROMA,NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB) :: ZRSCAW(NPROMA,NFLEVG,YYTRSCAW%NDIM)

! unused arguments to LARCINAAD (they can be passed to LAPINEAAD
!  but there's no reason for it, as only the linear interpolation
!  is concerned at this stage)
! a) input arrays
REAL(KIND=JPRB) :: ZUN_KAPPA5(1)
! b) output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_KAPPA(NPROMA,NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinaad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMESAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

! in practical LLO.OR.LELTRA is now always T
LLO=LDSETTLS

IF(.NOT.(LLO.OR.LELTRA)) THEN
  CALL ABOR1(' ELARMESAD: LLO.OR.LELTRA=F no longer supported')
ENDIF

ZDLUN=REAL(NDLUNG,JPRB)
ZDLUX=REAL(NDLUXG,JPRB)
ZDGUN=REAL(NDGUNG,JPRB)
ZDGUX=REAL(NDGUXG,JPRB)
ZEPS=1.E-6_JPRB
DO JROF=KST,KPROF
  ZINEZV(JROF)=MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDX(JROF)-ZDLUN)*&
   & (ZDLUX-PINDX(JROF))))*&
   & MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))  
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KST,KPROF
    ZUF(JROF,JLEV)=0.0_JPRB
    ZVF(JROF,JLEV)=0.0_JPRB
    ZWF(JROF,JLEV)=0.0_JPRB
    PCCO(JROF,JLEV,YYTCCO%M_RQX)=0.0_JPRB
    PCCO(JROF,JLEV,YYTCCO%M_RQY)=0.0_JPRB
  ENDDO
ENDDO

ZVETAON=(1.0_JPRB-VETAON)*VETAH(0)+VETAON*VETAF(1)
ZVETAOX=(1.0_JPRB-VETAOX)*VETAH(NFLEVG)+VETAOX*VETAF(NFLEVG)

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.       (Adjoint)
!              -----------

DO JITER=NITMP,1,-1

  !*       2.2   DETERMINATION OF THE "(a/rs)*wind" AT "O".

  IF(JITER /= NITMP) THEN
    LLOCK_UP=(JITER == 1)

    IROT=0
    ITIP=1

    ! Compute number of updates for LARCINAAD:
    ! 3D-linear interpolations, 8 each :
    IINC=24

    CALL LARCINAAD(IINC,KSTGLO,KST,KPROF, &
     & KSTABUF,LLSLHD,LLSLHDQUAD,ITIP,IROT,.TRUE.,LLOCK_UP,PLSDEPI,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PSCO,PLEV,PSCO5(1,1,1,JITER),PLEV5(1,1,JITER),&
     & ZUN_KAPPA,ZUN_KAPPA5,&
     & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
     & PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1WR05),&
     & NVSEPC,NVSEPL,KLOCK, &
     & PINC(1,1,JITER),KINC(1,1,JITER),KDIM1,KDIM2,&
     & PCCO,ZUF,ZVF,ZWF,PCCO5(1,1,1,JITER),&
     & KL0(1,1,0,JITER),ZLSCAW,ZRSCAW,PLSCAW5(1,1,1,JITER))

  ENDIF

  !*       2.1   DETERMINATION OF THE ORIGIN POINT "O".

  IF (JITER == 1) THEN

    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

        ! * computations on a vertical.

        IF(LLO.OR.LELTRA) THEN
          ZLEVO=PLEV(JROF,JLEV)
        ENDIF
        PLEV(JROF,JLEV)=0.0_JPRB
        IF (POUT5(JROF,JLEV,1) >= 4._JPRB ) ZLEVO=0.0_JPRB
        PB2(JROF,MSLB2WRL+JLEV-1)=PB2(JROF,MSLB2WRL+JLEV-1)-RTDT*ZLEVO*ZINEZ
        ZLEVO=0.0_JPRB

        ! * computations on horizontal plans.

        !   - Fill the array elements by coordinates of the origin point
        !     Set the origin point to the arrival point if it is left or right
        !     out of C+I zone

        IF(LLO.OR.LELTRA) THEN
          ZTXO=PSCO(JROF,JLEV,YYTSCO%M_COSCO)*ZINEZ
          ZTYO=PSCO(JROF,JLEV,YYTSCO%M_SINCO)*ZINEZ
        ENDIF
        PSCO(JROF,JLEV,YYTSCO%M_COSCO)=0.0_JPRB
        PSCO(JROF,JLEV,YYTSCO%M_SINCO)=0.0_JPRB

        !   - Return back the departure point if it is out of the C+I zone

        IF (MOD(POUT5(JROF,JLEV,1),2.0_JPRB) == 1.0_JPRB) THEN
          ZTXO=0.0_JPRB
        ENDIF
        IF (MOD(REAL(INT(POUT5(JROF,JLEV,1)/2.0_JPRB,JPIM),JPRB),2.0_JPRB) &
         & == 1.0_JPRB) THEN
          ZTYO=0.0_JPRB
        ENDIF

        !   - Compute the relative coordinates of departure point of trajectory

        ZTXO=ZTXO+PCCO(JROF,JLEV,YYTCCO%M_RLON)*ZINEZ
        ZTYO=ZTYO+PCCO(JROF,JLEV,YYTCCO%M_RLAT)*ZINEZ
        PCCO(JROF,JLEV,YYTCCO%M_RLON)=0.0_JPRB
        PCCO(JROF,JLEV,YYTCCO%M_RLAT)=0.0_JPRB
        PB2(JROF,MSLB2URL+JLEV-1)=PB2(JROF,MSLB2URL+JLEV-1) &
         & -2.0_JPRB*ZTXO*PGMDTX(JROF)
        PB2(JROF,MSLB2VRL+JLEV-1)=PB2(JROF,MSLB2VRL+JLEV-1) &
         & -2.0_JPRB*ZTYO*PGMDTY(JROF)
        ZTXO=0.0_JPRB
        ZTYO=0.0_JPRB

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF

        ! * ZPU,ZPV are the coordinates of VM in the local repere
        !   related to F.

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

        ! * computations on a vertical.

        IF(LLO.OR.LELTRA) THEN
          ZLEVO=PLEV(JROF,JLEV)
        ENDIF
        PLEV(JROF,JLEV)=0.0_JPRB
        IF (POUT5(JROF,JLEV,JITER) >= 4._JPRB ) ZLEVO=0.0_JPRB
        ZWF(JROF,JLEV)=-RTDT*ZLEVO*ZINEZ
        ZLEVO=0.0_JPRB
        IF(LLO) THEN
          PB2(JROF,MSLB2WRL+JLEV-1)=PB2(JROF,MSLB2WRL+JLEV-1) &
           & +0.5_JPRB*ZWF(JROF,JLEV)*ZINEZ
          ZWF(JROF,JLEV)=ZWF(JROF,JLEV)*0.5_JPRB
        ENDIF

        ! * horizontal computation

        !   - Fill the array elements by coordinates of the origin point
        !     Set the origin point to the arrival point if it is left or right
        !     out of C+I zone

        IF(LLO.OR.LELTRA) THEN
          ZTXO=PSCO(JROF,JLEV,YYTSCO%M_COSCO)*ZINEZ
          ZTYO=PSCO(JROF,JLEV,YYTSCO%M_SINCO)*ZINEZ
        ENDIF
        PSCO(JROF,JLEV,YYTSCO%M_COSCO)=0.0_JPRB
        PSCO(JROF,JLEV,YYTSCO%M_SINCO)=0.0_JPRB

        !   - Return back the departure point if it is out of the C+I zone

        IF (MOD(POUT5(JROF,JLEV,JITER),2.0_JPRB) == 1.0_JPRB) THEN
          ZTXO=0.0_JPRB
        ENDIF
        IF (MOD(REAL(INT(POUT5(JROF,JLEV,JITER)/2.0_JPRB,JPIM),JPRB), &
         & 2.0_JPRB) == 1.0_JPRB) THEN
          ZTYO=0.0_JPRB
        ENDIF

        !   - Compute the relative coordinates of departure point of trajectory

        ZTXO=ZTXO+PCCO(JROF,JLEV,YYTCCO%M_RLON)*ZINEZ
        ZTYO=ZTYO+PCCO(JROF,JLEV,YYTCCO%M_RLAT)*ZINEZ
        PCCO(JROF,JLEV,YYTCCO%M_RLON)= 0.0_JPRB 
        PCCO(JROF,JLEV,YYTCCO%M_RLAT)= 0.0_JPRB

        ZPU=-2.0_JPRB*ZTXO*PGMDTX(JROF)
        ZPV=-2.0_JPRB*ZTYO*PGMDTY(JROF)
        ZTXO = 0.0_JPRB
        ZTYO = 0.0_JPRB

        IF(LELTRA) THEN
          ZUF(JROF,JLEV)=ZPU
          ZVF(JROF,JLEV)=ZPV
        ELSEIF(LLO) THEN
          ZUF(JROF,JLEV)=0.5_JPRB*ZPU
          PB2(JROF,MSLB2URL+JLEV-1)=PB2(JROF,MSLB2URL+JLEV-1)+0.5_JPRB*ZPU
          ZVF(JROF,JLEV)=0.5_JPRB*ZPV
          PB2(JROF,MSLB2VRL+JLEV-1)=PB2(JROF,MSLB2VRL+JLEV-1)+0.5_JPRB*ZPV
        ENDIF
        ZPU= 0.0_JPRB
        ZPV= 0.0_JPRB

      ENDDO
    ENDDO

  ENDIF

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMESAD',1,ZHOOK_HANDLE)
END SUBROUTINE ELARMESAD
