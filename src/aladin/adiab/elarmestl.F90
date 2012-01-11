SUBROUTINE ELARMESTL(KST,KPROF,KSTABUF,LDSETTLS,PINDX,PINDY,PGMDTX,PGMDTY,&
 & PB1,PB15,PB2,&
 & PLSDEPI,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PSCO,PLEV,PCCO,&
 & KL0,KLH0,KLEV,PLSCAW,PRSCAW,&
 & PSCO5,PLEV5,PCCO5,PLSCAW5,PRSCAW5,POUT5)

!**** *ELARMESTL - semi-LAgrangian scheme:
!                Research of the origin point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the origin point "O" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles for spherical geometry.
!      In ELARMESTL the trajectories are straight lines on the plane.

!**   Interface.
!     ----------
!        *CALL* *ELARMESTL(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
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
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PCOLON  - cosine of the grid-point longitude on the computational sphere.
!          PSILON  - sine of the grid-point longitude on the computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.

!        OUTPUT:
!          PSCO    - information about geographic position of interpol. point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PCCO    - information about comput. space position of interpol. point.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PLSCAW  - linear weights (distances) for interpolations.
!          PRSCAW  - non-linear weights for interpolations.

!        TRAJECTORY:
!          PSCO5   - cf. PSCO                                       (in)
!          PLEV5   - cf. PLEV                                       (in)
!          PCCO5   - cf. PCCO                                       (out)
!          PLSCAW5 - linear weights (distances) for interpolations  (out)
!          PRSCAW5 - non-linear weights for interpolations.         (out)
!          POUT5   - equal to zero if O inside the computational    (in)
!                    domain, otherwise contains:
!                     +1 increment if O is out of the C+I zone in x direction,
!                     +2 increment if O is out of the C+I zone in y direction,
!                     +4 increment if O is bellow or above the model atmosphere.
!                    (As derivatives of POUT are zero, its TL/AD is not coded.)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCINATL.
!        Is called by LAPINEATL (3D model)
!        Attention: some input dummies apparently relevant to the spherical
!        geometry are still present due to the call to LARCINATL, even if they
!        are not really used.

!     Reference.
!     ----------

!     Author.
!     -------
!        F. Vana

!     Modifications.
!     --------------
!        Original : MAY 2006
!        Modified 08-Jun-27 by F. Vana: update of arguments for LARCINATL
!        K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!        K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!        K. Yessad (Nov 2009): keep LLO.OR.LELTRA=T only.
!        K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
! End Modifications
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
USE PTRSLB1   , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0
USE PTRSLB15  , ONLY : MSLB1UR05,MSLB1VR05,MSLB1WR05
USE PTRSLB2   , ONLY : MSLB2URL ,MSLB2VRL ,MSLB2WRL
USE INTDYN_MOD, ONLY : YYTCCO   ,YYTSCO   ,YYTRSCAW ,YYTLSCAW

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(NDGSAH:NDGENH)
LOGICAL           ,INTENT(IN)    :: LDSETTLS
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMDTX(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMDTY(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB15(NASLB1,NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(NPROMA,NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(NDGSAH:NDGENH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(NPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSCO(NPROMA,NFLEVG,YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCCO(NPROMA,NFLEVG,YYTCCO%NDIM)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(NPROMA,NFLEVG,0:3,NITMP)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(NPROMA,NFLEVG,0:3)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLSCAW(NPROMA,NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRSCAW(NPROMA,NFLEVG,YYTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO5(NPROMA,NFLEVG,YYTSCO%NDIM,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(NPROMA,NFLEVG,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO5(NPROMA,NFLEVG,YYTCCO%NDIM,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLSCAW5(NPROMA,NFLEVG,YYTLSCAW%NDIM,NITMP)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRSCAW5(NPROMA,NFLEVG,YYTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POUT5(NPROMA,NFLEVG,NITMP)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IROT, ITIP, JITER, JLEV, JROF

LOGICAL :: LLO
LOGICAL :: LLSLHD,LLSLHDQUAD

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

! unused arguments to LARCINATL (they can be passed to LAPINEATL
!  but there's no reason for it, as the linear interpolation only
!  is concerned at this stage)
REAL(KIND=JPRB) :: ZUN_KAPPA(1)
REAL(KIND=JPRB) :: ZUN_KAPPA5(1)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinatl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMESTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*       1.2   Miscellaneous preliminary initialisations.

! in practical LLO.OR.LELTRA is now always T
LLO=LDSETTLS

IF(.NOT.(LLO.OR.LELTRA)) THEN
  CALL ABOR1(' ELARMESTL: LLO.OR.LELTRA=F no longer supported')
ENDIF

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.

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
    PCCO(JROF,JLEV,YYTCCO%M_RQX)=0.0_JPRB
    PCCO(JROF,JLEV,YYTCCO%M_RQY)=0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,NITMP

  !*       2.1   DETERMINATION OF THE ORIGIN POINT "O".

  ZVETAON=(1.0_JPRB-VETAON)*VETAH(0)+VETAON*VETAF(1)
  ZVETAOX=(1.0_JPRB-VETAOX)*VETAH(NFLEVG)+VETAOX*VETAF(NFLEVG)

  IF (JITER == 1) THEN

    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF

        ! * computations on horizontal plans.

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

        !   - Compute the relative coordinates of departure point of trajectory

        ZUF(JROF,JLEV)=PB2(JROF,MSLB2URL+JLEV-1)
        ZVF(JROF,JLEV)=PB2(JROF,MSLB2VRL+JLEV-1)
        ZTXO = -2.0_JPRB*PB2(JROF,MSLB2URL+JLEV-1)*PGMDTX(JROF)
        ZTYO = -2.0_JPRB*PB2(JROF,MSLB2VRL+JLEV-1)*PGMDTY(JROF)
        PCCO(JROF,JLEV,YYTCCO%M_RLON) = ZTXO*ZINEZ
        PCCO(JROF,JLEV,YYTCCO%M_RLAT) = ZTYO*ZINEZ

        !   - Return back the departure point if it is out of the C+I zone
        !     Note: TL of POUT is always 0. Hence not coded

        IF (MOD(POUT5(JROF,JLEV,1),2.0_JPRB) == 1.0_JPRB) THEN
          ZTXO=0.0_JPRB
        ENDIF
        IF (MOD(REAL(INT(POUT5(JROF,JLEV,1)/2.0_JPRB,JPIM),JPRB),2.0_JPRB) &
         & == 1.0_JPRB) THEN
          ZTYO=0.0_JPRB
        ENDIF

        !   - Fill the array elements by coordinates of the origin point
        !     Set the origin point to the arrival point if it is left or right
        !     out of C+I zone

        IF(LLO.OR.LELTRA) THEN
          PSCO(JROF,JLEV,YYTSCO%M_COSCO) = ZTXO*ZINEZ
          PSCO(JROF,JLEV,YYTSCO%M_SINCO) = ZTYO*ZINEZ
        ENDIF

        ! * computations on a vertical.

        ZWF(JROF,JLEV)=PB2(JROF,MSLB2WRL+JLEV-1)
        ZLEVO=-RTDT*ZWF(JROF,JLEV)*ZINEZ
        IF (POUT5(JROF,JLEV,1) >= 4._JPRB ) ZLEVO=0.0_JPRB
        IF(LLO.OR.LELTRA) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ENDIF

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

        !   - Compute the relative coordinates of departure point of trajectory

        IF(LELTRA) THEN
          ZPU=ZUF(JROF,JLEV)
          ZPV=ZVF(JROF,JLEV)
        ELSEIF(LLO) THEN
          ZPU=0.5_JPRB*(ZUF(JROF,JLEV)+PB2(JROF,MSLB2URL+JLEV-1))
          ZPV=0.5_JPRB*(ZVF(JROF,JLEV)+PB2(JROF,MSLB2VRL+JLEV-1))
          ZWF(JROF,JLEV)= &
           & 0.5_JPRB*(ZWF(JROF,JLEV)+PB2(JROF,MSLB2WRL+JLEV-1)*ZINEZ)
        ENDIF

        ZTXO = -2.0_JPRB*ZPU*PGMDTX(JROF)
        ZTYO = -2.0_JPRB*ZPV*PGMDTY(JROF)

        PCCO(JROF,JLEV,YYTCCO%M_RLON) = ZTXO*ZINEZ
        PCCO(JROF,JLEV,YYTCCO%M_RLAT) = ZTYO*ZINEZ

        !   - Return back the departure point if it is out of the C+I zone

        IF (MOD(POUT5(JROF,JLEV,JITER),2.0_JPRB) == 1.0_JPRB) THEN
          ZTXO=0.0_JPRB
        ENDIF
        IF (MOD(REAL(INT(POUT5(JROF,JLEV,JITER)/2.0_JPRB,JPIM),JPRB), &
         & 2.0_JPRB) == 1.0_JPRB) THEN
          ZTYO=0.0_JPRB
        ENDIF

        !   - Fill the array elements by coordinates of the origin point
        !     Set the origin point to the arrival point if it is left or right
        !     out of C+I zone

        IF(LLO.OR.LELTRA) THEN
          PSCO(JROF,JLEV,YYTSCO%M_COSCO) = ZTXO*ZINEZ
          PSCO(JROF,JLEV,YYTSCO%M_SINCO) = ZTYO*ZINEZ
        ENDIF

        ! * save (zpu,zpv) in (puf,pvf) with a rotation equal to identity
        !   in plane geometry.
        ! Note: Since not needed afterwards this is useless for TL code

        ! * computations on a vertical.

        ZLEVO=-RTDT*ZWF(JROF,JLEV)*ZINEZ
        IF (POUT5(JROF,JLEV,JITER) >= 4._JPRB ) ZLEVO=0.0_JPRB
        IF(LLO.OR.LELTRA) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  !*       2.2   DETERMINATION OF THE "(a/rs)*wind" AT "O".

  IF(JITER /= NITMP) THEN

    IROT=0
    ITIP=1

    CALL LARCINATL(KST,KPROF,KSTABUF,LLSLHD,LLSLHDQUAD,ITIP,IROT,.TRUE.,&
     & PLSDEPI,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PSCO,PLEV,PSCO5(1,1,1,JITER),PLEV5(1,1,JITER),&
     & ZUN_KAPPA,ZUN_KAPPA5,&
     & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
     & PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1WR05),&
     & PCCO,ZUF,ZVF,ZWF,PCCO5(1,1,1,JITER),&
     & KL0(1,1,0,JITER),KLH0,KLEV,PLSCAW,PRSCAW,&
     & PLSCAW5(1,1,1,JITER),PRSCAW5)

  ENDIF

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMESTL',1,ZHOOK_HANDLE)
END SUBROUTINE ELARMESTL
