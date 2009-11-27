SUBROUTINE ELARMESTL(KST,KPROF,KSTABUF,LDSETTLS,PINDX,PINDY,PGMDTX,PGMDTY,&
 & PB1,PB15,PB2,&
 & PLSDEPI,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PLON,PLAT,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,PR,PS,&
 & KL0,KLH0,PDLO,PDLAT,PCLA,KLEV,PDVER,PVINTW,&
 & PLON5,PLAT5,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,PR5,PS5,&
 & PDLO5,PDLAT5,PCLA5,PDVER5,PVINTW5,POUT5)

!**** *ELARMESTL - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.
!                (and also the origin point).

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles for spherical geometry.
!      In ELARMESTL the trajectories are straight lines on the plane.
!     Finally we find the departure (origin) point "O".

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
!          PCOLON  - cosine of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sine of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.

!        OUTPUT:
!          PLON    - x-coordinate of the "true" origin point.
!          PLAT    - y-coordinate of the "true" origin point.
!          PCOSCO  - x-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINCO  - y-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PDLAT   - distance for horizontal linear interpolations
!                    in latitude
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - distance for vertical linear interpolation
!          PVINTW  - Vertical cubic interpolation weights.

!        TRAJECTORY:
!          PLON5   - cf. PLON                                       (out)
!          PLAT5   - cf. PLAT                                       (out)
!          PCOSCO5 - cf. PCOSCO                                     (in)
!          PSINCO5 - cf. PSINCO                                     (in)
!          PSINLA5 - cf. PSINLA                                     (in)
!          PCOPHI5 - cf. PCOPHI                                     (in)
!          PLEV5   - cf. PLEV                                       (in)
!          PR5     - cf. PR                                         (out)
!          PS5     - cf. PS                                         (out)
!          PDLO5   - cf. PDLO                                       (out)
!          PDLAT5  - cf. PDLAT                                      (out)
!          PCLA5   - cf. PCLA5                                      (out)
!          PDVER5  - cf. PDVER                                      (out)
!          PVINTW5 - cf. PVINTW                                     (out)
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
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSCO(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINCO(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINLA(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOPHI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PS(NPROMA,NFLEVG) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(NPROMA,NFLEVG,0:3,NITMP) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(NPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(NPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(NPROMA,NFLEVG,3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(NPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO5(NPROMA,NFLEVG,0:3,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA5(NPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW5(NPROMA,NFLEVG,3) 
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

REAL(KIND=JPRB) :: ZWF(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZUF(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVF(NPROMA,NFLEVG)

! unused arguments to LARCINATL (they can be passed to LAPINEATL
!  but there's no reason for it, as the linear interpolation only
!  is concerned at this stage)
! a) input arrays
REAL(KIND=JPRB) :: ZUN_KAPPA(1)
REAL(KIND=JPRB) :: ZUN_KAPPA5(1)
! b) output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_CLO(NPROMA,NFLEVG,3,2)
REAL(KIND=JPRB) :: ZUN_CLOSLD(NPROMA,NFLEVG,3,2)
REAL(KIND=JPRB) :: ZUN_CLASLD(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZUN_CLO5(NPROMA,NFLEVG,3,2)
REAL(KIND=JPRB) :: ZUN_CLOSLD5(NPROMA,NFLEVG,3,2)
REAL(KIND=JPRB) :: ZUN_CLASLD5(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD5(NPROMA,NFLEVG,3)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "larcinatl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMESTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*       1.2   Miscellaneous preliminary initialisations.

LLO=LDSETTLS

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.

!*** The displacement matrix PR, PS is set here.
!    If ever, PR and PS needs to be
!    calculated by ELARCHE (analog to PP, PQ matrix).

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
    PR(JROF,JLEV)=0.0_JPRB
    PS(JROF,JLEV)=0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,NITMP

  !*       2.1   DETERMINATION OF THE MEDIUM POINT "M" OR THE ORIGIN POINT "O".

  ! Computation of the coordinates of the medium point "M".
  ! If (LLO=T or LELTRA=T) the origin point "O" is computed
  ! instead of the medium point "M".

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
        PLON(JROF,JLEV) = ZTXO*ZINEZ
        PLAT(JROF,JLEV) = ZTYO*ZINEZ

        !   - Return back the departure point if it is out of the C+I zone
        !     Note: TL of POUT is always 0. Hence not coded

        IF (MOD(POUT5(JROF,JLEV,1),2.0_JPRB) == 1.0_JPRB) THEN
          ZTXO=0.0_JPRB
        ENDIF
        IF (MOD(REAL(INT(POUT5(JROF,JLEV,1)/2.0_JPRB,JPIM),JPRB),2.0_JPRB) &
         & == 1.0_JPRB) THEN
          ZTYO=0.0_JPRB
        ENDIF

        !   - Fill the array elements by coordinates of the middle point
        !     Set the middle point to the arrival point if it is left or right
        !     out of C+I zone

        IF((LLO.OR.LELTRA)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ
        ELSE
          PCOSCO(JROF,JLEV) = 0.5_JPRB*ZTXO*ZINEZ
          PSINCO(JROF,JLEV) = 0.5_JPRB*ZTYO*ZINEZ
        ENDIF

        ! * computations on a vertical.

        ZWF(JROF,JLEV)=PB2(JROF,MSLB2WRL+JLEV-1)
        ZLEVO=-RTDT*ZWF(JROF,JLEV)*ZINEZ
        IF (POUT5(JROF,JLEV,1) >= 4._JPRB ) ZLEVO=0.0_JPRB
        IF((LLO.OR.LELTRA)) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*ZLEVO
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

        IF(LLO) THEN
          ZPU=0.5_JPRB*(ZUF(JROF,JLEV)+PB2(JROF,MSLB2URL+JLEV-1))
          ZPV=0.5_JPRB*(ZVF(JROF,JLEV)+PB2(JROF,MSLB2VRL+JLEV-1))
          ZWF(JROF,JLEV)= &
           & 0.5_JPRB*(ZWF(JROF,JLEV)+PB2(JROF,MSLB2WRL+JLEV-1)*ZINEZ)
        ELSE
          ZPU=ZUF(JROF,JLEV)
          ZPV=ZVF(JROF,JLEV)
        ENDIF

        ZTXO = -2.0_JPRB*ZPU*PGMDTX(JROF)
        ZTYO = -2.0_JPRB*ZPV*PGMDTY(JROF)

        PLON(JROF,JLEV) = ZTXO*ZINEZ
        PLAT(JROF,JLEV) = ZTYO*ZINEZ

        !   - Return back the departure point if it is out of the C+I zone

        IF (MOD(POUT5(JROF,JLEV,JITER),2.0_JPRB) == 1.0_JPRB) THEN
          ZTXO=0.0_JPRB
        ENDIF
        IF (MOD(REAL(INT(POUT5(JROF,JLEV,JITER)/2.0_JPRB,JPIM),JPRB), &
         & 2.0_JPRB) == 1.0_JPRB) THEN
          ZTYO=0.0_JPRB
        ENDIF

        !   - Fill the array elements by coordinates of the middle point
        !     Set the middle point to the arrival point if it is left or right
        !     out of C+I zone

        IF((LLO.OR.LELTRA)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ
        ELSE
          PCOSCO(JROF,JLEV) = 0.5_JPRB*ZTXO*ZINEZ
          PSINCO(JROF,JLEV) = 0.5_JPRB*ZTYO*ZINEZ
        ENDIF

        ! * save (zpu,zpv) in (puf,pvf) with a rotation equal to identity
        !   in plane geometry.
        ! Note: Since not needed afterwards this is useless for TL code

        ! * computations on a vertical.

        ZLEVO=-RTDT*ZWF(JROF,JLEV)*ZINEZ
        IF (POUT5(JROF,JLEV,JITER) >= 4._JPRB ) ZLEVO=0.0_JPRB
        IF(LLO.OR.LELTRA) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*ZLEVO
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  !*       2.2   DETERMINATION OF THE "(a/rs)*wind" AT "M" OR "O".

  IF(JITER /= NITMP) THEN

    ! If (LLO=T or LELTRA=T)
    ! and JITER < NITMP "(a/rs)*wind" is interpolated at
    ! the origin point "O" instead of at the medium point "M".
    ! In the other cases the wind is interpolated at "M".

    IROT=0
    ITIP=1

    CALL LARCINATL(KST,KPROF,KSTABUF,LLSLHD,LLSLHDQUAD,ITIP,IROT,.TRUE.,&
     & PLSDEPI,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
     & PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER),PSINLA5(1,1,JITER),&
     & PCOPHI5(1,1,JITER),PLEV5(1,1,JITER),&
     & ZUN_KAPPA,ZUN_KAPPA5,&
     & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
     & PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1WR05),&
     & PLON,PLAT,PR,PS,&
     & ZUF,ZVF,ZWF,&
     & PLON5(1,1,JITER),PLAT5(1,1,JITER),PR5(1,1,JITER),PS5(1,1,JITER),&
     & KL0(1,1,0,JITER),KLH0,PDLO,ZUN_CLO,ZUN_CLOSLD,&
     & PDLAT,PCLA,ZUN_CLASLD,KLEV,PDVER,PVINTW,ZUN_VINTWSLD,&
     & PDLO5(1,1,0,JITER),ZUN_CLO5,ZUN_CLOSLD5,&
     & PDLAT5(1,1,JITER),PCLA5,ZUN_CLASLD5,PDVER5(1,1,JITER),PVINTW5,&
     & ZUN_VINTWSLD5)  

  ENDIF

ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF (.NOT.(LLO.OR.LELTRA)) THEN

  ZVETAON=(1.0_JPRB-VETAON)*VETAH(0)+VETAON*VETAF(1)
  ZVETAOX=(1.0_JPRB-VETAOX)*VETAH(NFLEVG)+VETAOX*VETAF(NFLEVG)

  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF

      ! computations on horizontal plans.
      PSINCO(JROF,JLEV)=2.0_JPRB*PSINCO(JROF,JLEV)
      PCOSCO(JROF,JLEV)=2.0_JPRB*PCOSCO(JROF,JLEV)

      ! computations on a vertical.
        
      PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)

      IF ((PLEV5(JROF,JLEV,NITMP) == ZVETAON) .OR. &
       &  (PLEV5(JROF,JLEV,NITMP) == ZVETAOX))  &
       &  PLEV(JROF,JLEV)=0.0_JPRB

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMESTL',1,ZHOOK_HANDLE)
END SUBROUTINE ELARMESTL
