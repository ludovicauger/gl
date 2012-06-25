SUBROUTINE ELARMES5(KST,KPROF,KSTABUF,LDSETTLS,PINDX,PINDY,PGMDTX,PGMDTY,&
 & PB15,PB2,&
 & PLSDEPI,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PLON5,PLAT5,PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,PQX5,PQY5,PUF5,PVF5,&
 & KL0,KLH0,PDLO5,PDLAT5,KLEV,PDVER5,POUT5)  

!**** *ELARMES5 - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.
!                (and also the origin point).
!                Trajectory computation for TL/AD models.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles for spherical geometry.
!      In ELARMES5 the trajectories are straight lines on the plane.
!     Finally we find the departure (origin) point "O".

!**   Interface.
!     ----------
!        *CALL* *ELARMES5(...)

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
!          PLON5   - x-coordinate of the "true" origin point.
!          PLAT5   - y-coordinate of the "true" origin point.
!          PCOSCO5 - x-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINCO5 - y-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINLA5 - sine of the interpolation point geographical latitude.
!          PCOPHI5 - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
!          PQX5    - first element of the wind displacement matrix (p,q).
!          PQY5    - second element of the wind displacement matrix (p,q).
!          PUF5    - U-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          PVF5    - V-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO5   - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PDLAT5  - distance for horizontal linear interpolations
!                    in latitude
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER5  - distance for vertical linear interpolation.
!          POUT5   - equal zero if O inside the computational domain,
!                    otherwise contains:
!                    +1 increment if O is out of the C+I zone in x direction,
!                    +2 increment if O is out of the C+I zone in y direction,
!                    +4 increment if O is above or bellow atmosphere.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!       Called by LAPINEA5 

!     Reference.
!     ----------

!     Author.
!     -------
!        F. Vana after ELARMES and TL/AD code of IFS/ARPEGE

!     Modifications.
!     --------------
!        Original : MAY 2006
!        Modifications:
!        F. Vana  08-Jan-2007  new array KDEP to be used in adjoint
!        F. Vana  28-Aug-2007  one less dummy array to LARCINA
!        07-Nov-2007 J. Masek    Updated arguments of LARCINA.
!        F. Vana  14-Aug-2008  optimization of KDEP (not usefull
!                              for trajectory research)
!        K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!        K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK    ,DR_HOOK

USE YOMDIM    , ONLY : NFLEVG   ,NPROMA   ,NFLSA    ,NFLEN    ,NDGSAH   ,&
 & NDGENH   ,NDLUNG   ,NDLUXG   ,NDGUNG   ,NDGUXG   ,NRLEVX
USE YOMDYN    , ONLY : NITMP    ,LELTRA   ,VETAON   ,VETAOX
USE YOMGEM    , ONLY : VETAH    ,VETAF
USE YOMMP     , ONLY : NASLB1
USE YOMRIP    , ONLY : RTDT
USE YOMSC2    , ONLY : NFLDSLB15,NFLDSLB2
USE PTRSLB15  , ONLY : MSLB1UR05,MSLB1VR05,MSLB1WR05
USE PTRSLB2   , ONLY : MSLB2URL5,MSLB2VRL5,MSLB2WRL5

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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB15(NASLB1,NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(NPROMA,NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(NDGSAH:NDGENH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSCO5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINCO5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINLA5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOPHI5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQX5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQY5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF5(NPROMA,NFLEVG,NITMP-1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF5(NPROMA,NFLEVG,NITMP-1) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(NPROMA,NFLEVG,0:3,NITMP) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(NPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO5(NPROMA,NFLEVG,0:3,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT5(NPROMA,NFLEVG,NITMP) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER5(NPROMA,NFLEVG,NITMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT5(NPROMA,NFLEVG,NITMP) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ITIP
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: IHVI
INTEGER(KIND=JPIM) :: JITER
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JROF

INTEGER(KIND=JPIM) :: IDEP(NPROMA,NFLEVG) 

LOGICAL :: LLFINDVSEP
LOGICAL :: LLINTV
LOGICAL :: LLO
LOGICAL :: LLSLHD, LLSLHDQUAD

REAL(KIND=JPRB) :: ZDGUN, ZDGUX, ZDLUN, ZDLUX
REAL(KIND=JPRB) :: ZINDX, ZINDY, ZINEZ, ZINEZV(NPROMA)
REAL(KIND=JPRB) :: ZLEVO5
REAL(KIND=JPRB) :: ZPU5, ZPV5
REAL(KIND=JPRB) :: ZTXO5, ZTYO5
REAL(KIND=JPRB) :: ZXPM, ZYPM, ZWPM

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZWF5(NPROMA,NFLEVG), ZWFSM(NPROMA,NFLEVG)

! unused arguments in call to LARCINA:
! a) input arrays - will not be used since LSLHD was set to .FALSE.
!    in LAPINEA before call to LARMES/ELARMES => dimensions can be
!    contracted
REAL(KIND=JPRB) :: ZUN_KAPPA(1)
! b) input/output
INTEGER(KIND=JPIM) :: IUN_VSEPC
INTEGER(KIND=JPIM) :: IUN_VSEPL
! c) output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_CLO(NPROMA,NFLEVG,3,2)
REAL(KIND=JPRB) :: ZUN_CLOSLD(NPROMA,NFLEVG,3,2)
REAL(KIND=JPRB) :: ZUN_CLA(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZUN_CLASLD(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZUN_VINTW(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZUN_VINTWS(NPROMA,NFLEVG,1:4)
REAL(KIND=JPRB) :: ZUN_VDERW(NPROMA,NFLEVG,0,0)  ! case KHVI=0
REAL(KIND=JPRB) :: ZUN_HVW(NPROMA,NFLEVG,0)      ! case KHVI=0

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "larcina.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMES5',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*       1.2   Miscellaneous preliminary initialisations.

POUT5(:,:,:)=0.0_JPRB

!*** The displacement matrix PR, PS is set here.
!    If ever, PR and PS needs to be
!    calculated by ELARCHE (analog to PO, PQ matrix).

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

LLO=LDSETTLS

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,NITMP

  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PQX5(JROF,JLEV,JITER)=1.0_JPRB
      PQY5(JROF,JLEV,JITER)=0.0_JPRB
    ENDDO
  ENDDO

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

        PUF5(JROF,JLEV,1)=PB2(JROF,MSLB2URL5+JLEV-1)
        PVF5(JROF,JLEV,1)=PB2(JROF,MSLB2VRL5+JLEV-1)
        ZTXO5 = ZINDX-2.0_JPRB*PB2(JROF,MSLB2URL5+JLEV-1)*PGMDTX(JROF)
        ZTYO5 = ZINDY-2.0_JPRB*PB2(JROF,MSLB2VRL5+JLEV-1)*PGMDTY(JROF)
        PLON5(JROF,JLEV,1) = ZTXO5*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PLAT5(JROF,JLEV,1) = ZTYO5*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

        !   - Return back the departure point if it is out of the C+I zone

        ZXPM = ZTXO5
        ZYPM = ZTYO5
        ZTXO5= MIN(MAX(ZTXO5,ZDLUN),ZDLUX)
        ZTYO5= MIN(MAX(ZTYO5,ZDGUN),ZDGUX)
        IF(ZXPM /= ZTXO5) THEN
          POUT5(JROF,JLEV,1)=1.0_JPRB + POUT5(JROF,JLEV,1)
        ENDIF
        IF(ZYPM /= ZTYO5) THEN
          POUT5(JROF,JLEV,1)=2.0_JPRB + POUT5(JROF,JLEV,1)
        ENDIF

        !   - Fill the array elements by coordinates of the middle point
        !     Set the middle point to the arrival point if it is left or right
        !     out of C+I zone

        IF((LLO.OR.LELTRA)) THEN
          PCOSCO5(JROF,JLEV,1) = ZTXO5*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO5(JROF,JLEV,1) = ZTYO5*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PCOSCO5(JROF,JLEV,1) = 0.5_JPRB*(ZTXO5+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO5(JROF,JLEV,1) = 0.5_JPRB*(ZTYO5+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF

        ! * computations on a vertical.

        ZWF5(JROF,JLEV)=PB2(JROF,MSLB2WRL5+JLEV-1)
        ZLEVO5=VETAF(JLEV)-RTDT*ZWF5(JROF,JLEV)*ZINEZ
        ZWPM=ZLEVO5
        ZLEVO5=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO5))
        IF(ZWPM /= ZLEVO5) POUT5(JROF,JLEV,1)=POUT5(JROF,JLEV,1)+4._JPRB
        IF((LLO.OR.LELTRA)) THEN
          PLEV5(JROF,JLEV,1)=ZLEVO5
        ELSE
          PLEV5(JROF,JLEV,1)=0.5_JPRB*(ZLEVO5+VETAF(JLEV))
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
          ZPU5=0.5_JPRB*(PUF5(JROF,JLEV,JITER-1)+PB2(JROF,MSLB2URL5+JLEV-1))
          ZPV5=0.5_JPRB*(PVF5(JROF,JLEV,JITER-1)+PB2(JROF,MSLB2VRL5+JLEV-1))
          ZWF5(JROF,JLEV)= &
           & 0.5_JPRB*(ZWF5(JROF,JLEV)+PB2(JROF,MSLB2WRL5+JLEV-1)*ZINEZ)
        ELSE
          ZPU5=PUF5(JROF,JLEV,JITER-1)
          ZPV5=PVF5(JROF,JLEV,JITER-1)
        ENDIF

        ZTXO5 = ZINDX-2.0_JPRB*ZPU5*PGMDTX(JROF)
        ZTYO5 = ZINDY-2.0_JPRB*ZPV5*PGMDTY(JROF)

        PLON5(JROF,JLEV,JITER) = ZTXO5*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PLAT5(JROF,JLEV,JITER) = ZTYO5*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

        !   - Return back the departure point if it is out of the C+I zone

        ZXPM = ZTXO5
        ZYPM = ZTYO5
        ZTXO5 = MIN(MAX(ZTXO5,ZDLUN),ZDLUX)
        ZTYO5 = MIN(MAX(ZTYO5,ZDGUN),ZDGUX)
        IF(ZXPM /= ZTXO5) THEN
          POUT5(JROF,JLEV,JITER)=1.0_JPRB + POUT5(JROF,JLEV,JITER)
        ENDIF
        IF(ZYPM /= ZTYO5) THEN
          POUT5(JROF,JLEV,JITER)=2.0_JPRB + POUT5(JROF,JLEV,JITER)
        ENDIF

        !   - Fill the array elements by coordinates of the middle point
        !     Set the middle point to the arrival point if it is left or right
        !     out of C+I zone

        IF((LLO.OR.LELTRA)) THEN
          PCOSCO5(JROF,JLEV,JITER) = ZTXO5*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO5(JROF,JLEV,JITER) = ZTYO5*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PCOSCO5(JROF,JLEV,JITER) = 0.5_JPRB*(ZTXO5+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO5(JROF,JLEV,JITER) = 0.5_JPRB*(ZTYO5+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF

        ! * computations on a vertical.

        ZLEVO5=VETAF(JLEV)-RTDT*ZWF5(JROF,JLEV)*ZINEZ
        ZWPM=ZLEVO5
        ZLEVO5=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO5))
        IF(ZWPM /= ZLEVO5) POUT5(JROF,JLEV,JITER)=POUT5(JROF,JLEV,JITER)+4._JPRB
        IF((LLO.OR.LELTRA)) THEN
          PLEV5(JROF,JLEV,JITER)=ZLEVO5
        ELSE
          PLEV5(JROF,JLEV,JITER)=0.5_JPRB*(ZLEVO5+VETAF(JLEV))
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

    IHVI=0
    IROT=0
    ITIP=1
    LLFINDVSEP=.FALSE.
    LLINTV=.TRUE.

    CALL LARCINA(&
     & KST,KPROF,IHVI,KSTABUF,LLFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
     & ITIP,IROT,.TRUE.,PLSDEPI,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO5(1,1,JITER),PSINCO5(1,1,JITER),&
     & PSINLA5(1,1,JITER),PCOPHI5(1,1,JITER),&
     & PLEV5(1,1,JITER),&
     & ZUN_KAPPA,PB15(1,MSLB1UR05),PB15(1,MSLB1VR05),PB15(1,MSLB1WR05),&
     & IUN_VSEPC,IUN_VSEPL,&
     & PLON5(1,1,JITER),PLAT5(1,1,JITER),PQX5(1,1,JITER),PQY5(1,1,JITER),&
     & PUF5(1,1,JITER),PVF5(1,1,JITER),ZWF5,ZWFSM,&
     & KL0(1,1,0,JITER),KLH0(1,1,0),PDLO5(1,1,0,JITER),ZUN_CLO,ZUN_CLOSLD,&
     & PDLAT5(1,1,JITER),ZUN_CLA,ZUN_CLASLD,&
     & KLEV,PDVER5(1,1,JITER),ZUN_VINTW,ZUN_VINTWSLD,ZUN_VINTWS,&
     & ZUN_VDERW,ZUN_HVW,IDEP)  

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
      PSINCO5(JROF,JLEV,NITMP)=2.0_JPRB*PSINCO5(JROF,JLEV,NITMP)-PINDY(JROF)
      PCOSCO5(JROF,JLEV,NITMP)=2.0_JPRB*PCOSCO5(JROF,JLEV,NITMP)-PINDX(JROF)

      ! computations on a vertical.

      PLEV5(JROF,JLEV,NITMP)=2.0_JPRB*PLEV5(JROF,JLEV,NITMP)-VETAF(JLEV)
      PLEV5(JROF,JLEV,NITMP)=MAX(ZVETAON,MIN(ZVETAOX,PLEV5(JROF,JLEV,NITMP)))

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMES5',1,ZHOOK_HANDLE)
END SUBROUTINE ELARMES5
