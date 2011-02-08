SUBROUTINE ELARMES(KST,KPROF,KSTABUF,LDSETTLS,PINDX,PINDY,PGMDTX,PGMDTY,&
 & PB1,PB2,&
 & PLSDEPI,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & KVSEPC,KVSEPL,&
 & PLON,PLAT,PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,PQX,PQY,PUF,PVF,&
 & KL0,KLH0,PDLO,PCLO,PDLAT,PCLA,KLEV,PDVER,PVINTW,PVINTWS)  

!     ------------------------------------------------------------------
!**** *ELARMES - semi-LAgrangian scheme:
!                Research of the origin point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the interpolation of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles for spherical geometry.
!      In ELARMES the trajectories are straight lines on the plane.
!     Finally we find the departure (origin) point "O".

!**   Interface.
!     ----------
!        *CALL* *ELARMES(...)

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

!        INPUT/OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)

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
!          PQX     - first element of the wind displacement matrix (p,q).
!          PQY     - second element of the wind displacement matrix (p,q).
!          PUF     - U-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          PVF     - V-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!                    of the 16 points interpolation grid if needed.
!          PDLO    - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PCLO    - weights for horizontal cubic interpolations in
!                    longitude (latitude rows 1, 2)
!          PDLAT   - distance for horizontal linear interpolations
!                    in latitude
!          PCLA    - weights for horizontal cubic interpolations
!                    in latitude
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - distance for vertical linear interpolation
!          PVINTW  - vertical cubic interpolation weights
!          PVINTWS - Vertical spline interpolation weights.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls  LARCINA.
!        Is called by LAPINEA (3D model)
!       !Attention: some input dummies apparently relevant to the spherical
!        geometry are still present due to the call to LARCINA, even if they
!        are not really used.

!     Reference.
!     ----------

!     Author.
!     -------
!        R. Bubnova after LARMES (by Karim Yessad) and developments
!        by Martin Janousek      CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : JANUARY 1995
!        Modifications:
!        M. EL ABED phasing with cy15t4
!        Modified 96-10-23 by M. Hortal:
!           wind averaged along trajectory to find midpoint in 2TL scheme.
!        Modified 97-05-19 by C. Temperton: LDCUTRA switch added (for SWE)
!        Modified 97-09-11 by K. YESSAD: bug corrections.
!        Modified 98-06-10 by C. Fischer: split for ELARMES2 +
!           remove ILOCV, LDVATRA + add LDSETTLS (Radmila's mod)
!        Modified 98-12_18 by K. YESSAD and I. GOSPODINOV:
!             - option LDELTRA.
!             - simplification and optimisation of code to compute PLEV.
!        Modified 98-12-04 by K. YESSAD: 'zuf,zvf' become 'puf,pvf'
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-11-16 by K. YESSAD and I. GOSPODINOV:
!             - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!               'krlatx', 'kindlat' and 'pdllat' become useless.
!        Modified 00-11-10 by I. GOSPODINOV: phasing.
!        Modified 01-03-16 by M. Janousek: adaptation to on-demand s-L comm.
!        Modified 01-06-26 by K. YESSAD:
!         - cleanings (remove useless variables),
!           update or correct some comments, especially in the context of the
!           introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!           are interpolated and no longer winds if lvercor=true).
!         - relaxation of thin layer hypothesis.
!        Modified 02-03-21 by K. YESSAD: pruning and some other cleanings.
!        O.Spaniel    : 03-04-15 phasing CY26
!        A. Bogatchev : 03-09-19 removing of KBUF
!        Modified 2003-08-19 by F. Vana: SL difusion.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. Zaaboul   : Dec 2003 correct shape and size for zuseless1/2
!        A. Bogatchev : 06-Oct-2004 Phasing CY29
!        F. Vana      : Nov-2004 one more field for spline + cleaning
!        O. Spaniel   : 05-2005 phasing al30
!        A. Bogatchev : 21-Feb-2006 Phasing to CY30R2
!        F. Vana      : 08-Jan-2007 IDEP array (used in adjoint only)
!        F. Vana      : 28-Aug-2007 removing 3D splines
!        07-Nov-2007 J. Masek      Dataflow for new SLHD interpolators.
!        K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!        K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!        K. Yessad (Nov 2009): keep LLO.OR.LELTRA=T only in SL2TL.
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK

USE YOMCT0    , ONLY : NCONF    ,LPC_NESCT,LVERCOR  ,LTWOTL
USE YOMCVER   , ONLY : LSVTSM   
USE YOMDIM    , ONLY : NFLEVG   ,NPROMA   ,NFLSA    ,NFLEN    ,NDGSAH   ,&
 & NDGENH   ,NDLUNG   ,NDLUXG   ,NDGUNG   ,NDGUXG   ,NRLEVX
USE YOMDYNA   , ONLY : LRWSDLR  
USE YOMDYN    , ONLY : NITMP    ,VMAX1    ,VMAX2    ,LELTRA   ,NCURRENT_ITER,&
 & VETAON   ,VETAOX
USE YOMGEM    , ONLY : VBH      ,VETAH    ,VETAF
USE YOMLUN    , ONLY : NULERR
USE YOMMP     , ONLY : NASLB1   
USE YOMRIP    , ONLY : RTDT
USE YOMSC2    , ONLY : NFLDSLB1 ,NFLDSLB2
USE YOMSEP    , ONLY : LFINDVSEP
USE PTRSLB1   , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1WRA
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(NPROMA,NFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(NDGSAH:NDGENH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(NPROMA) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPL 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSCO(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINCO(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINLA(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOPHI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQX(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQY(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF(NPROMA,NFLEVG) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(NPROMA,NFLEVG,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(NPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(NPROMA,NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO(NPROMA,NFLEVG,3,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(NPROMA,NFLEVG,3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(NPROMA,NFLEVG,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWS(NPROMA,NFLEVG,1:4) 
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHVI
INTEGER(KIND=JPIM) :: ILEVEXP
INTEGER(KIND=JPIM) :: IROFEXP
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: ISTESB
INTEGER(KIND=JPIM) :: ISTEST
INTEGER(KIND=JPIM) :: ITIP
INTEGER(KIND=JPIM) :: JITER
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JROF
INTEGER(KIND=JPIM) :: IL0A (NPROMA,NFLEVG,0:3)
INTEGER(KIND=JPIM) :: IDEP (NPROMA,NFLEVG)

LOGICAL :: LLINTV
LOGICAL :: LLO
LOGICAL :: LLSLHD, LLSLHDQUAD

REAL(KIND=JPRB) :: ZDGUN, ZDGUX, ZDLUN, ZDLUX
REAL(KIND=JPRB) :: ZEW, ZEWX
REAL(KIND=JPRB) :: ZINDX, ZINDY, ZINEZ, ZINEZV(NPROMA)
REAL(KIND=JPRB) :: ZLEVB, ZLEVO, ZLEVT
REAL(KIND=JPRB) :: ZNOR, ZNORX
REAL(KIND=JPRB) :: ZPU, ZPV
REAL(KIND=JPRB) :: ZTXO, ZTYO
REAL(KIND=JPRB) :: ZVMAX1, ZVMAX2

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZWF(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZWFSM(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZWFASM(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSINLA(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZCOSCO(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSINCO(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZCOPHI(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZPLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! unused arguments in call to LARCINA:
! a) input arrays - will not be used since LSLHD was set to .FALSE.
!    in LAPINEA before call to LARMES/ELARMES => dimensions can be
!    contracted
REAL(KIND=JPRB) :: ZUN_KAPPA(1)
! b) output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_CLOSLD(NPROMA,NFLEVG,3,2)
REAL(KIND=JPRB) :: ZUN_CLASLD(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(NPROMA,NFLEVG,3)
REAL(KIND=JPRB) :: ZUN_VDERW(NPROMA,NFLEVG,0,0)  ! case KHVI=0
REAL(KIND=JPRB) :: ZUN_HVW(NPROMA,NFLEVG,0)      ! case KHVI=0

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcina.intfb.h"
#include "laismoa.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARMES',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*       1.1   Test that wind is not too strong.

ZNOR=0.0_JPRB
ZEW=0.0_JPRB
ZDLUN=REAL(NDLUNG,JPRB)
ZDLUX=REAL(NDLUXG,JPRB)
ZDGUN=REAL(NDGUNG,JPRB)
ZDGUX=REAL(NDGUXG,JPRB)
ZVMAX1=VMAX1*VMAX1
ZVMAX2=VMAX2*VMAX2
ZEPS=1.E-6_JPRB
DO JROF=KST,KPROF
  ZINEZV(JROF)=MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDX(JROF)-ZDLUN)*&
   & (ZDLUX-PINDX(JROF))))*&
   & MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))  
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=KST,KPROF
    ZNOR=MAX(PB2(JROF,MSLB2VRL+JLEV-1)*PB2(JROF,MSLB2VRL+JLEV-1),ZNOR)
    ZEW =MAX(PB2(JROF,MSLB2URL+JLEV-1)*PB2(JROF,MSLB2URL+JLEV-1),ZEW )
    PQX(JROF,JLEV)=1.0_JPRB
    PQY(JROF,JLEV)=0.0_JPRB
  ENDDO
ENDDO

IF (ZNOR > ZVMAX1) THEN
  ZNOR=0.0_JPRB
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZNORX=PB2(JROF,MSLB2VRL+JLEV-1)*PB2(JROF,MSLB2VRL+JLEV-1)
      ZNOR=MAX(ZNORX,ZNOR)
      IF(ZNOR == ZNORX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  IF (LVERCOR) THEN
    WRITE(NULERR,*) ' MAX (a/rs)*V WIND=',SQRT(ZNOR)
  ELSEIF (LRWSDLR) THEN
    WRITE(NULERR,*) ' MAX (a/r)*V WIND=',SQRT(ZNOR)
  ELSE
    WRITE(NULERR,*) ' MAX V WIND=',SQRT(ZNOR)
  ENDIF
  WRITE(NULERR,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(NULERR,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(NULERR,*) ' PGEMU= ',PGEMU(IROFEXP)
ENDIF
IF (ZEW > ZVMAX1) THEN
  ZEW=0.0_JPRB
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZEWX=PB2(JROF,MSLB2URL+JLEV-1)*PB2(JROF,MSLB2URL+JLEV-1)
      ZEW=MAX(ZEWX,ZEW)
      IF(ZEW == ZEWX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  IF (LVERCOR) THEN
    WRITE(NULERR,*) ' MAX (a/rs)*U WIND=',SQRT(ZEW)
  ELSEIF (LRWSDLR) THEN
    WRITE(NULERR,*) ' MAX (a/r)*U WIND=',SQRT(ZEW)
  ELSE
    WRITE(NULERR,*) ' MAX U WIND=',SQRT(ZEW)
  ENDIF
  WRITE(NULERR,*) ' LEVEL= ',ILEVEXP,' POINT ',IROFEXP
  WRITE(NULERR,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(NULERR,*) ' PGEMU= ',PGEMU(IROFEXP)
ENDIF
IF (ZNOR > ZVMAX2) THEN
  ZNOR=0.0_JPRB
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZNORX=PB2(JROF,MSLB2VRL+JLEV-1)*PB2(JROF,MSLB2VRL+JLEV-1)
      ZNOR=MAX(ZNORX,ZNOR)
      IF(ZNOR == ZNORX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  IF (LVERCOR) THEN
    WRITE(NULERR,*) ' (a/rs)*V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  ELSEIF (LRWSDLR) THEN
    WRITE(NULERR,*) ' (a/r)*V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  ELSE
    WRITE(NULERR,*) ' V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  ENDIF
  WRITE(NULERR,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(NULERR,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(NULERR,*) ' PGEMU = ',PGEMU(IROFEXP)
  IF (LVERCOR) THEN
    CALL ABOR1(' !(a/rs)*V WIND TOO STRONG, EXPLOSION!!!')
  ELSEIF (LRWSDLR) THEN
    CALL ABOR1(' !(a/r)*V WIND TOO STRONG, EXPLOSION!!!')
  ELSE
    CALL ABOR1(' !V WIND TOO STRONG, EXPLOSION!!!')
  ENDIF
ENDIF
IF (ZEW > ZVMAX2) THEN
  ZEW=0.0_JPRB
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZEWX=PB2(JROF,MSLB2URL+JLEV-1)*PB2(JROF,MSLB2URL+JLEV-1)
      ZEW=MAX(ZEWX,ZEW)
      IF(ZEW == ZEWX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  IF (LVERCOR) THEN
    WRITE(NULERR,*) ' (a/rs)*U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  ELSEIF (LRWSDLR) THEN
    WRITE(NULERR,*) ' (a/r)*U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  ELSE
    WRITE(NULERR,*) ' U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  ENDIF
  WRITE(NULERR,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(NULERR,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(NULERR,*) ' PGEMU = ',PGEMU(IROFEXP)
  IF (LVERCOR) THEN
    CALL ABOR1(' !(a/rs)*U WIND TOO STRONG, EXPLOSION!!!')
  ELSEIF (LRWSDLR) THEN
    CALL ABOR1(' !(a/r)*U WIND TOO STRONG, EXPLOSION!!!')
  ELSE
    CALL ABOR1(' !U WIND TOO STRONG, EXPLOSION!!!')
  ENDIF
ENDIF

!*       1.2   Miscellaneous preliminary initialisations.

! in practical LLO.OR.LELTRA should now be always T for SL2TL.
LLO=LDSETTLS.OR.LPC_NESCT.OR.(NCURRENT_ITER>0)

! deactivate computation of SLHD weights
LLSLHD     =.FALSE.
LLSLHDQUAD =.FALSE.

!*       1.3   Computation of weights for smooth interpolation at arrival point.

IF(LSVTSM) THEN
  !*     SMOOTH INTERPOLATION AT ARRIVAL POINT
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZSINLA(JROF,JLEV)= PGEMU(JROF)-ZEPS
      ZCOSCO(JROF,JLEV)= PGSQM2(JROF)
      ZSINCO(JROF,JLEV)=ZEPS
      ZCOPHI(JROF,JLEV)=1.0_JPRB-ZEPS
      ZPLEV(JROF,JLEV)=VETAF(JLEV)
    ENDDO
  ENDDO
  IHVI=0
  IROT=0
  ITIP=1
  LLINTV=.FALSE.
  CALL LARCINA(KST,KPROF,IHVI,KSTABUF,LFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
   & ITIP,IROT,.TRUE.,PLSDEPI,&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,ZPLEV,&
   & ZUN_KAPPA,PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WRA),&
   & KVSEPC,KVSEPL,&
   & PLON,PLAT,PQX,PQY,&
   & PUF,PVF,ZWF,ZWFASM,&
   & IL0A,KLH0,PDLO,PCLO,ZUN_CLOSLD,PDLAT,PCLA,ZUN_CLASLD,&
   & KLEV,PDVER,PVINTW,ZUN_VINTWSLD,PVINTWS,&
   & ZUN_VDERW,ZUN_HVW,IDEP)  
  CALL LAISMOA(NASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,&
   & NFLEN,PDLO,IL0A,PDVER,PB1(1,MSLB1WRA),ZWFASM)  
ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

DO JITER=1,NITMP

  !*       2.1   DETERMINATION OF THE MEDIUM POINT "M" OR THE ORIGIN POINT "O".

  ! Computation of the coordinates of the medium point "M".
  ! If (LLO=T or LELTRA=T) the origin point "O" is computed
  ! instead of the medium point "M".

  ZLEVT=VETAF(0)
  ZLEVB=VETAF(NFLEVG+1)
  ZVETAON=(1.0_JPRB-VETAON)*VETAH(0)+VETAON*VETAF(1)
  ZVETAOX=(1.0_JPRB-VETAOX)*VETAH(NFLEVG)+VETAOX*VETAF(NFLEVG)
  ISTEST=0
  ISTESB=0

  IF (JITER == 1) THEN

    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF

        ! * computations on horizontal plans.

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

        !   - Compute the relative coordinates of departure point of trajectory

        PUF(JROF,JLEV)=PB2(JROF,MSLB2URL+JLEV-1)
        PVF(JROF,JLEV)=PB2(JROF,MSLB2VRL+JLEV-1)
        ZTXO = ZINDX-2.0_JPRB*PB2(JROF,MSLB2URL+JLEV-1)*PGMDTX(JROF)
        ZTYO = ZINDY-2.0_JPRB*PB2(JROF,MSLB2VRL+JLEV-1)*PGMDTY(JROF)
        PLON(JROF,JLEV) = ZTXO*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PLAT(JROF,JLEV) = ZTYO*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

        !   - Return back the departure point if it is out of the C+I zone

        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)

        !   - Fill the array elements by coordinates of the origin point
        !     Set the origin point to the arrival point if it is left or right
        !     out of C+I zone

        IF(LLO.OR.LELTRA) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PCOSCO(JROF,JLEV) = 0.5_JPRB*(ZTXO+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO(JROF,JLEV) = 0.5_JPRB*(ZTYO+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF

        ! * computations on a vertical.

        IF(VBH(JLEV) > 1.E-5_JPRB .OR. NCONF /= 1 .OR..NOT.LSVTSM) THEN
          ZWF(JROF,JLEV)=PB2(JROF,MSLB2WRL+JLEV-1)
        ELSE
          ZWF(JROF,JLEV)=ZWFASM(JROF,JLEV)
        ENDIF
        ZLEVO=VETAF(JLEV)-RTDT*ZWF(JROF,JLEV)*ZINEZ
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
        ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
        IF(LLO.OR.LELTRA) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*(ZLEVO+VETAF(JLEV))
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
          ZPU=PUF(JROF,JLEV)
          ZPV=PVF(JROF,JLEV)
        ELSEIF(LLO) THEN
          ZPU=0.5_JPRB*(PUF(JROF,JLEV)+PB2(JROF,MSLB2URL+JLEV-1))
          ZPV=0.5_JPRB*(PVF(JROF,JLEV)+PB2(JROF,MSLB2VRL+JLEV-1))
          IF(VBH(JLEV) > 1.E-5_JPRB .OR. NCONF /= 1 .OR..NOT.LSVTSM) THEN
            ZWF(JROF,JLEV)= &
             & 0.5_JPRB*(ZWF(JROF,JLEV)+PB2(JROF,MSLB2WRL+JLEV-1)*ZINEZ)
          ELSE
            ZWF(JROF,JLEV)=0.5_JPRB*(ZWFSM(JROF,JLEV)+ZWFASM(JROF,JLEV)*ZINEZ)
          ENDIF
        ELSE
          ZPU=PUF(JROF,JLEV)
          ZPV=PVF(JROF,JLEV)
        ENDIF

        ZTXO = ZINDX-2.0_JPRB*ZPU*PGMDTX(JROF)
        ZTYO = ZINDY-2.0_JPRB*ZPV*PGMDTY(JROF)

        PLON(JROF,JLEV) = ZTXO*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PLAT(JROF,JLEV) = ZTYO*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

        !   - Return back the departure point if it is out of the C+I zone

        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)

        !   - Fill the array elements by coordinates of the origin point
        !     Set the origin point to the arrival point if it is left or right
        !     out of C+I zone

        IF(LLO.OR.LELTRA) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PCOSCO(JROF,JLEV) = 0.5_JPRB*(ZTXO+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO(JROF,JLEV) = 0.5_JPRB*(ZTYO+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF
        IF(JITER == NITMP) THEN
          ! * save (zpu,zpv) in (puf,pvf) with a rotation equal to identity
          !   in plane geometry.
          PUF(JROF,JLEV)=ZPU
          PVF(JROF,JLEV)=ZPV
        ENDIF

        ! * computations on a vertical.

        ZLEVO=VETAF(JLEV)-RTDT*ZWF(JROF,JLEV)*ZINEZ
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
        ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
        IF(LLO.OR.LELTRA) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*(ZLEVO+VETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  IF(ISTEST /= 0 .AND. JITER==NITMP) THEN
    WRITE(NULERR,'(A,I6,A)') ' SMILAG TRAJECTORY OUT OF ATM ',&
     & ISTEST,' TIMES.'  
  ENDIF
  IF(ISTESB /= 0 .AND. JITER==NITMP) THEN
    WRITE(NULERR,'(A,I6,A)') ' SMILAG TRAJECTORY UNDERGROUND ',&
     & ISTESB,' TIMES.'  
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
    LLINTV=.TRUE.

    CALL LARCINA(KST,KPROF,IHVI,KSTABUF,LFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
     & ITIP,IROT,.TRUE.,PLSDEPI,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
     & ZUN_KAPPA,PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
     & KVSEPC,KVSEPL,&
     & PLON,PLAT,PQX,PQY,&
     & PUF,PVF,ZWF,ZWFSM,&
     & KL0,KLH0,PDLO,PCLO,ZUN_CLOSLD,PDLAT,PCLA,ZUN_CLASLD,&
     & KLEV,PDVER,PVINTW,ZUN_VINTWSLD,PVINTWS,&
     & ZUN_VDERW,ZUN_HVW,IDEP)  

  ENDIF

ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF (.NOT.(LLO.OR.LELTRA)) THEN
  ! this case may occur only for SL3TL scheme.
  IF (LTWOTL) CALL ABOR1(' ELARMES 3 ')

  ZVETAON=(1.0_JPRB-VETAON)*VETAH(0)+VETAON*VETAF(1)
  ZVETAOX=(1.0_JPRB-VETAOX)*VETAH(NFLEVG)+VETAOX*VETAF(NFLEVG)

  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF

      ! computations on horizontal plans.
      PSINCO(JROF,JLEV)=2.0_JPRB*PSINCO(JROF,JLEV)-PINDY(JROF)
      PCOSCO(JROF,JLEV)=2.0_JPRB*PCOSCO(JROF,JLEV)-PINDX(JROF)

      ! computations on a vertical.

      PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)-VETAF(JLEV)
      PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELARMES',1,ZHOOK_HANDLE)
END SUBROUTINE ELARMES
