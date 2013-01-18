SUBROUTINE ELARMES(KST,KPROF,KSTABUF,LDSETTLS,PINDX,PINDY,PGMDTX,PGMDTY,&
 & PB1,PB2,&
 & PLSDEPI,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & KVSEPC,KVSEPL,&
 & PSCO,PLEV,PCCO,PUF,PVF,&
 & KL0,KLH0,KLEV,PLSCAW,PRSCAW)  

!     ------------------------------------------------------------------
!**** *ELARMES - semi-LAgrangian scheme:
!                Research of the origin point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the interpolation point of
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
!          PSCO    - information about geographic position of interpol. point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PCCO    - information about comput. space position of interpol. point.
!          PUF     - U-comp of "(a/rs)*wind" necessary to
!                    find the position of the origin point,
!                    in a local repere linked to computational sphere.
!          PVF     - V-comp of "(a/rs)*wind" necessary to
!                    find the position of the origin point,
!                    in a local repere linked to computational sphere.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PLSCAW  - linear weights (distances) for interpolations.
!          PRSCAW  - non-linear weights for interpolations.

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
!        Original : JANUARY 1995

!     Modifications.
!     --------------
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
!        K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!        F. Vana      : 23-Feb-2011  LARCINA arguments update
!        G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!        G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TCSGEOM
!        K. Yessad (Nov 2011): introduce LRALTVDISP; do same printings as in LARMES.
! End Modifications
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK

USE YOMCST    , ONLY : RPI
USE YOMCT0    , ONLY : NCONF    ,LPC_NESCT,LVERCOR  ,LTWOTL
USE YOMCVER   , ONLY : LSVTSM   ,RPRES_SVTSM
USE YOMSTA    , ONLY : STPREH
USE YOMDIM    , ONLY : NFLEVG   ,NPROMA   ,NFLSA    ,NFLEN    ,NDGSAH   ,&
 & NDGENH   ,NDLUNG   ,NDLUXG   ,NDGUNG   ,NDGUXG   ,NRLEVX
USE YOMDYNA   , ONLY : LRWSDLR  ,LRALTVDISP,LRPRSLTRJ
USE YOMDYN    , ONLY : NITMP    ,VMAX1    ,VMAX2    ,LELTRA   ,NCURRENT_ITER,&
 & VETAON   ,VETAOX
USE YOMGEM    , ONLY : VETAH    ,VETAF
USE YOMLUN    , ONLY : NULERR
USE YOMMP     , ONLY : NASLB1
USE YOMRIP    , ONLY : RTDT
USE YOMSC2    , ONLY : NFLDSLB1 ,NFLDSLB2
USE YOMSEP    , ONLY : LFINDVSEP
USE PTRSLB1   , ONLY : MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1WRA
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO(NPROMA,NFLEVG,YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO(NPROMA,NFLEVG,YYTCCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF(NPROMA,NFLEVG)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(NPROMA,NFLEVG,0:3)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(NPROMA,NFLEVG,0:3)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLSCAW(NPROMA,NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRSCAW(NPROMA,NFLEVG,YYTRSCAW%NDIM)
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHVI
INTEGER(KIND=JPIM) :: ILEVEXP
INTEGER(KIND=JPIM) :: IROFEXP
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: ISTESB(NPROMA)
INTEGER(KIND=JPIM) :: ISTEST(NPROMA)
INTEGER(KIND=JPIM) :: ISTEST0(NPROMA)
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
REAL(KIND=JPRB) :: ZSCO(NPROMA,NFLEVG,YYTSCO%NDIM)
REAL(KIND=JPRB) :: ZPLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! unused arguments in call to LARCINA:
! a) input arrays - will not be used since LSLHD was set to .FALSE.
!    in LAPINEA before call to LARMES/ELARMES => dimensions can be
!    contracted
REAL(KIND=JPRB) :: ZUN_KAPPA(1),ZUN_KAPPAM(1),ZUN_KAPPAH(1)

REAL(KIND=JPRB) :: ZVDISP_1,ZZ,ZVDISP_2,ZVDISP
REAL(KIND=JPRB) :: ZWF_2(NPROMA,NFLEVG),ZWO_2(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZHVETAON,ZHVETAOX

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
    PCCO(JROF,JLEV,YYTCCO%M_RQX)=1.0_JPRB
    PCCO(JROF,JLEV,YYTCCO%M_RQY)=1.0_JPRB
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
  WRITE(NULERR,*) ' LON  = ',ACOS(YDCSGEOM%RCOLON(IROFEXP))*180._JPRB/RPI,' degrees'
  WRITE(NULERR,*) ' LAT  = ',ASIN(YDGSGEOM%GEMU(IROFEXP))*180._JPRB/RPI,' degrees'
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
  WRITE(NULERR,*) ' LON  = ',ACOS(YDCSGEOM%RCOLON(IROFEXP))*180._JPRB/RPI,' degrees'
  WRITE(NULERR,*) ' LAT  = ',ASIN(YDGSGEOM%GEMU(IROFEXP))*180._JPRB/RPI,' degrees'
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
      ZSCO(JROF,JLEV,YYTSCO%M_SINLA)=PGEMU(JROF)-ZEPS
      ZSCO(JROF,JLEV,YYTSCO%M_COSCO)=PGSQM2(JROF)
      ZSCO(JROF,JLEV,YYTSCO%M_SINCO)=ZEPS
      ZSCO(JROF,JLEV,YYTSCO%M_COPHI)=1.0_JPRB-ZEPS
      ZPLEV(JROF,JLEV)=VETAF(JLEV)
    ENDDO
  ENDDO
  IHVI=0
  IROT=0
  ITIP=1
  LLINTV=.FALSE.
  CALL LARCINA(KST,KPROF,IHVI,KSTABUF,LFINDVSEP,LLSLHD,LLSLHDQUAD,LLINTV,&
   & ITIP,IROT,.TRUE.,PLSDEPI,&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,ZSCO,ZPLEV,&
   & ZUN_KAPPA,ZUN_KAPPAM,ZUN_KAPPAH,PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WRA),&
   & KVSEPC,KVSEPL,PCCO,&
   & PUF,PVF,ZWF,ZWFASM,&
   & IL0A,KLH0,KLEV,PLSCAW,PRSCAW,IDEP)  
  CALL LAISMOA(NASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,&
   & NFLEN,PLSCAW(1,1,YYTLSCAW%M_WDLO),IL0A,PLSCAW(1,1,YYTLSCAW%M_WDVER),PB1(1,MSLB1WRA),ZWFASM)  
ENDIF

!     ------------------------------------------------------------------

!*       2.    ITERATIONS.
!              -----------

ISTEST0(:)=0
DO JITER=1,NITMP

  !*       2.1   DETERMINATION OF THE MEDIUM POINT "M" OR THE ORIGIN POINT "O".

  ! Computation of the coordinates of the medium or origin point.
  ! If (LLO=T or LELTRA=T) the origin point "O" is computed
  ! instead of the medium point "M".

  ZLEVT=YRVETA%VETAF(0)
  ZLEVB=YRVETA%VETAF(NFLEVG+1)
  ZVETAON=(1.0_JPRB-VETAON)*YRVETA%VETAH(0)+VETAON*YRVETA%VETAF(1)
  ZVETAOX=(1.0_JPRB-VETAOX)*YRVETA%VETAH(NFLEVG)+VETAOX*YRVETA%VETAF(NFLEVG)
  IF (LRALTVDISP) THEN
    ZHVETAON=0.5_JPRB*ZVETAON
    ZHVETAOX=1.0_JPRB-0.5_JPRB*(1.0_JPRB-ZVETAOX)
  ENDIF

  ISTEST(:)=0
  ISTESB(:)=0

  IF (JITER == 1) THEN

    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF

        ZINEZ=ZINEZV(JROF)

        ! * computations on horizontal plans.

        ZINDX=YDCSGEOM%RINDX(JROF)
        ZINDY=YDCSGEOM%RINDY(JROF)

        !   - Compute the relative coordinates of departure point of trajectory

        PUF(JROF,JLEV)=PB2(JROF,MSLB2URL+JLEV-1)
        PVF(JROF,JLEV)=PB2(JROF,MSLB2VRL+JLEV-1)
        ZTXO = ZINDX-2.0_JPRB*PB2(JROF,MSLB2URL+JLEV-1)*PGMDTX(JROF)
        ZTYO = ZINDY-2.0_JPRB*PB2(JROF,MSLB2VRL+JLEV-1)*PGMDTY(JROF)
        PCCO(JROF,JLEV,YYTCCO%M_RLON) = ZTXO*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PCCO(JROF,JLEV,YYTCCO%M_RLAT) = ZTYO*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

        !   - Return back the departure point if it is out of the C+I zone

        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)

        !   - Fill the array elements by coordinates of the origin point
        !     Set the origin point to the arrival point if it is left or right
        !     out of C+I zone

        IF(LLO.OR.LELTRA) THEN
          PSCO(JROF,JLEV,YYTSCO%M_COSCO) = ZTXO*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSCO(JROF,JLEV,YYTSCO%M_SINCO) = ZTYO*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PSCO(JROF,JLEV,YYTSCO%M_COSCO) = 0.5_JPRB*(ZTXO+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSCO(JROF,JLEV,YYTSCO%M_SINCO) = 0.5_JPRB*(ZTYO+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF

        ! * computations on a vertical.

        IF(STPREH(JLEV) > RPRES_SVTSM .OR. (NCONF /= 1 .AND. NCONF /= 302) .OR..NOT.LSVTSM) THEN
          ZWF(JROF,JLEV)=PB2(JROF,MSLB2WRL+JLEV-1)
        ELSE
          ZWF(JROF,JLEV)=ZWFASM(JROF,JLEV)
        ENDIF
        IF (LRALTVDISP) THEN
          ZVDISP_1=-RTDT*ZINEZ*ZWF(JROF,JLEV)
          ZZ=EXP(-RTDT*ZINEZ*ZWF(JROF,JLEV)*(1.0_JPRB/(YRVETA%VETAF(JLEV)-ZHVETAON) &
           & +1.0_JPRB/(ZHVETAOX-YRVETA%VETAF(JLEV)))) &
           & *(YRVETA%VETAF(JLEV)-ZHVETAON)/(ZHVETAOX-YRVETA%VETAF(JLEV))
          ZVDISP_2=(ZHVETAON+ZHVETAOX*ZZ)/(1.0_JPRB+ZZ)-YRVETA%VETAF(JLEV)
          ZVDISP=SIGN(1.0_JPRB,ZVDISP_1)*MIN(ABS(ZVDISP_1),ABS(ZVDISP_2))
          ZLEVO=YRVETA%VETAF(JLEV)+ZVDISP
        ELSE
          ZLEVO=YRVETA%VETAF(JLEV)-RTDT*ZINEZ*ZWF(JROF,JLEV)
        ENDIF
        ISTEST(JROF)=ISTEST(JROF)-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
        ISTESB(JROF)=ISTESB(JROF)-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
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

        ZINEZ=ZINEZV(JROF)

        ! * computations on horizontal plans.

        ZINDX=YDCSGEOM%RINDX(JROF)
        ZINDY=YDCSGEOM%RINDY(JROF)

        !   - Compute the relative coordinates of departure point of trajectory
        !     ZPU,ZPV are the coordinates of VM in the local repere related to F

        IF(LELTRA) THEN
          ZPU=PUF(JROF,JLEV)
          ZPV=PVF(JROF,JLEV)
        ELSEIF(LLO) THEN
          ZPU=0.5_JPRB*(PUF(JROF,JLEV)+PB2(JROF,MSLB2URL+JLEV-1))
          ZPV=0.5_JPRB*(PVF(JROF,JLEV)+PB2(JROF,MSLB2VRL+JLEV-1))
        ELSE
          ZPU=PUF(JROF,JLEV)
          ZPV=PVF(JROF,JLEV)
        ENDIF

        ZTXO = ZINDX-2.0_JPRB*ZPU*PGMDTX(JROF)
        ZTYO = ZINDY-2.0_JPRB*ZPV*PGMDTY(JROF)

        PCCO(JROF,JLEV,YYTCCO%M_RLON) = ZTXO*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PCCO(JROF,JLEV,YYTCCO%M_RLAT) = ZTYO*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

        !   - Return back the departure point if it is out of the C+I zone

        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)

        !   - Fill the array elements by coordinates of the origin point
        !     Set the origin point to the arrival point if it is left or right
        !     out of C+I zone

        IF(LLO.OR.LELTRA) THEN
          PSCO(JROF,JLEV,YYTSCO%M_COSCO) = ZTXO*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSCO(JROF,JLEV,YYTSCO%M_SINCO) = ZTYO*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PSCO(JROF,JLEV,YYTSCO%M_COSCO) = 0.5_JPRB*(ZTXO+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSCO(JROF,JLEV,YYTSCO%M_SINCO) = 0.5_JPRB*(ZTYO+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF
        IF(JITER == NITMP) THEN
          ! * save (zpu,zpv) in (puf,pvf) with a rotation equal to identity
          !   in plane geometry.
          PUF(JROF,JLEV)=ZPU
          PVF(JROF,JLEV)=ZPV
        ENDIF

        ! * computations on a vertical.

        IF(LLO) THEN
          IF(STPREH(JLEV) > RPRES_SVTSM .OR. (NCONF /= 1 .AND. NCONF /= 302) .OR..NOT.LSVTSM) THEN
            IF (LRALTVDISP) THEN
              ZWF_2(JROF,JLEV)=ZWF(JROF,JLEV)
              ZWO_2(JROF,JLEV)=PB2(JROF,MSLB2WRL+JLEV-1)
            ENDIF
            ZWF(JROF,JLEV)=0.5_JPRB*(ZWF(JROF,JLEV)+PB2(JROF,MSLB2WRL+JLEV-1)*ZINEZ)
          ELSE
            IF (LRALTVDISP) THEN
              ZWF_2(JROF,JLEV)=ZWFASM(JROF,JLEV)
              ZWO_2(JROF,JLEV)=ZWFSM(JROF,JLEV)
            ENDIF
            ZWF(JROF,JLEV)=0.5_JPRB*(ZWFSM(JROF,JLEV)+ZWFASM(JROF,JLEV)*ZINEZ)
          ENDIF
        ENDIF

        IF (LRALTVDISP) THEN
          ZVDISP_1=-RTDT*ZINEZ*ZWF(JROF,JLEV)
          IF (LLO) THEN
            ZZ=EXP(-0.5_JPRB*RTDT*ZINEZ*ZWF_2(JROF,JLEV)*(1.0_JPRB/(YRVETA%VETAF(JLEV)-ZHVETAON) &
             & +1.0_JPRB/(ZHVETAOX-YRVETA%VETAF(JLEV))) &
             & -0.5_JPRB*RTDT*ZINEZ*ZWO_2(JROF,JLEV)*(1.0_JPRB/(PLEV(JROF,JLEV)-ZHVETAON) &
             & +1.0_JPRB/(ZHVETAOX-PLEV(JROF,JLEV)))) &
             & *(YRVETA%VETAF(JLEV)-ZHVETAON)/(ZHVETAOX-YRVETA%VETAF(JLEV))
          ELSE
            ZZ=EXP(-RTDT*ZINEZ*ZWF(JROF,JLEV)*(1.0_JPRB/(PLEV(JROF,JLEV)-ZHVETAON) &
             & +1.0_JPRB/(ZHVETAOX-PLEV(JROF,JLEV)))) &
             & *(YRVETA%VETAF(JLEV)-ZHVETAON)/(ZHVETAOX-YRVETA%VETAF(JLEV))
          ENDIF
          ZVDISP_2=(ZHVETAON+ZHVETAOX*ZZ)/(1.0_JPRB+ZZ)-YRVETA%VETAF(JLEV)
          ZVDISP=SIGN(1.0_JPRB,ZVDISP_1)*MIN(ABS(ZVDISP_1),ABS(ZVDISP_2))
          ZLEVO=YRVETA%VETAF(JLEV)+ZVDISP
        ELSE
          ZLEVO=YRVETA%VETAF(JLEV)-RTDT*ZINEZ*ZWF(JROF,JLEV)
        ENDIF
        ISTEST(JROF)=ISTEST(JROF)-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
        ISTESB(JROF)=ISTESB(JROF)-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
        ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
        IF(LLO.OR.LELTRA) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*(ZLEVO+VETAF(JLEV))
        ENDIF

        !later IF( LSLDIA.AND.(JITER==NITMP) ) THEN
        !later   ! trajectory vertical velocity
        !later   PWF(JROF,JLEV)=ZWF(JROF,JLEV)
        !later ENDIF

      ENDDO
    ENDDO

  ENDIF

  IF( ANY( ISTEST /= ISTEST0 ) .AND. JITER == NITMP) THEN
    WRITE(NULERR,'(A,I6,A)') ' SMILAG TRAJECTORY OUT OF ATM ',SUM(ISTEST(KST:KPROF)),' TIMES.'
    ! print statistics
    IF (LRPRSLTRJ) THEN
      DO JROF=KST,KPROF
        IF( ISTEST(JROF) /= 0 ) THEN
          WRITE(NULERR,*) ' POINT= ',JROF,' MAX ETADOT VERTICAL VEL.= ',MAXVAL(ZWF(JROF,:))
          WRITE(NULERR,*) ' LON  = ',ACOS(YDCSGEOM%RCOLON(JROF))*180._JPRB/RPI,' degrees'
          WRITE(NULERR,*) ' LAT  = ',ASIN(YDGSGEOM%GEMU(JROF))*180._JPRB/RPI,' degrees'
        ENDIF
      ENDDO
    ENDIF
  ENDIF
  IF( ANY( ISTESB /= ISTEST0 ) .AND. JITER == NITMP) THEN
    WRITE(NULERR,'(A,I6,A)') ' SMILAG TRAJECTORY UNDERGROUND ',SUM(ISTESB(KST:KPROF)),' TIMES.'
    ! print statistics
    IF (LRPRSLTRJ) THEN
      DO JROF=KST,KPROF
        IF(ISTESB(JROF) /= 0 ) THEN
          WRITE(NULERR,*) ' POINT= ',JROF,' MAX ETADOT VERTICAL VEL.= ',MAXVAL(ZWF(JROF,:))
          WRITE(NULERR,*) ' LON  = ',ACOS(YDCSGEOM%RCOLON(JROF))*180._JPRB/RPI,' degrees'
          WRITE(NULERR,*) ' LAT  = ',ASIN(YDGSGEOM%GEMU(JROF))*180._JPRB/RPI,' degrees'
        ENDIF
      ENDDO
    ENDIF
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
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,PSCO,PLEV,&
     & ZUN_KAPPA,ZUN_KAPPAM,ZUN_KAPPAH,PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
     & KVSEPC,KVSEPL,PCCO,&
     & PUF,PVF,ZWF,ZWFSM,&
     & KL0,KLH0,KLEV,PLSCAW,PRSCAW,IDEP)  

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
      PSCO(JROF,JLEV,YYTSCO%M_SINCO)=2.0_JPRB*PSCO(JROF,JLEV,YYTSCO%M_SINCO)-PINDY(JROF)
      PSCO(JROF,JLEV,YYTSCO%M_COSCO)=2.0_JPRB*PSCO(JROF,JLEV,YYTSCO%M_COSCO)-PINDX(JROF)

      ! computations on a vertical.

      PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)-VETAF(JLEV)
      PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELARMES',1,ZHOOK_HANDLE)
END SUBROUTINE ELARMES
