#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE LARCINATL( &
 ! --- INPUT ---------------------------------------------------------
 & KST,KPROF,KSTABUF,LDSLHD,LDSLHDQUAD,KTIP,KROT,LDPLANE,PLSDEPI,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PSCO,PLEV,PSCO5,PLEV5,&
 & PKAPPA,PKAPPA5,PURL0,PVRL0,PWRL0,PURL05,PVRL05,PWRL05,&
 ! --- OUTPUT --------------------------------------------------------
 & PCCO,PUF0,PVF0,PWF0,PCCO5,&
 & KL0,KLH0,KLEV,PLSCAW,PRSCAW,PLSCAW5,PRSCAW5)  

!**** *LARCINATL - semi-LAgrangian scheme:(Trajectory)
!                                        (tangent-linear version)
!                 Research of the Coordinates (of the medium or origin
!                 point) and INterpolations.

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.
!       At last determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - optionally, interpolates wind field for next iteration
!         of the algorithm to find the medium/departure point.

!**   Interface.
!     ----------
!        *CALL* *LARCINATL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST     - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the NPROMA arrays.
!          LDSLHD  - key activating SLHD weights precomputation
!          LDSLHDQUAD - key activating quadratic weights precomputation
!          KTIP    - KTIP=1: interpolations for wind to find trajectory.
!                    KTIP=3: (E)LASCAWTL for origin point.
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PCOLON  - cosine of the g.p. longitude on the computational sphere.
!          PSILON  - sine of the g.p. longitude on the computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
!          PSCO    - information about geographic position of interpol. point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PSCO5   - cf. PSCO (trajectory)
!          PLEV5   - cf. PLEV (trajectory)
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
!          PKAPPA5 - cf. PKAPPA (trajectory)
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PWRL0   - "etadot"-component of the wind.
!          PURL05  - cf. PURL0 (trajectory)
!          PVRL05  - cf. PVRL0 (trajectory)
!          PWRL05  - cf. PWRL0 (trajectory)

!        OUTPUT:
!          PCCO    - information about comput. space position of interpol. point.
!          PUF0    - Interpolated U-wind.
!          PVF0    - Interpolated V-wind.
!          PWF0    - Interpolated "etadot"-wind.
!          PCCO5   - cf. PCCO (trajectory)
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PLSCAW  - linear weights (distances) for interpolations.
!          PRSCAW  - non-linear weights for interpolations.
!          PLSCAW5 - linear weights (distances) for interpolations (trajectory).
!          PRSCAW5 - non-linear weights for interpolations (trajectory).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!      C. Temperton (ECMWF)
!      Original: 99/07/12

!     Modifications.
!     --------------
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 05-01-11 by C. Temperton: streamlining.    
!      Modified 06-06-13 by F. Vana: LDPLANE=.T.
!      Modified 08-Jun-27 by F. Vana: weights driven interpolation
!      K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!      K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!      K. Yessad (Aug 2009): use RIPI, RSLD
!      K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST    ,ONLY : RPI
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFLSA    ,NFLEN    ,NDGSAH   ,&
 & NDGENH   ,NDLUNG   ,NDLUXG   ,NDGUXG   ,NRLEVX
USE YOMLEG   , ONLY : RLATI    ,RIPI     ,RSLD     ,RSLDW
USE YOMGEM   , ONLY : VETAF    ,VCUICO   ,VSLD     ,VSLDW    ,&
 & NVAUTF   ,NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,RC2P1    ,&
 & RC2M1    ,VRLEVX
USE YOMMP    , ONLY : NASLB1
USE YOMDYNA  , ONLY : LSLHD
USE INTDYN_MOD,ONLY : YYTCCO   ,YYTSCO   ,YYTRSCAW ,YYTLSCAW

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(NDGSAH:NDGENH)
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
INTEGER(KIND=JPIM),INTENT(IN)    :: KTIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT
LOGICAL           ,INTENT(IN)    :: LDPLANE
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(NDGSAH:NDGENH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCO(NPROMA,NFLEVG,YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCO5(NPROMA,NFLEVG,YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(NASLB1,NFLSA:NFLEN)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(NASLB1,NFLSA:NFLEN)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL0(NASLB1,NFLSA:NFLEN)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(NASLB1,NFLSA:NFLEN)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(NASLB1,NFLSA:NFLEN)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL05(NASLB1,NFLSA:NFLEN)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO(NPROMA,NFLEVG,YYTCCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWF0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO5(NPROMA,NFLEVG,YYTCCO%NDIM)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(NPROMA,NFLEVG,0:3)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLH0(NPROMA,NFLEVG,0:3)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLEV(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLSCAW(NPROMA,NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRSCAW(NPROMA,NFLEVG,YYTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLSCAW5(NPROMA,NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRSCAW5(NPROMA,NFLEVG,YYTRSCAW%NDIM)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHOR, IWIS
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZDSTRET, ZDEPI, ZPIS2
REAL(KIND=JPRB) :: ZDUM5(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZKAPPA(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZKAPPA5(NPROMA,NFLEVG)

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laitlitl.intfb.h"
#include "elarchetl.intfb.h"
#include "larchetl.intfb.h"
#include "elascawtl.intfb.h"
#include "lascawtl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINATL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ZDSTRET=2.0_JPRB*RSTRET
ZDEPI=2.0_JPRB*RPI
ZPIS2=0.5_JPRB*RPI
IHOR=1

! * Input variable IWIS for LASCAW.
IF (KTIP == 1) THEN
  ! * trajectory research.
  IWIS=101
ELSEIF (KTIP == 3) THEN
  ! * origin point interpolations.
  IWIS=103
ELSE
  IWIS=-999
  CALL ABOR1('LARCINATL: WRONG VALUE FOR IWIS')
ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PCCO(.,.,YYTCCO%M_RQX) = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PCCO(.,.,YYTCCO%M_RQY) = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

! use always filled ZKAPPA and ZKAPPA5 to avoid problems
IF (LSLHD) THEN
  ZKAPPA(KST:KPROF,1:NFLEVG)=PKAPPA(KST:KPROF,1:NFLEVG)
  ZKAPPA5(KST:KPROF,1:NFLEVG)=PKAPPA5(KST:KPROF,1:NFLEVG)
ELSE
  ! ZKAPPA and ZKAPPA5 are not used.
  ZKAPPA(KST:KPROF,1:NFLEVG)=0.0_JPRB
  ZKAPPA5(KST:KPROF,1:NFLEVG)=0.0_JPRB
ENDIF

IF (LDPLANE) THEN

  IF (KROT == 1) THEN
    CALL ELARCHETL(NPROMA,KST,KPROF,NFLEVG,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,PSCO,PCCO,PSCO5,PCCO5)
  ENDIF

  CALL ELASCAWTL(NASLB1,NPROMA,KST,KPROF,NFLEVG,NDGSAH,NDGENH,&
   & NDLUNG,NDLUXG,NDGUXG,&
   & NFLSA,KSTABUF,IWIS,IHOR,&
   & LDSLHD,LDSLHDQUAD,&
   & PSCO(1,1,YYTSCO%M_COSCO),PSCO(1,1,YYTSCO%M_SINCO),PLEV,&
   & PSCO5(1,1,YYTSCO%M_COSCO),PSCO5(1,1,YYTSCO%M_SINCO),PLEV5,&
   & VETAF,NVAUTF,&
   & VCUICO,VSLD,VSLDW,NRLEVX,VRLEVX,ZKAPPA,ZKAPPA5,&
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(1)),PRSCAW(1,1,YYTRSCAW%M_WCLASLD(1)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(1)),PRSCAW(1,1,YYTRSCAW%M_WCLOSLD(1)),&
   & KL0,KLH0,KLEV,PLSCAW(1,1,YYTLSCAW%M_WDVER),PRSCAW(1,1,YYTRSCAW%M_WVINTW),PRSCAW(1,1,YYTRSCAW%M_WVINTWSLD),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLAT),PRSCAW5(1,1,YYTRSCAW%M_WCLA(1)),PRSCAW5(1,1,YYTRSCAW%M_WCLASLD(1)),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLO),PRSCAW5(1,1,YYTRSCAW%M_WCLO(1)),PRSCAW5(1,1,YYTRSCAW%M_WCLOSLD(1)),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDVER),PRSCAW5(1,1,YYTRSCAW%M_WVINTW),PRSCAW5(1,1,YYTRSCAW%M_WVINTWSLD))

ELSE

  CALL LARCHETL(NPROMA,KST,KPROF,NFLEVG,&
   & NSTTYP,ZDSTRET,RC2M1,RC2P1,RPI,ZDEPI,&
   & RLOCEN,RMUCEN,PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PSCO,PSCO5,KROT,PCCO,PCCO5)  

  CALL LASCAWTL(NASLB1,NPROMA,KST,KPROF,NFLEVG,NDGSAH,NDGENH,&
   & NFLSA,KSTABUF,IWIS,IHOR,&
   & LDSLHD,LDSLHDQUAD,&
   & R4JP,ZPIS2,PLSDEPI,RLATI(NDGSAH),&
   & RIPI(NDGSAH:NDGENH,1:3),RSLD(NDGSAH:NDGENH,1:3),RSLDW(1,1,NDGSAH),&
   & PCCO(1,1,YYTCCO%M_RLON),PCCO(1,1,YYTCCO%M_RLAT),PLEV,&
   & PCCO5(1,1,YYTCCO%M_RLON),PCCO5(1,1,YYTCCO%M_RLAT),PLEV5,&
   & VETAF,NVAUTF,&
   & VCUICO,VSLD,VSLDW,NRLEVX,VRLEVX,ZKAPPA,ZKAPPA5,&
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PRSCAW(1,1,YYTRSCAW%M_WCLA(1)),PRSCAW(1,1,YYTRSCAW%M_WCLASLD(1)), &
   & PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(1)),PRSCAW(1,1,YYTRSCAW%M_WCLOSLD(1)),KL0,KLH0,KLEV,&
   & PLSCAW(1,1,YYTLSCAW%M_WDVER),PRSCAW(1,1,YYTRSCAW%M_WVINTW),PRSCAW(1,1,YYTRSCAW%M_WVINTWSLD),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLAT),PRSCAW5(1,1,YYTRSCAW%M_WCLA(1)),PRSCAW5(1,1,YYTRSCAW%M_WCLASLD(1)),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLO),PRSCAW5(1,1,YYTRSCAW%M_WCLO(1)),PRSCAW5(1,1,YYTRSCAW%M_WCLOSLD(1)),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDVER),PRSCAW5(1,1,YYTRSCAW%M_WVINTW),PRSCAW5(1,1,YYTRSCAW%M_WVINTWSLD))

ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS OF WIND FOR TRAJECTORY RESEARCH.
!              -----------------------------------------------

IF (KTIP == 1) THEN

  !*      Trilinear interpolations.

  CALL LAITLITL(NASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLAT),PLSCAW5(1,1,YYTLSCAW%M_WDLO+1),PLSCAW5(1,1,YYTLSCAW%M_WDVER),&
   & PURL0,PURL05,PUF0,ZDUM5)  
  CALL LAITLITL(NASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLAT),PLSCAW5(1,1,YYTLSCAW%M_WDLO+1),PLSCAW5(1,1,YYTLSCAW%M_WDVER),&
   & PVRL0,PVRL05,PVF0,ZDUM5)  
  CALL LAITLITL(NASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
   & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
   & PLSCAW5(1,1,YYTLSCAW%M_WDLAT),PLSCAW5(1,1,YYTLSCAW%M_WDLO+1),PLSCAW5(1,1,YYTLSCAW%M_WDVER),&
   & PWRL0,PWRL05,PWF0,ZDUM5)  

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINATL',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINATL
