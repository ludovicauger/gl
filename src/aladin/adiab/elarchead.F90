!option! -O nomove
!OCL NOEVAL
SUBROUTINE ELARCHEAD(YDML_DYN,KPROMA,KSTART,KPROF,KFLEV,YDSL,YDEGSL,YDEGEO,YDGSGEOM,PSCO,PCCO,PSCO5,PCCO5)

!**** *ELARCHEAD - semi-Lagrangian scheme (adjoint version):
!                  research of (lat,lon) coordinates of the origin point

!     Purpose.
!     --------
!        Computes the (lat,lon) geographical coordinates of the
!        origin point and then it computes the displacement
!        matrix type "Rochas" (elements p, q, see the general doc
!        on S-L scheme). Optionally it calculates the vectorial
!        product 2 omega x R (Coriolis contribution) at the
!        origin point exactly.

!**   Interface.
!     ----------

!     *CALL* *ELARCHEAD(...)

!     Explicit arguments:
!     -------------------

!     INPUT:
!       KPROMA      - horizontal dimension
!       KSTART      - start of work
!       KPROF       - depth of work
!       KFLEV       - vertical dimension
!       YDSL        - SL_STRUCT definition.
!       YDGSGEOM    - grid point geometry

!     OTHER:
!       PSCO        - information about position of interpol. point in the
!                     fractional system (not in metres!).
!       PCCO        - "RLON" and "RLAT":
!                     * input : coordinates of the "true" origin point
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF option
!                     * output: components of the 2 omega x R
!                   - "RQX" and "RQY": elements of the wind displacement matrix (p,q)
!       PSCO5       - cf. PSCO but trajectory.
!       PCCO5       - cf. PCCO but trajectory.

!             W A R N I N G:
!             ==============

!       The output wind rotation matrix PCCO(.,.,'RQX' and 'RQY')
!       contains in fact product
!       of two matrices: A * B, A being the "true" (p,q) rotation
!       matrix as described in the documentation, B being the
!       rotation matrix which provides (ug, vg) wind vector (g denotes
!       here for geographic components) starting from the "physical"
!       (that means non reduced!) map wind (u,v) at the origin point.
!       Then "true" (p,q) matrix takes care for displacement of the
!       GEOGRAPHIC wind components between the origin and the final
!       points of the trajectory. The rest of transformation at the
!       final point is done by the rotation matrix back to the "map"
!       north and east later in LAPINE... In total 3 rotation matrices
!       are involved, similarly to stretched and tilted ARPEGE.

!       ELARCHE treats ONLY PLANE(!) geometry, i.e. STEREO/LAMBERT
!       and MERCATOR projections. The LAT/LON spherical LAM
!       configuration is not yet ready.

!     Implicit arguments:
!     -------------------

!     Method.
!     -------
!       See documentation

!     Externals.
!     ----------

!     Author.
!     -------
!       Filip Vana
!       Original : 18-Sep 2006.

!     Modifications.
!     --------------
!       F. Vana  24-Apr-2009: LMRT code + bugfix
!       K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
!       K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!       G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM 
!       B.Bochenek (Apr 2015): Phasing: move some variables.
!       K. Yessad (Feb 2018): remove deep-layer formulations.
! ----------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : ROMEGA   ,RA
USE YEMGEO   , ONLY : TEGEO
USE YEMGSL   , ONLY : TEGSL
USE YOMJFH   , ONLY : N_VMASS
USE YOMGSGEOM, ONLY : TGSGEOM
USE EINT_MOD , ONLY : SL_STRUCT

! ----------------------------------------------------------------------

IMPLICIT NONE

TYPE(MODEL_DYNAMICS_TYPE),INTENT(IN):: YDML_DYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
TYPE(SL_STRUCT),   INTENT(IN)    :: YDSL
TYPE(TEGSL)       ,INTENT(IN)    :: YDEGSL
TYPE(TEGEO)       ,INTENT(IN)    :: YDEGEO
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO(KPROMA,KFLEV,YDML_DYN%YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO(KPROMA,KFLEV,YDML_DYN%YYTCCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSCO5(KPROMA,KFLEV,YDML_DYN%YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO5(KPROMA,KFLEV,YDML_DYN%YYTCCO%NDIM)

! ----------------------------------------------------------------------

LOGICAL :: LLCOMPUTE_OMVAK_O

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZXX5(KPROMA)
REAL(KIND=JPRB) :: ZYY5(KPROMA)
REAL(KIND=JPRB) :: ZRR25(KPROMA)
REAL(KIND=JPRB) :: ZRR5(KPROMA)
REAL(KIND=JPRB) :: ZAA5(KPROMA)
REAL(KIND=JPRB) :: ZSINLAT5(KPROMA)
REAL(KIND=JPRB) :: ZCOSLAT5(KPROMA)
REAL(KIND=JPRB) :: ZSINLATS5(KPROMA)
REAL(KIND=JPRB) :: ZCOSLATS5(KPROMA)
REAL(KIND=JPRB) :: ZSINLATP5(KPROMA)
REAL(KIND=JPRB) :: ZCOSLATP5(KPROMA)
REAL(KIND=JPRB) :: ZSINLON5(KPROMA)
REAL(KIND=JPRB) :: ZCOSLON5(KPROMA)
REAL(KIND=JPRB) :: ZSINLONS5(KPROMA)
REAL(KIND=JPRB) :: ZCOSLONS5(KPROMA)
REAL(KIND=JPRB) :: ZSINLONP5(KPROMA)
REAL(KIND=JPRB) :: ZCOSLONP5(KPROMA)
REAL(KIND=JPRB) :: ZSS15(KPROMA)
REAL(KIND=JPRB) :: ZCC15(KPROMA)
REAL(KIND=JPRB) :: ZSS25(KPROMA)
REAL(KIND=JPRB) :: ZCC25(KPROMA)
REAL(KIND=JPRB) :: ZSS35(KPROMA)
REAL(KIND=JPRB) :: ZCC35(KPROMA)
REAL(KIND=JPRB) :: ZSSS5(KPROMA)
REAL(KIND=JPRB) :: ZCCC5(KPROMA)
REAL(KIND=JPRB) :: ZNORDX5(KPROMA)
REAL(KIND=JPRB) :: ZNORDY5(KPROMA)
REAL(KIND=JPRB) :: ZCOSCI5(KPROMA)
REAL(KIND=JPRB) :: ZSINSI5(KPROMA)
REAL(KIND=JPRB) :: ZCODLAM5(KPROMA)
REAL(KIND=JPRB) :: ZSIDLAM5(KPROMA)
REAL(KIND=JPRB) :: ZCOPHI5(KPROMA)
REAL(KIND=JPRB) :: ZPP5(KPROMA)
REAL(KIND=JPRB) :: ZQQ5(KPROMA)

REAL(KIND=JPRB) :: ZAA, ZCODLAM, ZCOPHI, ZCOSCI, ZCOSLON, ZCOSLAT,&
 & ZDGUN, ZDLUN, ZLON, ZPP, ZQQ, ZREGPK, ZRR, ZRR2, ZSIDLAM,&
 & ZSINLAT, ZSINLON, ZSINSI, ZXP, ZXX, ZYP, ZYY, ZNORDX, ZNORDY  
REAL(KIND=JPRB) :: ZBIN, ZSS, ZCC, ZSSS, ZCCC, ZCOSLATS, ZSINLATP,&
 & ZSINLONP, ZCOSLATP, ZCOSLONP, ZSINLONS, ZCOSLONS, ZSINLATS, &
 & ZSINLONC, ZCOSLONC, ZSINLATC, ZCOSLATC, ZSINLON0R, ZCOSLON0R, &
 & ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "elarche5.intfb.h"

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARCHEAD',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & LADVF=>YDML_DYN%YRDYN%LADVF, &
 & REGPK=>YDEGSL%REGPK, RLON0R=>YDEGSL%RLON0R, RHSUD=>YDEGSL%RHSUD, &
 & RMERCAT=>YDEGSL%RMERCAT, RELONC=>YDEGSL%RELONC, RELATC=>YDEGSL%RELATC, &
 & EDELX=>YDEGEO%EDELX, EDELY=>YDEGEO%EDELY, LMAP=>YDEGEO%LMAP, &
 & LMRT=>YDEGEO%LMRT)
! ----------------------------------------------------------------------

!        0. Initialization.
!        ------------------

! Protection against use of MASS library vector routines
IF(N_VMASS > 0) THEN
  CALL ABOR1(' ELARCHEAD: ALADIN DOES NOT SUPPORT YET THE MASS LIBRARY ROUTINES')
ENDIF

ZEPS    = EPSILON(1.0_JPRB)*100.0_JPRB
ZDLUN   = REAL(YDSL%NDLUNG,JPRB)
ZDGUN   = REAL(YDSL%NDGUNG,JPRB)

LLCOMPUTE_OMVAK_O=LADVF

! ----------------------------------------------------------------------

!        1. Calculations.
!        ----------------

IF (LMAP) THEN

  IF(REGPK > 0) THEN

    !    1. Lambert/Stereo case.
    !    -----------------------

    ZREGPK  = 1.0_JPRB/REGPK
    DO JLEV = 1, KFLEV

      CALL ELARCHE5(YDML_DYN%YYTCCO,YDML_DYN%YYTSCO,KPROMA,KSTART,KPROF,KFLEV,JLEV,LLCOMPUTE_OMVAK_O,YDSL,YDEGSL,YDEGEO,YDGSGEOM,&
       & PSCO5,PCCO5,ZXX5,ZYY5,ZRR25,ZRR5,ZAA5,ZSINLAT5,ZCOSLAT5,ZSINLATS5,ZCOSLATS5,ZSINLATP5,ZCOSLATP5,ZSINLON5,ZCOSLON5,&
       & ZSINLONS5,ZCOSLONS5,ZSINLONP5,ZCOSLONP5,ZSS15,ZCC15,ZSS25,ZCC25,ZSS35,ZCC35,ZSSS5,ZCCC5,ZNORDX5,ZNORDY5,ZCOSCI5,ZSINSI5,&
       & ZCODLAM5,ZSIDLAM5,ZCOPHI5,ZPP5,ZQQ5)

      DO JROF = KSTART, KPROF

        ! Initialization of local variables
        ZCOSLAT= 0.0_JPRB
        ZNORDX = 0.0_JPRB
        ZNORDY = 0.0_JPRB

        ! * calculation of the 2 omega x R vector
        IF(LLCOMPUTE_OMVAK_O) THEN
          ZNORDX=-2.0_JPRB*ROMEGA*RA*ZCOSLAT5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLAT)
          ZNORDY= 2.0_JPRB*ROMEGA*RA*ZCOSLAT5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLON)
          ZCOSLAT= &
           & 2.0_JPRB*ROMEGA*RA*(ZNORDY5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLON) &
           &                    -ZNORDX5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLAT))
        ENDIF

        ! * calculation of the matrix (p,q) * the compas matrix
        ZPP=ZNORDY5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)-ZNORDX5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)
        ZQQ=ZNORDX5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)+ZNORDY5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)
        ZNORDX=ZNORDX+ZQQ5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)-ZPP5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)
        ZNORDY=ZNORDY+ZPP5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)+ZQQ5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)
        PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)=0.0_JPRB
        PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)=0.0_JPRB

        ZCOPHI=-(ZPP5(JROF)*ZPP+ZQQ5(JROF)*ZQQ)/(1.0_JPRB+ZCOPHI5(JROF))
        ZSIDLAM=(YDGSGEOM%GEMU(JROF)+ZSINLAT5(JROF))*ZQQ&
         &      /(1.0_JPRB+ZCOPHI5(JROF))
        ZCODLAM=(1.0_JPRB+ZSINSI5(JROF))*ZPP&
         &      /(1.0_JPRB+ZCOPHI5(JROF))
        ZSINLAT=ZSIDLAM5(JROF)*ZQQ/(1.0_JPRB+ZCOPHI5(JROF))
        ZSINSI=ZCODLAM5(JROF)*ZPP/(1.0_JPRB+ZCOPHI5(JROF))
        ZCOSCI=ZPP/(1.0_JPRB+ZCOPHI5(JROF))

        ZCODLAM=ZCODLAM+ZCOSCI5(JROF) * ZCOPHI
        ZCOSCI =ZCOSCI +ZCODLAM5(JROF)* ZCOPHI
        ZSINSI =ZSINSI + ZCOPHI
        ZSINLON=- YDGSGEOM%GECLO(JROF)*ZSIDLAM + YDGSGEOM%GESLO(JROF)*ZCODLAM
        ZCOSLON=YDGSGEOM%GESLO(JROF)*ZSIDLAM + YDGSGEOM%GECLO(JROF)*ZCODLAM
        ZSINLAT=ZSINLAT+YDGSGEOM%GEMU(JROF)*ZSINSI
        ZCOSLAT=ZCOSLAT+YDGSGEOM%GSQM2(JROF)*ZCOSCI

        ! * calculation of compas
        ZRR=-(ZNORDX5(JROF)*ZNORDX+ZNORDY5(JROF)*ZNORDY)/ZRR5(JROF)
        ZXX=-RHSUD*ZNORDX/ZRR5(JROF)
        ZYY=-RHSUD*ZNORDY/ZRR5(JROF)

        ! * calculation of geographical longitude
        ZLON=ZCOSLON5(JROF)*ZSINLON-ZSINLON5(JROF)*ZCOSLON
        IF (((ZYY5(JROF)*RHSUD) /= 0.0_JPRB).AND.&
         &  (ZXX5(JROF) /= 0.0_JPRB)) THEN
          ZXX=ZXX-ZREGPK*RHSUD*ZYY5(JROF)*ZLON/&
           & (RHSUD*RHSUD*ZYY5(JROF)*ZYY5(JROF) + ZXX5(JROF)*ZXX5(JROF))
          ZYY=ZYY+ZREGPK*RHSUD*ZXX5(JROF)*ZLON/&
           & (RHSUD*RHSUD*ZYY5(JROF)*ZYY5(JROF) + ZXX5(JROF)*ZXX5(JROF))
        ENDIF

        ! * calculation of geographical latitude: sinus and cosinus
        IF (ABS(ZCOSLAT5(JROF)) > 0.0_JPRB) THEN
          ZSINLAT=ZSINLAT-ZSINLAT5(JROF)/ZCOSLAT5(JROF)*ZCOSLAT
        ENDIF
        ZAA= - 2.0_JPRB * ZSINLAT5(JROF) * ZSINLAT /&
         &        (1.0_JPRB-ZAA5(JROF)*ZAA5(JROF))

        ZBIN=(0.5_JPRB + SIGN(0.5_JPRB,SQRT(ZRR25(JROF))-ZEPS))
        ZRR2=ZAA5(JROF)*ZREGPK*ZAA/ZRR25(JROF)
        ZRR2=ZRR2+ZBIN*0.5_JPRB*ZRR/ZRR5(JROF)
        ZXX=ZXX+2.0_JPRB*ZXX5(JROF)*ZRR2
        ZYY=ZYY+2.0_JPRB*ZYY5(JROF)*ZRR2

        IF(LLCOMPUTE_OMVAK_O) THEN
          PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLON)=EDELX*ZXX
          PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLAT)=EDELY*ZYY
        ELSE
          PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO)=PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO)+EDELX*ZXX
          PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO)=PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO)+EDELY*ZYY
        ENDIF

      ENDDO

    ENDDO

  ELSEIF ((REGPK == 0).AND.LMRT) THEN

    !    2.1 Mercator Rotated Tilted case.
    !    ---------------------------------

    ZSINLONC = SIN(RELONC)
    ZCOSLONC = COS(RELONC)
    ZSINLATC = SIN(RELATC)
    ZCOSLATC = COS(RELATC)
    ZSINLON0R = SIN(RLON0R)
    ZCOSLON0R = COS(RLON0R)

    DO JLEV = 1, KFLEV

      CALL ELARCHE5(YDML_DYN%YYTCCO,YDML_DYN%YYTSCO,KPROMA,KSTART,KPROF,KFLEV,JLEV,LLCOMPUTE_OMVAK_O,YDSL,YDEGSL,YDEGEO,YDGSGEOM,&
       & PSCO5,PCCO5,ZXX5,ZYY5,ZRR25,ZRR5,ZAA5,ZSINLAT5,ZCOSLAT5,ZSINLATS5,ZCOSLATS5,ZSINLATP5,ZCOSLATP5,ZSINLON5,ZCOSLON5,&
       & ZSINLONS5,ZCOSLONS5,ZSINLONP5,ZCOSLONP5,ZSS15,ZCC15,ZSS25,ZCC25,ZSS35,ZCC35,ZSSS5,ZCCC5,ZNORDX5,ZNORDY5,ZCOSCI5,ZSINSI5,&
       & ZCODLAM5,ZSIDLAM5,ZCOPHI5,ZPP5,ZQQ5)

      DO JROF = KSTART, KPROF

        ! * calculation of the 2 omega x R vector

        IF (LLCOMPUTE_OMVAK_O) THEN
          ZNORDX=-2.0_JPRB*ROMEGA*RA*ZCOSLAT5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLAT)
          ZNORDY= 2.0_JPRB*ROMEGA*RA*ZCOSLAT5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLON)
          ZCOSLAT= &
           & 2.0_JPRB*ROMEGA*RA*(ZNORDY5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLON) &
           &                    -ZNORDX5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLAT))
        ELSE
          ! Initialization of local variables
          ZNORDX=0.0_JPRB
          ZNORDY=0.0_JPRB
          ZCOSLAT=0.0_JPRB
        ENDIF

        ! * calculation of the matrix (p,q) * the compas matrix

        ZPP=ZNORDY5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)-ZNORDX5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)
        ZQQ=ZNORDX5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)+ZNORDY5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)
        ZNORDX=ZNORDX+ZQQ5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)-ZPP5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)
        ZNORDY=ZNORDY+ZPP5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)+ZQQ5(JROF)*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)
        PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)=0.0_JPRB
        PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)=0.0_JPRB

        ZCOPHI=-(ZPP5(JROF)*ZPP+ZQQ5(JROF)*ZQQ)/(1.0_JPRB+ZCOPHI5(JROF))
        ZSIDLAM=(YDGSGEOM%GEMU(JROF)+ZSINLAT5(JROF))*ZQQ&
         &      /(1.0_JPRB+ZCOPHI5(JROF))
        ZCODLAM=(1.0_JPRB+ZSINSI5(JROF))*ZPP&
         &      /(1.0_JPRB+ZCOPHI5(JROF))
        ZSINLAT=ZSIDLAM5(JROF)*ZQQ/(1.0_JPRB+ZCOPHI5(JROF))
        ZSINSI=ZCODLAM5(JROF)*ZPP/(1.0_JPRB+ZCOPHI5(JROF))
        ZCOSCI=ZPP/(1.0_JPRB+ZCOPHI5(JROF))

        ZCODLAM=ZCODLAM+ZCOSCI5(JROF) * ZCOPHI
        ZCOSCI =ZCOSCI +ZCODLAM5(JROF)* ZCOPHI
        ZSINSI =ZSINSI + ZCOPHI
        ZSINLON=-YDGSGEOM%GECLO(JROF)*ZSIDLAM + YDGSGEOM%GESLO(JROF)*ZCODLAM
        ZCOSLON=YDGSGEOM%GESLO(JROF)*ZSIDLAM + YDGSGEOM%GECLO(JROF)*ZCODLAM
        ZSINLAT=ZSINLAT+YDGSGEOM%GEMU(JROF)*ZSINSI
        ZCOSLAT=ZCOSLAT+YDGSGEOM%GSQM2(JROF)*ZCOSCI

        ! * calculation of compass at origin point

        ZBIN=0.5_JPRB+SIGN(0.5_JPRB,ZCOSLATS5(JROF)-ZEPS)
        
        ZSS=ZBIN*ZNORDX
        ZCC=ZBIN*ZNORDY

        ZSSS = (-ZCOSLON0R*ZSINLATC*ZSS -ZSINLON0R*ZSINLAT5(JROF)*ZCC)&
         &  /MAX(ZCOSLATS5(JROF),ZEPS)
        ZCCC = (-ZSINLON0R*ZSS +ZCOSLON0R*ZSINLATC*ZSINLAT5(JROF)*ZCC)&
         &  /MAX(ZCOSLATS5(JROF),ZEPS)
        ZCOSLATS = (-ZSS35(JROF)*ZSS -ZCC35(JROF)*ZCC)*ZBIN&
         &  /MAX(ZCOSLATS5(JROF),ZEPS)
        ZSINLAT=ZSINLAT + (-ZSINLON0R*ZSSS5(JROF)&
         & + ZCOSLON0R*ZSINLATC*ZCCC5(JROF))*ZCC/MAX(ZCOSLATS5(JROF),ZEPS)
        ZCOSLAT=ZCOSLAT + ZCOSLON0R*ZCOSLATC*ZCC/MAX(ZCOSLATS5(JROF),ZEPS)


        ! * calculation of Geogr longitude lambda : sin and cos

        ZBIN=0.5_JPRB+SIGN(0.5_JPRB,ZCOSLAT5(JROF)-ZEPS)

        ZCCC = ZCCC + ZSINLONC*ZSINLON + ZCOSLONC*ZCOSLON
        ZSSS = ZSSS + ZCOSLONC*ZSINLON - ZSINLONC*ZCOSLON

        ZSS = ZBIN*ZSSS
        ZCC = ZBIN*ZCCC

        ZSINLATP = -ZSINLATC*ZCC/MAX(ZCOSLAT5(JROF),ZEPS)
        ZSINLONP = ZCOSLATP5(JROF)*ZSS/MAX(ZCOSLAT5(JROF),ZEPS)
        ZCOSLATP = (ZCOSLATC*ZCOSLONP5(JROF)*ZCC +ZSINLONP5(JROF)*ZSS)&
         &  /MAX(ZCOSLAT5(JROF),ZEPS)
        ZCOSLONP = ZCOSLATC*ZCOSLATP5(JROF)*ZCC/MAX(ZCOSLAT5(JROF),ZEPS)
        ZCOSLAT = ZCOSLAT - (ZCC25(JROF)*ZCC +ZSS25(JROF)*ZSS)*ZBIN&
         &  /MAX(ZCOSLAT5(JROF),ZEPS)

        ! * calculation of Geogr latitude theta : sin and cos   

        IF (ABS(ZCOSLAT5(JROF)) > 0.0_JPRB) THEN
          ZSINLAT=ZSINLAT-ZSINLAT5(JROF)/ZCOSLAT5(JROF)*ZCOSLAT
        ENDIF
        ZSINLATP = ZSINLATP + ZCOSLATC*ZSINLAT
        ZCOSLONP = ZCOSLONP + ZSINLATC*ZCOSLATP5(JROF)*ZSINLAT
        ZCOSLATP = ZCOSLATP + ZSINLATC*ZCOSLONP5(JROF)*ZSINLAT

        ! * calculation of R longitude lambda' : sin and cos

        ZBIN=0.5_JPRB+SIGN(0.5_JPRB,ZCOSLATP5(JROF)-ZEPS)

        ZSS= ZBIN*ZSINLONP
        ZCC= ZBIN*ZCOSLONP
        ZSINLONS = ZCOSLON0R*ZCOSLATS5(JROF)*ZSS&
         &  /MAX(ZCOSLATP5(JROF),ZEPS)
        ZCOSLONS = ZCOSLATS5(JROF)*ZCC/MAX(ZCOSLATP5(JROF),ZEPS)
        ZSINLATS = ZSINLON0R*ZSS/MAX(ZCOSLATP5(JROF),ZEPS)
        ZCOSLATS = ZCOSLATS+(ZCOSLONS5(JROF)*ZCC&
         &  +ZCOSLON0R*ZSINLONS5(JROF)*ZSS)/MAX(ZCOSLATP5(JROF),ZEPS)
        ZCOSLATP = ZCOSLATP-(ZCC15(JROF)*ZCC+ZSS15(JROF)*ZSS)*ZBIN&
         &  /MAX(ZCOSLATP5(JROF),ZEPS)

        ! * calculation of R latitude theta' : sin and cos

        IF (ABS(ZCOSLATP5(JROF)) > 0.0_JPRB) THEN
          ZSINLATP = ZSINLATP-ZSINLATP5(JROF)/ZCOSLATP5(JROF)*ZCOSLATP
        ENDIF
        ZSINLATS = ZSINLATS + ZCOSLON0R*ZSINLATP
        ZSINLONS = ZSINLONS - ZSINLON0R*ZCOSLATS5(JROF)*ZSINLATP
        ZCOSLATS = ZCOSLATS - ZSINLON0R*ZSINLONS5(JROF)*ZSINLATP

        ! * calculation of RT longitude lambda" (and sin and cos)

        ZXX = RMERCAT * (&
         & ZCOSLONS5(JROF)*ZSINLONS-ZSINLONS5(JROF)*ZCOSLONS )

        ! * calculation of RT latitude theta" (sin and cos)

        IF (ABS(ZCOSLATS5(JROF)) > 0.0_JPRB) THEN
          ZSINLATS=ZSINLATS-ZSINLATS5(JROF)/ZCOSLATS5(JROF)*ZCOSLATS
        ENDIF
        ZAA = -2.0_JPRB*ZSINLATS/((1.0_JPRB+ZAA5(JROF))*(1.0_JPRB+ZAA5(JROF)))

        ZYY = -2.0_JPRB*RMERCAT*ZAA5(JROF)*ZAA
        ZXP = ZXX
        ZYP = ZYY

        IF(LLCOMPUTE_OMVAK_O) THEN
          PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLON) = EDELX*ZXP
          PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLAT) = EDELY*ZYP
        ELSE
          PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO) = PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO) + EDELX*ZXP
          PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO) = PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO) + EDELY*ZYP
        ENDIF

      ENDDO

    ENDDO

  ELSEIF((REGPK == 0).AND.(.NOT.LMRT)) THEN

    !    2.2 Mercator case.
    !    ------------------

    DO JLEV = 1, KFLEV

      CALL ELARCHE5(YDML_DYN%YYTCCO,YDML_DYN%YYTSCO,KPROMA,KSTART,KPROF,KFLEV,JLEV,LLCOMPUTE_OMVAK_O,YDSL,YDEGSL,YDEGEO,YDGSGEOM,&
       & PSCO5,PCCO5,ZXX5,ZYY5,ZRR25,ZRR5,ZAA5,ZSINLAT5,ZCOSLAT5,ZSINLATS5,ZCOSLATS5,ZSINLATP5,ZCOSLATP5,ZSINLON5,ZCOSLON5,&
       & ZSINLONS5,ZCOSLONS5,ZSINLONP5,ZCOSLONP5,ZSS15,ZCC15,ZSS25,ZCC25,ZSS35,ZCC35,ZSSS5,ZCCC5,ZNORDX5,ZNORDY5,ZCOSCI5,ZSINSI5,&
       & ZCODLAM5,ZSIDLAM5,ZCOPHI5,ZPP5,ZQQ5)

      DO JROF = KSTART, KPROF

        ! Initialization of local variable
        ZCOSLAT= 0.0_JPRB

        ! * calculation of the 2 omega x R vector

        IF (LLCOMPUTE_OMVAK_O) THEN
          ZCOSLAT=2.0_JPRB*ROMEGA*RA*PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLON)
        ENDIF

        ! * calculation of the matrix (p,q) * the compas matrix

        ZPP = PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)
        ZQQ = PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)
        PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQX)=  0.0_JPRB
        PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RQY)=  0.0_JPRB

        ZCOPHI=-(ZPP5(JROF)*ZPP+ZQQ5(JROF)*ZQQ)/(1.0_JPRB+ZCOPHI5(JROF))
        ZSIDLAM=(YDGSGEOM%GEMU(JROF)+ZSINLAT5(JROF))*ZQQ&
         &      /(1.0_JPRB+ZCOPHI5(JROF))
        ZCODLAM=(1.0_JPRB+ZSINSI5(JROF))*ZPP&
         &      /(1.0_JPRB+ZCOPHI5(JROF))
        ZSINLAT=ZSIDLAM5(JROF)*ZQQ/(1.0_JPRB+ZCOPHI5(JROF))
        ZSINSI=ZCODLAM5(JROF)*ZPP/(1.0_JPRB+ZCOPHI5(JROF))
        ZCOSCI=ZPP/(1.0_JPRB+ZCOPHI5(JROF))

        ZCODLAM=ZCODLAM+ZCOSCI5(JROF) * ZCOPHI
        ZCOSCI =ZCOSCI +ZCODLAM5(JROF)* ZCOPHI
        ZSINSI =ZSINSI + ZCOPHI
        ZSINLON=- YDGSGEOM%GECLO(JROF)*ZSIDLAM + YDGSGEOM%GESLO(JROF)*ZCODLAM
        ZCOSLON=YDGSGEOM%GESLO(JROF)*ZSIDLAM + YDGSGEOM%GECLO(JROF)*ZCODLAM
        ZSINLAT=ZSINLAT+YDGSGEOM%GEMU(JROF)*ZSINSI
        ZCOSLAT=ZCOSLAT+YDGSGEOM%GSQM2(JROF)*ZCOSCI

        ! * calculation of geographical longitude
        ZXX=(ZCOSLON5(JROF)*ZSINLON-ZSINLON5(JROF)*ZCOSLON)*RMERCAT

        ! * calculation of geographical latitude: sinus and cosinus
        IF (ABS(ZCOSLAT5(JROF)) > 0.0_JPRB) THEN
          ZSINLAT=ZSINLAT-ZSINLAT5(JROF)/ZCOSLAT5(JROF)*ZCOSLAT
        ENDIF
        ZAA= - 2.0_JPRB * ZSINLAT5(JROF) * ZSINLAT /&
         &        (1.0_JPRB-ZAA5(JROF)*ZAA5(JROF))

        ZYY=-2.0_JPRB * RMERCAT * ZAA5(JROF) * ZAA
        ZXP=ZXX
        ZYP=ZYY

        IF(LLCOMPUTE_OMVAK_O) THEN
          PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLON)=EDELX*ZXP
          PCCO(JROF,JLEV,YDML_DYN%YYTCCO%M_RLAT)=EDELY*ZYP
        ELSE
          PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO)=PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_COSCO)+EDELX*ZXP
          PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO)=PSCO(JROF,JLEV,YDML_DYN%YYTSCO%M_SINCO)+EDELY*ZYP
        ENDIF

      ENDDO

    ENDDO

  ENDIF

ELSE

  !      3. Academic case.
  !      -----------------

  PCCO(KSTART:KPROF,1:KFLEV,YDML_DYN%YYTCCO%M_RQX) = 0.0_JPRB
  PCCO(KSTART:KPROF,1:KFLEV,YDML_DYN%YYTCCO%M_RQY) = 0.0_JPRB

ENDIF

! ----------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ELARCHEAD',1,ZHOOK_HANDLE)
END SUBROUTINE ELARCHEAD
