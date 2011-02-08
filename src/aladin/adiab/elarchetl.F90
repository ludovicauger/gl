!option! -O nomove
!OCL NOEVAL
SUBROUTINE ELARCHETL(KPROMA,KSTART,KPROF ,KFLEV ,&
 & PGEMU ,PGSQM2,PGECLO,PGESLO,&
 & PIX   ,PJY   ,PQX   ,PQY   ,&
 & POMVRL,POMVRM,&
 & PIX5  ,PJY5  ,PQX5  ,PQY5  ,&
 & POMVRL5,POMVRM5 )  

!**** *ELARCHETL - semi-Lagrangian scheme (tangent-linear version):
!                  research of (lat,lon) coordinates of the
!                  origin point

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

!     *CALL* *ELARCHETL(...)

!     Explicit arguments:
!     -------------------

!     INPUT:
!       KPROMA      - horizontal dimension
!       KSTART      - start of work
!       KPROF       - depth of work
!       KFLEV       - vertical dimension
!       PGEMU       - sinus   of the grid-point geographical latitude
!       PGSQM2      - cosinus of the grid-point geographical latitude
!       PGECLO      - cosinus of the grid-point geographical longitude
!       PGESLO      - sinus   of the grid-point geographical longitude
!       PIX         - x-coordinate of the origin point in the
!                     fractional system (not in metres!)
!       PJY         - y-coordinate of the origin point in the
!                     fractional system (not in metres!)
! --------------------- trajectory variables -------------------------
!       PIX5        - x-coordinate of the origin point in the
!                     fractional system (not in metres!)
!       PJY5        - y-coordinate of the origin point in the
!                     fractional system (not in metres!)
! --------------------------------------------------------------------

!     INPUT/OUTPUT:
!       POMVRL      - input : x-coordinate of the "true" origin point
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF option
!                   - output: x-component of the 2 omega x R
!       POMVRM      - input : y-coordinate of the "true" origin point
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF option
!                   - output: y-component of the 2 omega x R
! --------------------- trajectory variables -------------------------
!       POMVRL5     - input : x-coordinate of the "true" origin point
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF option
!                   - output: x-component of the 2 omega x R
!       POMVRM5     - input : y-coordinate of the "true" origin point
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF option
!                   - output: y-component of the 2 omega x R
! --------------------------------------------------------------------

!     OUTPUT:
!       PQX         - first element of the wind displacement matrix (p,q)
!       PQY         - second element of the wind displacement matrix (p,q)
! --------------------- trajectory variables -------------------------
!       PQX5        - first element of the wind displacement matrix
!       PQY5        - second element of the wind displacement matrix
! --------------------------------------------------------------------

!             W A R N I N G:
!             ==============

!       The output wind rotation matrix (PQX,PQY) contains in fact product
!       of two matrices: A * B, A being the "true" (p,q) rotation
!       matrix as described in the documentation, B being the
!       rotation matrix which provides (ug, vg) wind vector (g denotes
!       here for geographic components) starting from the "physical"
!       (that means non reduced!) map wind (u,v) at the origin point.
!       Then "true" (p,q) matrix takes care for displacement of the
!       GEOGRAPHIC wind components between the origin and the final
!       points of the trajectory. The rest of transformation at the
!       final point is done by the rotation matrix back to the "map"
!       north and east later in LAPINE. In total 3 rotation matrices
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
!       Called by LARCINATL

!     Author.
!     -------
!       Filip Vana

!     Modifications.
!     --------------
!       Original : 17-MAY 2006.
!       F. Vana  24-Apr-2009: LMRT code + bugfix
!       K. Yessad (Aug 2009): always use root (QX,QY) for (p,q) variables names
! ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LVERCOR
USE YOMDIM   , ONLY : NDGUNG   ,NDLUNG
USE YOMDYN   , ONLY : LADVF    ,LADVFW
USE YOMCST   , ONLY : ROMEGA   ,RA
USE YEMGEO   , ONLY : EDELX    ,EDELY    ,LMAP     ,LMRT
USE YEMGSL   , ONLY : REGPK    ,RLON0R   ,RHSUD    ,RMERCAT ,&
   &  RELONC   ,RELATC
USE YOMJFH   , ONLY : N_VMASS

! ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIX(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PJY(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIX5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PJY5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQX(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQY(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQX5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQY5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POMVRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POMVRM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POMVRL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POMVRM5(KPROMA,KFLEV) 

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
REAL(KIND=JPRB) :: ZCOSCO5(KPROMA)
REAL(KIND=JPRB) :: ZSINSI5(KPROMA)
REAL(KIND=JPRB) :: ZCODLAM5(KPROMA)
REAL(KIND=JPRB) :: ZSIDLAM5(KPROMA)
REAL(KIND=JPRB) :: ZCOPHI5(KPROMA)
REAL(KIND=JPRB) :: ZPP5(KPROMA)
REAL(KIND=JPRB) :: ZQQ5(KPROMA)

REAL(KIND=JPRB) :: ZAA, ZCODLAM, ZCOPHI, ZCOSCO, ZCOSLAT, ZCOSLON,&
 & ZCOSLATS, ZSINLATS, ZLONS, ZSINLONS, ZCOSLONS, ZSINLATP, ZCOSLATP, &
 & ZDGUN, ZDLUN, ZLON, ZNORDX, ZNORDY, ZPP, ZQQ, ZREGPK, ZRR, ZRR2, &
 & ZSIDLAM, ZSINLAT, ZSINLON, ZSINLONP, ZCOSLONP, &
 & ZSINSI, ZXP, ZXX, ZYP, ZYY, ZSS, ZCC, ZSSS, ZCCC
REAL(KIND=JPRB) :: ZSINLONC, ZCOSLONC, ZSINLATC, ZCOSLATC, ZSINLON0R, &
 & ZCOSLON0R
REAL(KIND=JPRB) :: ZEPS, ZBIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "elarche5.intfb.h"

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARCHETL',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------

!        0. Initialization.
!        ------------------

! Protection against use of MASS library vector routines
IF(N_VMASS > 0) THEN
  CALL ABOR1(' ELARCHETL: ALADIN DOES NOT SUPPORT YET THE MASS LIBRARY ROUTINES')
ENDIF

ZEPS    = EPSILON(1.0_JPRB)*100.0_JPRB

ZDLUN   = REAL(NDLUNG,JPRB)
ZDGUN   = REAL(NDGUNG,JPRB)

LLCOMPUTE_OMVAK_O= &
 & (((.NOT.LVERCOR).AND.LADVF).OR.(LVERCOR.AND.(LADVF.OR.LADVFW)))  

! ----------------------------------------------------------------------

!        1. Calculations.
!        ----------------

IF (LMAP) THEN

  IF(REGPK > 0) THEN

    !    1. Lambert/Stereo case.
    !    -----------------------

    ZREGPK  = 1.0_JPRB/REGPK
    DO JLEV = 1, KFLEV

      CALL ELARCHE5(KPROMA,KSTART,KPROF,KFLEV,JLEV, &
       & LLCOMPUTE_OMVAK_O,PGEMU,PGSQM2,PGECLO,PGESLO,&
       & PIX5,PJY5,PQX5,PQY5,&
       & ZXX5, ZYY5, ZRR25, ZRR5, ZAA5, ZSINLAT5, ZCOSLAT5, &
       & ZSINLATS5, ZCOSLATS5, ZSINLATP5, ZCOSLATP5, &
       & ZSINLON5, ZCOSLON5, ZSINLONS5, ZCOSLONS5, ZSINLONP5, ZCOSLONP5, &
       & ZSS15, ZCC15, ZSS25, ZCC25, ZSS35, ZCC35, ZSSS5, ZCCC5, &
       & ZNORDX5, ZNORDY5, ZCOSCO5, ZSINSI5,&
       & ZCODLAM5, ZSIDLAM5, ZCOPHI5, ZPP5, ZQQ5,&
       & POMVRL5,POMVRM5 )

      DO JROF = KSTART, KPROF

        IF(LLCOMPUTE_OMVAK_O) THEN
          ZXX = POMVRL(JROF,JLEV)*EDELX
          ZYY = POMVRM(JROF,JLEV)*EDELY
        ELSE
          ZXX = PIX(JROF,JLEV)*EDELX
          ZYY = PJY(JROF,JLEV)*EDELY
        ENDIF
        ZRR2= 2.0_JPRB*ZXX5(JROF)*ZXX + 2.0_JPRB*ZYY5(JROF)*ZYY
        ZRR = (0.5_JPRB + SIGN(0.5_JPRB,SQRT(ZRR25(JROF))-ZEPS)) &
         &    *0.5_JPRB/ZRR5(JROF) * ZRR2
        ZAA = ZAA5(JROF)*ZREGPK/ZRR25(JROF) *ZRR2

        ! * calculation of geographical latitude: sinus and cosinus

        ZSINLAT = -2.0_JPRB * ZSINLAT5(JROF)/ &
         &        (1.0_JPRB-ZAA5(JROF)*ZAA5(JROF)) *ZAA
        IF (ABS(ZCOSLAT5(JROF)) > 0.0_JPRB) THEN
          ZCOSLAT = -ZSINLAT5(JROF)/ZCOSLAT5(JROF)*ZSINLAT
        ELSE
          ZCOSLAT = 0.0_JPRB
        ENDIF

        ! * calculation of geographical longitude

        IF (((ZYY5(JROF)*RHSUD) == 0.0_JPRB).OR. &
         &  (ZXX5(JROF) == 0.0_JPRB)) THEN
          ZLON = 0.0_JPRB
        ELSE
          ZLON =  ZREGPK*RHSUD*(ZXX5(JROF)*ZYY-ZXX*ZYY5(JROF))/ &
           & ((RHSUD*ZYY5(JROF))**2.0_JPRB + ZXX5(JROF)*ZXX5(JROF))
        ENDIF
        ZSINLON =  ZCOSLON5(JROF)*ZLON
        ZCOSLON = -ZSINLON5(JROF)*ZLON

        ! * calculation of compas

        ZNORDX  = (-RHSUD*ZXX -ZNORDX5(JROF)*ZRR)/ZRR5(JROF)
        ZNORDY  = (-RHSUD*ZYY -ZNORDY5(JROF)*ZRR)/ZRR5(JROF)

        ! * calculation of the matrix (p,q) * the compas matrix

        ZCOSCO  = PGSQM2(JROF) * ZCOSLAT
        ZSINSI  = PGEMU (JROF) * ZSINLAT
        ZCODLAM = PGECLO(JROF) * ZCOSLON   +PGESLO(JROF) * ZSINLON
        ZSIDLAM = PGESLO(JROF) * ZCOSLON   -PGECLO(JROF) * ZSINLON
        ZCOPHI  = ZSINSI + ZCOSCO * ZCODLAM5(JROF) &
         &               + ZCOSCO5(JROF) * ZCODLAM

        ZPP     = (ZCOSCO+ ZSINSI*ZCODLAM5(JROF) + &
         &        (1.0_JPRB+ZSINSI5(JROF))*ZCODLAM &
         &        - ZPP5(JROF)*ZCOPHI) /(1.0_JPRB+ZCOPHI5(JROF))
        ZQQ     = (ZSINLAT*ZSIDLAM5(JROF) +        &
         &        (PGEMU(JROF)+ZSINLAT5(JROF))*ZSIDLAM &
         &       - ZQQ5(JROF)*ZCOPHI) /(1.0_JPRB+ZCOPHI5(JROF))

        PQX(JROF,JLEV) = ZPP*ZNORDY5(JROF) + ZPP5(JROF)*ZNORDY &
         &            + ZQQ*ZNORDX5(JROF) + ZQQ5(JROF)*ZNORDX
        PQY(JROF,JLEV) =-ZPP*ZNORDX5(JROF) - ZPP5(JROF)*ZNORDX &
         &            + ZQQ*ZNORDY5(JROF) + ZQQ5(JROF)*ZNORDY

        ! * calculation of the 2 omega x R vector

        IF (LLCOMPUTE_OMVAK_O) THEN
          POMVRL(JROF,JLEV)= 2.0_JPRB*ROMEGA*RA* &
           & (ZCOSLAT*ZNORDY5(JROF)+ZCOSLAT5(JROF)*ZNORDY)
          POMVRM(JROF,JLEV)= -2.0_JPRB*ROMEGA*RA* &
           & (ZCOSLAT*ZNORDX5(JROF)+ZCOSLAT5(JROF)*ZNORDX)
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

      CALL ELARCHE5(KPROMA,KSTART,KPROF,KFLEV,JLEV, &
       & LLCOMPUTE_OMVAK_O,PGEMU,PGSQM2,PGECLO,PGESLO,&
       & PIX5,PJY5,PQX5,PQY5,&
       & ZXX5, ZYY5, ZRR25, ZRR5, ZAA5, ZSINLAT5, ZCOSLAT5, &
       & ZSINLATS5, ZCOSLATS5, ZSINLATP5, ZCOSLATP5, &
       & ZSINLON5, ZCOSLON5, ZSINLONS5, ZCOSLONS5, ZSINLONP5, ZCOSLONP5, &
       & ZSS15, ZCC15, ZSS25, ZCC25, ZSS35, ZCC35, ZSSS5, ZCCC5, &
       & ZNORDX5, ZNORDY5, ZCOSCO5, ZSINSI5,&
       & ZCODLAM5, ZSIDLAM5, ZCOPHI5, ZPP5, ZQQ5,&
       & POMVRL5,POMVRM5 )

      DO JROF = KSTART, KPROF

        IF(LLCOMPUTE_OMVAK_O) THEN
          ZXP = POMVRL(JROF,JLEV)*EDELX
          ZYP = POMVRM(JROF,JLEV)*EDELY
        ELSE
          ZXP = PIX(JROF,JLEV)*EDELX
          ZYP = PJY(JROF,JLEV)*EDELY
        ENDIF

        ZXX = ZXP
        ZYY = ZYP
        ZAA = -2.0_JPRB*RMERCAT*ZAA5(JROF)*ZYY

        ! * calculation of RT latitude theta" (sin and cos)

        !ZSINLATS = -2.0_JPRB*ZAA/((1.0_JPRB+ZAA5(JROF))*(1.0_JPRB+ZAA5(JROF)))
        ZSINLATS = -2.0_JPRB*ZSINLATS5(JROF)/(1.0_JPRB-ZAA5(JROF)*ZAA5(JROF)) &
         & *ZAA
        IF (ABS(ZCOSLATS5(JROF)) > 0.0_JPRB) THEN
          ZCOSLATS = -ZSINLATS5(JROF)/ZCOSLATS5(JROF)*ZSINLATS
        ELSE
          ZCOSLATS = 0.0_JPRB
        ENDIF

        ! * calculation of RT longitude lambda" (and sin and cos)

        ZLONS    =  ZXX * RMERCAT  
        ZSINLONS =  ZCOSLONS5(JROF)*ZLONS
        ZCOSLONS = -ZSINLONS5(JROF)*ZLONS

        ! * calculation of R latitude theta' : sin and cos

        ZSINLATP = ZCOSLON0R*ZSINLATS &
         & - ZSINLON0R*ZCOSLATS5(JROF)*ZSINLONS &
         & - ZSINLON0R*ZSINLONS5(JROF)*ZCOSLATS
        IF (ABS(ZCOSLATP5(JROF)) > 0.0_JPRB) THEN
          ZCOSLATP = -ZSINLATP5(JROF)/ZCOSLATP5(JROF)*ZSINLATP
        ELSE
          ZCOSLATP = 0.0_JPRB
        ENDIF

        ! * calculation of R longitude lambda' : sin and cos

        ZBIN=0.5_JPRB+SIGN(0.5_JPRB,ZCOSLATP5(JROF)-ZEPS)

        ZSS=ZSINLON0R*ZSINLATS &
         & +ZCOSLON0R*ZCOSLATS5(JROF)*ZSINLONS &
         & +ZCOSLON0R*ZSINLONS5(JROF)*ZCOSLATS
        ZSS=(ZSS-ZSS15(JROF)*ZBIN*ZCOSLATP)/MAX(ZCOSLATP5(JROF),ZEPS)
        ZCC=((ZCOSLATS5(JROF)*ZCOSLONS + ZCOSLONS5(JROF)*ZCOSLATS) &
         & -(ZCC15(JROF)*ZBIN*ZCOSLATP))/MAX(ZCOSLATP5(JROF),ZEPS)
        ZSINLONP = ZBIN*(ZSS)
        ZCOSLONP = ZBIN*(ZCC)

        ! * calculation of Geogr latitude theta : sin and cos   

        ZSINLAT = ZCOSLATC*ZSINLATP &
         & + ZSINLATC*ZCOSLATP5(JROF)*ZCOSLONP &
         & + ZSINLATC*ZCOSLONP5(JROF)*ZCOSLATP
        IF (ABS(ZCOSLAT5(JROF)) > 0.0_JPRB) THEN
          ZCOSLAT = -ZSINLAT5(JROF)/ZCOSLAT5(JROF)*ZSINLAT
        ELSE
          ZCOSLAT = 0.0_JPRB
        ENDIF

        ! * calculation of Geogr longitude lambda : sin and cos

        ZBIN=0.5_JPRB+SIGN(0.5_JPRB,ZCOSLAT5(JROF)-ZEPS)

        ZSS=(ZCOSLATP5(JROF)*ZSINLONP + ZSINLONP5(JROF)*ZCOSLATP  &
         & - ZSS25(JROF)*ZBIN*ZCOSLAT)/MAX(ZCOSLAT5(JROF),ZEPS)
        ZCC=(-ZSINLATC*ZSINLATP &
         & +ZCOSLATC*ZCOSLATP5(JROF)*ZCOSLONP &
         & +ZCOSLATC*ZCOSLATP*ZCOSLONP5(JROF) &
         & -ZCC25(JROF)*ZBIN*ZCOSLAT)/MAX(ZCOSLAT5(JROF),ZEPS)

        ZSSS = ZBIN*(ZSS)
        ZCCC = ZBIN*(ZCC)

        ZSINLON = ZSINLONC*ZCCC + ZCOSLONC*ZSSS
        ZCOSLON = ZCOSLONC*ZCCC - ZSINLONC*ZSSS

        ! * calculation of compass at origin point

        ZBIN=0.5_JPRB+SIGN(0.5_JPRB,ZCOSLATS5(JROF)-ZEPS)

        ZCC = (ZCOSLON0R*(ZCOSLATC*ZCOSLAT &
         & + ZSINLATC*(ZSINLAT5(JROF)*ZCCC+ZCCC5(JROF)*ZSINLAT)) &
         & - ZSINLON0R*(ZSINLAT5(JROF)*ZSSS+ZSSS5(JROF)*ZSINLAT) &
         & - ZCC35(JROF)*ZBIN*ZCOSLATS)/MAX(ZCOSLATS5(JROF),ZEPS)
        ZSS = (-ZCOSLON0R*ZSINLATC*ZSSS  - ZSINLON0R *ZCCC &
         & - ZSS35(JROF)*ZBIN*ZCOSLATS)/MAX(ZCOSLATS5(JROF),ZEPS)

        ZNORDX = ZBIN*(ZSS)
        ZNORDY = ZBIN*(ZCC)

        ! * calculation of the matrix (p,q) * the compas matrix

        ZCOSCO  = PGSQM2(JROF) * ZCOSLAT
        ZSINSI  = PGEMU (JROF) * ZSINLAT
        ZCODLAM = PGECLO(JROF) * ZCOSLON + PGESLO(JROF) * ZSINLON
        ZSIDLAM = PGESLO(JROF) * ZCOSLON - PGECLO(JROF) * ZSINLON
        ZCOPHI  = ZSINSI + ZCODLAM5(JROF) * ZCOSCO &
         &               + ZCOSCO5(JROF) * ZCODLAM

        ZPP     = (ZCOSCO+ ZSINSI*ZCODLAM5(JROF) + &
         &        (1.0_JPRB+ZSINSI5(JROF))*ZCODLAM &
         &        - ZPP5(JROF)*ZCOPHI) /(1.0_JPRB+ZCOPHI5(JROF))
        ZQQ     = (ZSINLAT*ZSIDLAM5(JROF) +        &
         &        (PGEMU(JROF)+ZSINLAT5(JROF))*ZSIDLAM &
         &       - ZQQ5(JROF)*ZCOPHI) /(1.0_JPRB+ZCOPHI5(JROF))

        PQX(JROF,JLEV) = ZPP*ZNORDY5(JROF) + ZPP5(JROF)*ZNORDY &
         &            + ZQQ*ZNORDX5(JROF) + ZQQ5(JROF)*ZNORDX
        PQY(JROF,JLEV) =-ZPP*ZNORDX5(JROF) - ZPP5(JROF)*ZNORDX &
         &            + ZQQ*ZNORDY5(JROF) + ZQQ5(JROF)*ZNORDY

        ! * calculation of the 2 omega x R vector

        IF (LLCOMPUTE_OMVAK_O) THEN
          POMVRL(JROF,JLEV)= 2.0_JPRB*ROMEGA*RA* &
           & (ZCOSLAT*ZNORDY5(JROF)+ZCOSLAT5(JROF)*ZNORDY)
          POMVRM(JROF,JLEV)= -2.0_JPRB*ROMEGA*RA* &
           & (ZCOSLAT*ZNORDX5(JROF)+ZCOSLAT5(JROF)*ZNORDX)
        ENDIF

      ENDDO

    ENDDO

  ELSEIF((REGPK == 0).AND.(.NOT.LMRT)) THEN

    !    2.2 Mercator case.
    !    ------------------

    DO JLEV = 1, KFLEV

      CALL ELARCHE5(KPROMA,KSTART,KPROF,KFLEV,JLEV, &
       & LLCOMPUTE_OMVAK_O,PGEMU,PGSQM2,PGECLO,PGESLO,&
       & PIX5,PJY5,PQX5,PQY5,&
       & ZXX5, ZYY5, ZRR25, ZRR5, ZAA5, ZSINLAT5, ZCOSLAT5, &
       & ZSINLATS5, ZCOSLATS5, ZSINLATP5, ZCOSLATP5, &
       & ZSINLON5, ZCOSLON5, ZSINLONS5, ZCOSLONS5, ZSINLONP5, ZCOSLONP5, &
       & ZSS15, ZCC15, ZSS25, ZCC25, ZSS35, ZCC35, ZSSS5, ZCCC5, &
       & ZNORDX5, ZNORDY5, ZCOSCO5, ZSINSI5,&
       & ZCODLAM5, ZSIDLAM5, ZCOPHI5, ZPP5, ZQQ5,&
       & POMVRL5,POMVRM5 )

      DO JROF = KSTART, KPROF

        IF(LLCOMPUTE_OMVAK_O) THEN
          ZXP = POMVRL(JROF,JLEV)*EDELX
          ZYP = POMVRM(JROF,JLEV)*EDELY
        ELSE
          ZXP = PIX(JROF,JLEV)*EDELX
          ZYP = PJY(JROF,JLEV)*EDELY
        ENDIF

        ZXX = ZXP
        ZYY = ZYP
        ZAA = -2.0_JPRB * RMERCAT * ZAA5(JROF) * ZYY

        ! * calculation of geographical latitude: sinus and cosinus

        ZSINLAT = -2.0_JPRB * ZSINLAT5(JROF)/ &
         &        (1.0_JPRB-ZAA5(JROF)*ZAA5(JROF)) *ZAA
        !ZSINLAT = (-2.0_JPRB*ZAA)/((1.0_JPRB+ZAA5(JROF))**2 )
        IF (ABS(ZCOSLAT5(JROF)) > 0.0_JPRB) THEN
          ZCOSLAT = -ZSINLAT5(JROF)/ZCOSLAT5(JROF)*ZSINLAT
        ELSE
          ZCOSLAT = 0.0_JPRB
        ENDIF

        ! * calculation of geographical longitude

        ZLON    = ZXX * RMERCAT
        ZSINLON =  ZCOSLON5(JROF)*ZLON
        ZCOSLON = -ZSINLON5(JROF)*ZLON

        ! * calculation of the matrix (p,q) * the compas matrix

        ZCOSCO  = PGSQM2(JROF) * ZCOSLAT
        ZSINSI  = PGEMU (JROF) * ZSINLAT
        ZCODLAM = PGECLO(JROF) * ZCOSLON + PGESLO(JROF) * ZSINLON
        ZSIDLAM = PGESLO(JROF) * ZCOSLON - PGECLO(JROF) * ZSINLON
        ZCOPHI  = ZSINSI + ZCOSCO * ZCODLAM5(JROF) &
         &               + ZCOSCO5(JROF) * ZCODLAM

        ZPP     = (ZCOSCO+ZSINSI*ZCODLAM5(JROF)+(1.0_JPRB+ZSINSI5(JROF)) &
         &        *ZCODLAM -ZPP5(JROF)*ZCOPHI)/(1.0_JPRB+ZCOPHI5(JROF))
        ZQQ     = (ZSINLAT*ZSIDLAM5(JROF) + (PGEMU(JROF)+ZSINLAT5(JROF)) &
         &        *ZSIDLAM -ZQQ5(JROF)*ZCOPHI)/(1.0_JPRB+ZCOPHI5(JROF))

        PQX(JROF,JLEV) = ZPP
        PQY(JROF,JLEV) = ZQQ

        ! * calculation of the 2 omega x R vector

        IF (LLCOMPUTE_OMVAK_O) THEN
          POMVRL(JROF,JLEV)=  2.0_JPRB*ROMEGA*RA*ZCOSLAT
          POMVRM(JROF,JLEV)=  0.0_JPRB
        ENDIF

      ENDDO

    ENDDO

  ENDIF

ELSE

  !      3. Academic case.
  !      -----------------

  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF

      PQX5(JROF,JLEV) = 1.0_JPRB
      PQX(JROF,JLEV) = 0.0_JPRB
      PQY5(JROF,JLEV) = 0.0_JPRB
      PQY(JROF,JLEV) = 0.0_JPRB

    ENDDO
  ENDDO

ENDIF

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARCHETL',1,ZHOOK_HANDLE)
END SUBROUTINE ELARCHETL
