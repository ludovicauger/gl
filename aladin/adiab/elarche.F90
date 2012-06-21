SUBROUTINE ELARCHE(KPROMA,KSTART,KPROF ,KFLEV ,&
 & PGEMU ,PGSQM2,PGECLO,PGESLO,&
 & PIX   ,PJY   ,PO    ,PQ    ,&
 & POMVRL,POMVRM )  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LVERCOR
USE YOMDIM   , ONLY : NDGUNG   ,NDLUNG
USE YOMDYNA  , ONLY : LRWSDLW
USE YOMDYN   , ONLY : LADVF    ,LADVFW
USE YOMCST   , ONLY : ROMEGA   ,RA
USE YEMGEO   , ONLY : EDELX    ,EDELY    ,LMAP
USE YEMGSL   , ONLY : RIPORE   ,RJPORE   ,REGPK    ,RNOBILE  ,&
 & RLON0R   ,REBETA   ,RHSUD    ,RMERCAT  ,RESBETA  ,RECBETA  
USE YOMJFH   , ONLY : N_VMASS

!**** *ELARCHE  -  semi-Lagrangian scheme:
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

!     *CALL* *ELARCHE(KPROMA,KSTART,KPROF ,KFLEV ,
!                     PGEMU ,PGSQM2,PGECLO,PGESLO,
!                     PIX   ,PJY   ,PO    ,PQ    ,
!                     POMVRL,POMVRM )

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

!     INPUT/OUTPUT:
!       POMVRL      - input : x-coordinate of the "true" origin point
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF option
!                   - output: x-component of the 2 omega x R
!       POMVRM      - input : y-coordinate of the "true" origin point
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF option
!                   - output: y-component of the 2 omega x R

!     OUTPUT:
!       PO          - first element of the wind displacement matrix
!       PQ          - second element of the wind displacement matrix

!             W A R N I N G:
!             ==============

!       The output wind rotation matrix (PO,PQ) contains in fact product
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
!       Called by LARCIN

!     Author.
!     -------
!       Radmila Bubnova

!     Modifications.
!     --------------
!       Original : 31 JANUARY 1996.
!       15 MAY 1996: Radmila Bubnova: adding the 2 omega x R terms
!       R. El Khatib : 01-12-06 Cleaning sm variables
!       28 FEB 2002: K. YESSAD: cleaning + pruning + option LVERCOR=T
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    A. Bogatchev: 03-09-19 Protection against use of MASS library vector routines
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!    R. El Khatib : 04-08-04 Modified message if MASS library activated.
!     -----------------------------------------------------------------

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
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POMVRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POMVRM(KPROMA,KFLEV) 

! ----------------------------------------------------------------------

LOGICAL :: LLCOMPUTE_OMVAK_O

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZAA, ZCODLAM, ZCOPHI, ZCOSCO, ZCOSLAT, ZCOSLON,&
 & ZDGUN, ZDLUN, ZLON, ZNORDX, ZNORDY, ZPP, &
 & ZQQ, ZREGPK, ZRR, ZRR2, ZSIDLAM, ZSINLAT, &
 & ZSINLON, ZSINSI, ZXP, ZXX, ZYP, ZYY  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------

#include "abor1.intfb.h"

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARCHE',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------

!        0. Initialization.
!        ------------------
! Protection against use of MASS library vector routines
IF(N_VMASS > 0) THEN
  CALL ABOR1(' ELARCHE: ALADIN DOES NOT SUPPORT YET THE MASS LIBRARY ROUTINES')
ENDIF

ZDLUN   = REAL(NDLUNG,JPRB)
ZDGUN   = REAL(NDGUNG,JPRB)

LLCOMPUTE_OMVAK_O=((.NOT.(LVERCOR.OR.LRWSDLW)).AND.LADVF)&
 & .OR.((LVERCOR.OR.LRWSDLW).AND.(LADVF.OR.LADVFW))

! ----------------------------------------------------------------------

!        1. Calculations.
!        ----------------

IF (LMAP) THEN

  IF(REGPK > 0) THEN

!        1. Lambert/Stereo case.
!        -----------------------

    ZREGPK  = 1.0_JPRB/REGPK
    DO JLEV = 1, KFLEV
      DO JROF = KSTART, KPROF

        IF(LLCOMPUTE_OMVAK_O) THEN
          ZXX = (POMVRL(JROF,JLEV)-ZDLUN-RIPORE)*EDELX
          ZYY = (POMVRM(JROF,JLEV)-ZDGUN-RJPORE)*EDELY
        ELSE
          ZXX = (PIX(JROF,JLEV)-ZDLUN-RIPORE)*EDELX
          ZYY = (PJY(JROF,JLEV)-ZDGUN-RJPORE)*EDELY
        ENDIF
        ZRR2= ZXX**2 + ZYY**2
        ZRR = SQRT(ZRR2)
        ZAA = (ZRR2*RNOBILE)**ZREGPK

!       * calculation of geographical latitude: sinus and cosinus

        ZSINLAT = (1.0_JPRB-ZAA)/(1.0_JPRB+ZAA)*RHSUD
        ZCOSLAT = SQRT(MAX(0.0_JPRB,1.0_JPRB-ZSINLAT*ZSINLAT))

!       * calculation of geographical longitude

        ZLON    = RLON0R + (ATAN2(ZXX,-ZYY*RHSUD)+ REBETA)*ZREGPK
        ZSINLON = SIN(ZLON)
        ZCOSLON = COS(ZLON)

!       * calculation of compas

        ZNORDX  = - RHSUD*ZXX/ZRR
        ZNORDY  = - RHSUD*ZYY/ZRR

!       * calculation of the matrix (p,q) * the compas matrix

        ZCOSCO  = PGSQM2(JROF) * ZCOSLAT
        ZSINSI  = PGEMU (JROF) * ZSINLAT
        ZCODLAM = PGECLO(JROF) * ZCOSLON   +PGESLO(JROF) * ZSINLON
        ZSIDLAM = PGESLO(JROF) * ZCOSLON   -PGECLO(JROF) * ZSINLON
        ZCOPHI  = ZSINSI + ZCOSCO * ZCODLAM

        ZPP     = (ZCOSCO+(1.0_JPRB+ZSINSI)   *ZCODLAM)/(1.0_JPRB+ZCOPHI)
        ZQQ     = ((PGEMU(JROF)+ZSINLAT)*ZSIDLAM)/(1.0_JPRB+ZCOPHI)

        PO(JROF,JLEV) = ZPP * ZNORDY + ZQQ * ZNORDX
        PQ(JROF,JLEV) =-ZPP * ZNORDX + ZQQ * ZNORDY

!       * calculation of the 2 omega x R vector

        IF (LLCOMPUTE_OMVAK_O) THEN
          POMVRL(JROF,JLEV)=  2.0_JPRB*ROMEGA*RA*ZCOSLAT*ZNORDY
          POMVRM(JROF,JLEV)= -2.0_JPRB*ROMEGA*RA*ZCOSLAT*ZNORDX
        ENDIF

      ENDDO

    ENDDO

  ELSEIF(REGPK == 0) THEN

!        2. Mercator case.
!        -----------------

    DO JLEV = 1, KFLEV
      DO JROF = KSTART, KPROF

        IF(LLCOMPUTE_OMVAK_O) THEN
          ZXP = (POMVRL(JROF,JLEV)-ZDLUN)*EDELX
          ZYP = (POMVRM(JROF,JLEV)-ZDGUN)*EDELY
        ELSE
          ZXP = (PIX(JROF,JLEV)-ZDLUN)*EDELX
          ZYP = (PJY(JROF,JLEV)-ZDGUN)*EDELY
        ENDIF

        ZXX = ZXP*RECBETA - ZYP*RESBETA - RIPORE*EDELX
        ZYY = ZXP*RESBETA + ZYP*RECBETA - RJPORE*EDELY
        ZAA = EXP(-2.0_JPRB* RMERCAT*ZYY)

!       * calculation of geographical latitude: sinus and cosinus

        ZSINLAT = (1.0_JPRB-ZAA)/(1.0_JPRB+ZAA)
        ZCOSLAT = SQRT(MAX(0.0_JPRB,1.0_JPRB-ZSINLAT*ZSINLAT))

!       * calculation of geographical longitude

        ZLON    = RLON0R + ZXX * RMERCAT
        ZSINLON = SIN(ZLON)
        ZCOSLON = COS(ZLON)

!       * calculation of the matrix (p,q) * the compas matrix

        ZCOSCO  = PGSQM2(JROF) * ZCOSLAT
        ZSINSI  = PGEMU (JROF) * ZSINLAT
        ZCODLAM = PGECLO(JROF) * ZCOSLON   +PGESLO(JROF) * ZSINLON
        ZSIDLAM = PGESLO(JROF) * ZCOSLON   -PGECLO(JROF) * ZSINLON
        ZCOPHI  = ZSINSI + ZCOSCO * ZCODLAM

        ZPP     = (ZCOSCO+(1.0_JPRB+ZSINSI)   *ZCODLAM)/(1.0_JPRB+ZCOPHI)
        ZQQ     = ((PGEMU(JROF)+ZSINLAT)*ZSIDLAM)/(1.0_JPRB+ZCOPHI)

        PO(JROF,JLEV) = ZPP * RECBETA+ ZQQ * RESBETA
        PQ(JROF,JLEV) =-ZPP * RESBETA+ ZQQ * RECBETA

!       * calculation of the 2 omega x R vector

        IF (LLCOMPUTE_OMVAK_O) THEN
          POMVRL(JROF,JLEV)=  2.0_JPRB*ROMEGA*RA*ZCOSLAT
          POMVRM(JROF,JLEV)=  0.0_JPRB
        ENDIF

      ENDDO

    ENDDO

  ENDIF

ELSE

!        3. Academic case.
!        -----------------

  DO JLEV = 1, KFLEV
    DO JROF = KSTART, KPROF

      PO(JROF,JLEV) = 1.0_JPRB
      PQ(JROF,JLEV) = 0.0_JPRB

    ENDDO

  ENDDO

ENDIF

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARCHE',1,ZHOOK_HANDLE)
END SUBROUTINE ELARCHE
