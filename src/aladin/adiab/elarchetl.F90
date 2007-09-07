!option! -O nomove
!OCL NOEVAL
SUBROUTINE ELARCHETL(KPROMA,KSTART,KPROF ,KFLEV ,&
 & PGEMU ,PGSQM2,PGECLO,PGESLO,&
 & PIX   ,PJY   ,PO    ,PQ    ,&
 & POMVRL,POMVRM,&
 & PIX5  ,PJY5  ,PO5   ,PQ5   ,&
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
!       PO          - first element of the wind displacement matrix
!       PQ          - second element of the wind displacement matrix
! --------------------- trajectory variables -------------------------
!       PO5         - first element of the wind displacement matrix
!       PQ5         - second element of the wind displacement matrix
! --------------------------------------------------------------------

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
!       Called by LARCINATL

!     Author.
!     -------
!       Filip Vana

!     Modifications.
!     --------------
!       Original : 17-MAY 2006.
! ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LVERCOR
USE YOMDIM   , ONLY : NDGUNG   ,NDLUNG
USE YOMDYN   , ONLY : LADVF    ,LADVFW
USE YOMCST   , ONLY : ROMEGA   ,RA
USE YEMGEO   , ONLY : EDELX    ,EDELY    ,LMAP
USE YEMGSL   , ONLY : RIPORE   ,RJPORE   ,REGPK    ,RNOBILE  ,&
 & RLON0R   ,REBETA   ,RHSUD    ,RMERCAT  ,RESBETA  ,RECBETA  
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
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA,KFLEV) 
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
REAL(KIND=JPRB) :: ZLON5(KPROMA)
REAL(KIND=JPRB) :: ZSINLON5(KPROMA)
REAL(KIND=JPRB) :: ZCOSLON5(KPROMA)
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
 & ZDGUN, ZDLUN, ZLON, ZNORDX, ZNORDY, ZPP, &
 & ZQQ, ZREGPK, ZRR, ZRR2, ZSIDLAM, ZSINLAT, &
 & ZSINLON, ZSINSI, ZXP, ZXX, ZYP, ZYY  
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
       & PIX5,PJY5,PO5,PQ5,&
       & ZXX5, ZYY5, ZRR25, ZRR5, ZAA5, ZSINLAT5, ZCOSLAT5, ZLON5,&
       & ZSINLON5, ZCOSLON5, ZNORDX5, ZNORDY5, ZCOSCO5, ZSINSI5,&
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
        ZRR = 0.5_JPRB/ZRR5(JROF) * ZRR2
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

        ZNORDX  = ZNORDX5(JROF)/ZXX5(JROF)*ZXX -  &
          &       ZNORDX5(JROF)/ZRR5(JROF)*ZRR
        ZNORDY  = ZNORDY5(JROF)/ZYY5(JROF)*ZYY -  &
          &       ZNORDY5(JROF)/ZRR5(JROF)*ZRR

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

        PO(JROF,JLEV) = ZPP*ZNORDY5(JROF) + ZPP5(JROF)*ZNORDY &
         &            + ZQQ*ZNORDX5(JROF) + ZQQ5(JROF)*ZNORDX
        PQ(JROF,JLEV) =-ZPP*ZNORDX5(JROF) - ZPP5(JROF)*ZNORDX &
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

  ELSEIF(REGPK == 0) THEN

    !    2. Mercator case.
    !    -----------------

    DO JLEV = 1, KFLEV

      CALL ELARCHE5(KPROMA,KSTART,KPROF,KFLEV,JLEV, &
       & LLCOMPUTE_OMVAK_O,PGEMU,PGSQM2,PGECLO,PGESLO,&
       & PIX5,PJY5,PO5,PQ5,&
       & ZXX5, ZYY5, ZRR25, ZRR5, ZAA5, ZSINLAT5, ZCOSLAT5, ZLON5,&
       & ZSINLON5, ZCOSLON5, ZNORDX5, ZNORDY5, ZCOSCO5, ZSINSI5,&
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

        ZXX = ZXP*RECBETA - ZYP*RESBETA
        ZYY = ZXP*RESBETA + ZYP*RECBETA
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

        PO(JROF,JLEV) = ZPP * RECBETA+ ZQQ * RESBETA
        PQ(JROF,JLEV) =-ZPP * RESBETA+ ZQQ * RECBETA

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

      PO5(JROF,JLEV) = 1.0_JPRB
      PO(JROF,JLEV) = 0.0_JPRB
      PQ5(JROF,JLEV) = 0.0_JPRB
      PQ(JROF,JLEV) = 0.0_JPRB

    ENDDO
  ENDDO

ENDIF

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARCHETL',1,ZHOOK_HANDLE)
END SUBROUTINE ELARCHETL
