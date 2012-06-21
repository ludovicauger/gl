!option! -O nomove
!OCL NOEVAL
SUBROUTINE ELARCHE5(KPROMA,KSTART,KPROF ,KFLEV ,KLEV, &
 & LDCOMPUTE_OMVAK_O, &
 & PGEMU ,PGSQM2,PGECLO,PGESLO,&
 & PIX5  ,PJY5  ,PO5   ,PQ5   ,&
 & PXX5, PYY5, PRR25, PRR5, PAA5, PSINLAT5, PCOSLAT5, PLON5,&
 & PSINLON5, PCOSLON5, PNORDX5, PNORDY5, PCOSCO5, PSINSI5,&
 & PCODLAM5, PSIDLAM5, PCOPHI5, PPP5, PQQ5,&
 & POMVRL5,POMVRM5 )  

!**** *ELARCHE5 -  semi-Lagrangian scheme:
!                  research of (lat,lon) coordinates of the
!                  origin point
!                  Version of ELARCHE for trajectory computation.

!     Purpose.
!     --------
!        Computes the (lat,lon) geographical coordinates of the
!        origin point and then it computes the displacement
!        matrix type "Rochas" (elements p, q, see the general doc
!        on S-L scheme). Optionally it calculates the vectorial
!        product 2 omega x R (Coriolis contribution) at the
!        origin point exactly.

!     The differences with ELARCHE are following:
!     - treatment of one level (KLEV)
!     - some local variables in ELARCHE become output dummy
!       arguments in ELARCHE5:
!       PXX5, PYY5, PRR25, PRR5, PAA5, PSINLAT5, PCOSLAT5, PLON5,
!       PSINLON5, PCOSLON5, PNORDX5, PNORDY5, PCOSCO5, PSINSI5,
!       PCODLAM5, PSIDLAM5, PCOPHI5, PPP5, PQQ5, 
!

!**   Interface.
!     ----------

!    *CALL* *ELARCHE5(...)

!     Explicit arguments:
!     -------------------

!     INPUT:
!       KPROMA      - horizontal dimension
!       KSTART      - start of work
!       KPROF       - depth of work
!       KFLEV       - vertical dimension
!       KLEV        - current level 
!       LDCOMPUTE_OMVAK_O  - to compute the 2 omega x R vector
!       PGEMU       - sinus   of the grid-point geographical latitude
!       PGSQM2      - cosinus of the grid-point geographical latitude
!       PGECLO      - cosinus of the grid-point geographical longitude
!       PGESLO      - sinus   of the grid-point geographical longitude
!       PIX5        - x-coordinate of the origin point in the
!                     fractional system (not in metres!)
!       PJY5        - y-coordinate of the origin point in the
!                     fractional system (not in metres!)

!     INPUT/OUTPUT:
!       POMVRL5     - input : x-coordinate of the "true" origin point
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF option
!                   - output: x-component of the 2 omega x R
!       POMVRM5     - input : y-coordinate of the "true" origin point
!                     in the fractional system (even out of the C+I zone),
!                     used for the LADVF option
!                   - output: y-component of the 2 omega x R

!     OUTPUT:
!       PO5         - first element of the wind displacement matrix
!       PQ5         - second element of the wind displacement matrix
!       PXX5, PYY5, PRR25, PRR5, PAA5, PSINLAT5, PCOSLAT5, PLON5,
!       PSINLON5, PCOSLON5, PNORDX5, PNORDY5, PCOSCO5, PSINSI5,
!       PCODLAM5, PSIDLAM5, PCOPHI5, PPP5, PQQ5
!                   - stored trajectories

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
!       Called by ELARCHETL and ELARCHEAD

!     Author.
!     -------
!       Filip Vana, folowing ELARCHE

!     Modifications.
!     --------------
!       Original : MAY 2006.
! ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGUNG   ,NDLUNG
USE YOMCST   , ONLY : ROMEGA   ,RA
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YEMGSL   , ONLY : RIPORE   ,RJPORE   ,REGPK    ,RNOBILE  ,&
 & RLON0R   ,REBETA   ,RHSUD    ,RMERCAT  ,RESBETA  ,RECBETA  

! ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDCOMPUTE_OMVAK_O
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIX5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PJY5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXX5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PYY5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRR25(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRR5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAA5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINLAT5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSLAT5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINLON5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSLON5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNORDX5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNORDY5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSCO5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINSI5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCODLAM5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSIDLAM5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOPHI5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PPP5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQQ5(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POMVRL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POMVRM5(KPROMA,KFLEV) 

! ----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF

REAL(KIND=JPRB) :: ZDGUN, ZDLUN, ZREGPK, ZXP5, ZYP5
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARCHE5',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------

!        0. Initialization.
!        ------------------

ZDLUN   = REAL(NDLUNG,JPRB)
ZDGUN   = REAL(NDGUNG,JPRB)

! ----------------------------------------------------------------------

!        1. Calculations.
!        ----------------

IF(REGPK > 0) THEN

  !      1. Lambert/Stereo case.
  !      -----------------------

  ZREGPK  = 1.0_JPRB/REGPK

  DO JROF = KSTART, KPROF

    IF(LDCOMPUTE_OMVAK_O) THEN
      PXX5(JROF) = (POMVRL5(JROF,KLEV)-ZDLUN-RIPORE)*EDELX
      PYY5(JROF) = (POMVRM5(JROF,KLEV)-ZDGUN-RJPORE)*EDELY
    ELSE
      PXX5(JROF) = (PIX5(JROF,KLEV)-ZDLUN-RIPORE)*EDELX
      PYY5(JROF) = (PJY5(JROF,KLEV)-ZDGUN-RJPORE)*EDELY
    ENDIF
    PRR25(JROF)= PXX5(JROF)**2 + PYY5(JROF)**2
    PRR5(JROF) = SQRT(PRR25(JROF))
    PAA5(JROF) = (PRR25(JROF)*RNOBILE)**ZREGPK

    !   * calculation of geographical latitude: sinus and cosinus

    PSINLAT5(JROF) = (1.0_JPRB-PAA5(JROF))/(1.0_JPRB+PAA5(JROF))*RHSUD
    PCOSLAT5(JROF) = SQRT(MAX(0.0_JPRB,1.0_JPRB-PSINLAT5(JROF) &
     & *PSINLAT5(JROF)))

    !   * calculation of geographical longitude

    PLON5(JROF)    = RLON0R + (ATAN2(PXX5(JROF), &
     & -PYY5(JROF)*RHSUD)+ REBETA)*ZREGPK
    PSINLON5(JROF) = SIN(PLON5(JROF))
    PCOSLON5(JROF) = COS(PLON5(JROF))

    !   * calculation of compas

    PNORDX5(JROF)  = - RHSUD*PXX5(JROF)/PRR5(JROF)
    PNORDY5(JROF)  = - RHSUD*PYY5(JROF)/PRR5(JROF)

    !   * calculation of the matrix (p,q) * the compas matrix

    PCOSCO5(JROF)  = PGSQM2(JROF) * PCOSLAT5(JROF)
    PSINSI5(JROF)  = PGEMU (JROF) * PSINLAT5(JROF)
    PCODLAM5(JROF) = PGECLO(JROF) * PCOSLON5(JROF) &
     &    +PGESLO(JROF) * PSINLON5(JROF)
    PSIDLAM5(JROF) = PGESLO(JROF) * PCOSLON5(JROF) &
     &    -PGECLO(JROF) * PSINLON5(JROF)
    PCOPHI5(JROF)  = PSINSI5(JROF) + PCOSCO5(JROF) * PCODLAM5(JROF)

    PPP5(JROF)     = (PCOSCO5(JROF)+(1.0_JPRB+PSINSI5(JROF)) &
     &    *PCODLAM5(JROF))/(1.0_JPRB+PCOPHI5(JROF))
    PQQ5(JROF)     = ((PGEMU(JROF)+PSINLAT5(JROF))*PSIDLAM5(JROF)) &
     &   /(1.0_JPRB+PCOPHI5(JROF))

    PO5(JROF,KLEV) = PPP5(JROF) * PNORDY5(JROF) + PQQ5(JROF) * PNORDX5(JROF)
    PQ5(JROF,KLEV) =-PPP5(JROF) * PNORDX5(JROF) + PQQ5(JROF) * PNORDY5(JROF)

    !   * calculation of the 2 omega x R vector

    IF (LDCOMPUTE_OMVAK_O) THEN
      POMVRL5(JROF,KLEV)=  2.0_JPRB*ROMEGA*RA*PCOSLAT5(JROF)*PNORDY5(JROF)
      POMVRM5(JROF,KLEV)= -2.0_JPRB*ROMEGA*RA*PCOSLAT5(JROF)*PNORDX5(JROF)
    ENDIF

  ENDDO

ELSEIF(REGPK == 0) THEN

  !      2. Mercator case.
  !      -----------------

  DO JROF = KSTART, KPROF

    IF(LDCOMPUTE_OMVAK_O) THEN
      ZXP5 = (POMVRL5(JROF,KLEV)-ZDLUN)*EDELX
      ZYP5 = (POMVRM5(JROF,KLEV)-ZDGUN)*EDELY
    ELSE
      ZXP5 = (PIX5(JROF,KLEV)-ZDLUN)*EDELX
      ZYP5 = (PJY5(JROF,KLEV)-ZDGUN)*EDELY
    ENDIF

    PXX5(JROF) = ZXP5*RECBETA - ZYP5*RESBETA - RIPORE*EDELX
    PYY5(JROF) = ZXP5*RESBETA + ZYP5*RECBETA - RJPORE*EDELY
    PAA5(JROF) = EXP(-2.0_JPRB* RMERCAT*PYY5(JROF))

    !   * calculation of geographical latitude: sinus and cosinus

    PSINLAT5(JROF) = (1.0_JPRB-PAA5(JROF))/(1.0_JPRB+PAA5(JROF))
    PCOSLAT5(JROF) = SQRT(MAX(0.0_JPRB,1.0_JPRB-PSINLAT5(JROF)* &
     & PSINLAT5(JROF)))

    !   * calculation of geographical longitude

    PLON5(JROF)    = RLON0R + PXX5(JROF) * RMERCAT
    PSINLON5(JROF) = SIN(PLON5(JROF))
    PCOSLON5(JROF) = COS(PLON5(JROF))

    !   * calculation of the matrix (p,q) * the compas matrix

    PCOSCO5(JROF)  = PGSQM2(JROF) * PCOSLAT5(JROF)
    PSINSI5(JROF)  = PGEMU (JROF) * PSINLAT5(JROF)
    PCODLAM5(JROF) = PGECLO(JROF) * PCOSLON5(JROF)  &
     & +PGESLO(JROF) * PSINLON5(JROF)
    PSIDLAM5(JROF) = PGESLO(JROF) * PCOSLON5(JROF)  &
     & -PGECLO(JROF) * PSINLON5(JROF)
    PCOPHI5(JROF)  = PSINSI5(JROF) + PCOSCO5(JROF) * PCODLAM5(JROF)

    PPP5(JROF)     = (PCOSCO5(JROF)+(1.0_JPRB+PSINSI5(JROF)) &
     &  *PCODLAM5(JROF))/(1.0_JPRB+PCOPHI5(JROF))
    PQQ5(JROF)     = ((PGEMU(JROF)+PSINLAT5(JROF))*PSIDLAM5(JROF)) &
     &  /(1.0_JPRB+PCOPHI5(JROF))

    PO5(JROF,KLEV) = PPP5(JROF) * RECBETA+ PQQ5(JROF) * RESBETA
    PQ5(JROF,KLEV) =-PPP5(JROF) * RESBETA+ PQQ5(JROF) * RECBETA

    !  * calculation of the 2 omega x R vector

    IF (LDCOMPUTE_OMVAK_O) THEN
      POMVRL5(JROF,KLEV)=  2.0_JPRB*ROMEGA*RA*PCOSLAT5(JROF)
      POMVRM5(JROF,KLEV)=  0.0_JPRB
    ENDIF

  ENDDO

ENDIF

! ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELARCHE5',1,ZHOOK_HANDLE)
END SUBROUTINE ELARCHE5
