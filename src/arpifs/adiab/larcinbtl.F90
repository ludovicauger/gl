SUBROUTINE LARCINBTL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KWISA,KXLAG,KROT,LDPLANE,LD2TLFF1,&
 & PURL0,PVRL0,PX,&
 & PUSL,PVSL,PUSL2,PVSL2,PTSL,PTSL2,PGFLSL,PCSL,&
 & PURL05,PVRL05,PX5,&
 & PUSL5,PVSL5,PUSL25,PVSL25,PTSL5,PTSL25,PGFLSL5,PCSL5,&
 & PLON,PLAT,PO,PQ,&
 & PDP,&
 & PUF,PVF,PTF,PGFLF,PCF,PUFZ,PVFZ,&
 & PLON5,PLAT5,PO5,PQ5,&
 & PUF5,PVF5,PUFZ5,PVFZ5,&
 & KL0,KLH0,&
 & PDLO,PCLO,PCLOSLD,PDLAT,PCLA,PCLASLD,PDVER,PVINTW,PVINTWSLD,&
 & PDLO5,PCLO5,PCLOSLD5,PDLAT5,PCLA5,PCLASLD5,PDVER5,PVINTW5,PVINTWSLD5,&
 & CDLOCK)  

!**** *LARCINBTL - semi-LAgrangian scheme:(Interpolation)
!                                            (tangent-linear version)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LARCINBTL(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KWISA   - (obsolete variable)
!          KXLAG   - array containing switches concerning discretisations
!                    of equations (NVLAG,NTLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
! ----------------------------------------------------------------------------
!          PURL0   - U-component of the wind.
!          PVRL0   - V-component of the wind.
!          PX      - 2D quantity to interpolate at O in continuity eqn.
!          PUSL    - Quantity to interpolate at O in U-wind eqn.
!          PVSL    - Quantity to interpolate at O in V-wind eqn.
!          PUSL2   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-wind equation.
!          PVSL2   - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PTSL    - Quantity to interpolate at O in temperature eqn.
!          PTSL2   - Second quantity to interpolate at O
!                    (if NTLAG=3) in the temperature equation.
!          PGFLSL  - Quantity to interpolate at O 
!          PCSL    - 3D quantity to interpolate at O in continuity eqn.
! ---------------------------- trajectory variables --------------------------
!          PURL05  - U-component of the wind.
!          PVRL05  - V-component of the wind.
!          PX5     - 2D quantity to interpolate at O in continuity eqn.
!          PUSL5   - Quantity to interpolate at O in U-wind eqn.
!          PVSL5   - Quantity to interpolate at O in V-wind eqn.
!          PUSL25  - Second quantity to interpolate at O
!                    (if NWLAG=3) in the U-wind equation.
!          PVSL25  - Second quantity to interpolate at O
!                    (if NWLAG=3) in the V-wind equation.
!          PTSL5   - Quantity to interpolate at O in temperature eqn.
!          PTSL25  - Second quantity to interpolate at O
!                    (if NTLAG=3) in the temperature equation.
!          PGFLSL5 - Quantity to interpolate at O 
!          PCSL5   - 3D quantity to interpolate at O in continuity eqn.
! ----------------------------------------------------------------------------

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
!          PDP     - Interpolated 2D term at O for continuity equation.
!          PUF     - Interpolated quantity at O in the U-wind eqn.
!          PVF     - Interpolated quantity at O in the V-wind eqn.
!          PTF     - Interpolated quantity at O in the temperature eqn.
!          PGFLF   - Interpolated quantity at O 
!          PCF     - Interpolated 3D quantity at O in the cont. eqn.
!          PUFZ and PVFZ for SL2TL scheme:
!          PUFZ    - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ    - Interpolated V-wind at O for L2TLFF=.T. option.
! ---------------------------- trajectory variables --------------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PUF5    - Interpolated quantity at O in the U-wind eqn.
!          PVF5    - Interpolated quantity at O in the V-wind eqn.
!          PUFZ5 and PVFZ5 for SL2TL scheme:
!          PUFZ5   - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ5   - Interpolated V-wind at O for L2TLFF=.T. option.
! ----------------------------------------------------------------------------

!        ADDITIONAL INPUT:
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PCLO    - weights for horizontal cubic interpolations in
!                    longitude (latitude rows 1, 2)
!          PCLOSLD - weights for horizontal cubic interpolations in
!                    longitude, SLHD case (latitude rows 1, 2)
!          PDLAT   - distance for horizontal linear interpolations
!                    in latitude
!          PCLA    - weights for horizontal cubic interpolations
!                    in latitude
!          PCLASLD - weights for horizontal cubic interpolations
!                    in latitude, SLHD case
!          PDVER   - distance for vertical linear interpolation
!          PVINTW  - vertical cubic interpolation weights
!          PVINTWSLD-vertical cubic interpolation weights, SLHD case
! ---------------------------- trajectory variables --------------------------
!          PDLO5   - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PCLO5   - weights for horizontal cubic interpolations in
!                    longitude (latitude rows 1, 2)
!          PCLOSLD5- weights for horizontal cubic interpolations in
!                    longitude, SLHD case (latitude rows 1, 2)
!          PDLAT5  - distance for horizontal linear interpolations
!                    in latitude
!          PCLA5   - weights for horizontal cubic interpolations
!                    in latitude
!          PCLASLD5- weights for horizontal cubic interpolations
!                    in latitude, SLHD case
!          PDVER5  - distance for vertical linear interpolation
!          PVINTW5 - vertical cubic interpolation weights
!          PVINTWSLD5-vertical cubic interpolation weights, SLHD case
! ----------------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAINORTL.
!        Calls LAITRE_GMV_TL, LAITLITL,
!              LAIDDITL

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original: 99/07/12
!        Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                           when NVLAG=3.
!        Modified 00-03-01 by C. Temperton: precompute functions for    
!                                           cubic interpolation.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        D.Salmond     22-Dec-2003 Karim's Larcin cleaning
!        Modified 05-01-19 by C. Temperton: cleaning.
!        Modified 19-Mar-2007 K. Yessad: reorder according to LARCINB.
!        E.Holm      07/06/27: Option to advect without wind increments (LADV5)
!        F.Vana   30-Jun-2008: Weights driven interpolation
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL  ,ONLY : YGFL     ,YGFLC
USE YOMDYNA   ,ONLY : LSLHD_W  ,LSLHD_T

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM)               :: KDLUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDLUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KWISA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KXLAG(6) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSL(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL25(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSL5(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLF(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ5(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO(KPROMA,KFLEV,3,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLOSLD(KPROMA,KFLEV,3,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLASLD(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWSLD(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO5(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLO5(KPROMA,KFLEV,3,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLOSLD5(KPROMA,KFLEV,3,2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA5(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLASLD5(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW5(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWSLD5(KPROMA,KFLEV,3) 
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZUF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZTF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZUF5    (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF5    (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZDUM5   (KPROMA,KFLEV)

! The array ZDUM5 receives interpolated values of '5' fields
! in those cases when they are never in fact going to be used.

INTEGER(KIND=JPIM) :: ITLAG, IVLAG, IWLAG, JLEV, JROF,JGFL

LOGICAL         :: LLADV5, LLSLHD_P, LLSLHD_GFL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laidditl.intfb.h"
#include "laitlitl.intfb.h"
#include "laitre_gmv_tl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINBTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINBTL') CALL ABOR1('LARCINBTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

! * I[X]LAG:
IVLAG=KXLAG(1)
ITLAG=KXLAG(2)
IWLAG=KXLAG(4)

!     ------------------------------------------------------------------

!*       2.    ORIGIN POINT INTERPOLATIONS FOR GMV VARIABLES.
!              ----------------------------------------------

! * U-Momentum equation:

! --- part of the RHS requiring a "high order" interpolation:
LLADV5=.FALSE.
CALL LAITRE_GMV_TL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
 & LSLHD_W,LLADV5, &
 & KL0(1,1,0),PDLO,PCLO,PCLOSLD, &
 & PDLAT,PCLA,PCLASLD,PVINTW,PVINTWSLD, &
 & PDLO5,PCLO5,PCLOSLD5, &
 & PDLAT5,PCLA5,PCLASLD5,PVINTW5,PVINTWSLD5, &
 & PUSL,PUSL5,PUF,PUF5)  

IF(IWLAG == 3) THEN
  ! --- save U in some cases:
  IF (LD2TLFF1) THEN
    ! Interpolate U at the origin point and use PUFZ
    ! to store the interpolated quantities.
    LLADV5=.FALSE.
    CALL LAITRE_GMV_TL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
     & LSLHD_W,LLADV5, &
     & KL0(1,1,0),PDLO,PCLO,PCLOSLD, &
     & PDLAT,PCLA,PCLASLD,PVINTW,PVINTWSLD, &
     & PDLO5,PCLO5,PCLOSLD5, &
     & PDLAT5,PCLA5,PCLASLD5,PVINTW5,PVINTWSLD5, &
     & PURL0,PURL05,PUFZ,PUFZ5)  
  ELSE
    ! Save PUF in case of refined treatment of
    ! Coriolis term and lagged physics in 2TL scheme:
    PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
    PUFZ5(KSTART:KPROF,1:KFLEV)=PUF5(KSTART:KPROF,1:KFLEV)
  ENDIF

  ! --- part of the RHS requiring a trilinear interpolation:
  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
   & PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & PUSL2,PUSL25,ZUF,ZUF5)  
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
      PUF5(JROF,JLEV)=PUF5(JROF,JLEV) +ZUF5(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * V-Momentum equation:

! --- part of the RHS requiring a "high order" interpolation:
LLADV5=.FALSE.
CALL LAITRE_GMV_TL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
 & LSLHD_W,LLADV5, &
 & KL0(1,1,0),PDLO,PCLO,PCLOSLD, &
 & PDLAT,PCLA,PCLASLD,PVINTW,PVINTWSLD, &
 & PDLO5,PCLO5,PCLOSLD5, &
 & PDLAT5,PCLA5,PCLASLD5,PVINTW5,PVINTWSLD5, &
 & PVSL,PVSL5,PVF,PVF5)  

IF(IWLAG == 3) THEN
  ! --- save V in some cases:
  IF (LD2TLFF1) THEN
    ! Interpolate V at the origin point and use PVFZ
    ! to store the interpolated quantities.
    LLADV5=.FALSE.
    CALL LAITRE_GMV_TL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
     & LSLHD_W,LLADV5, &
     & KL0(1,1,0),PDLO,PCLO,PCLOSLD, &
     & PDLAT,PCLA,PCLASLD,PVINTW,PVINTWSLD, &
     & PDLO5,PCLO5,PCLOSLD5, &
     & PDLAT5,PCLA5,PCLASLD5,PVINTW5,PVINTWSLD5, &
     & PVRL0,PVRL05,PVFZ,PVFZ5)  
  ELSE
    ! Save PVF in case of refined treatment of
    ! Coriolis term and lagged physics in 2TL scheme:
    PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
    PVFZ5(KSTART:KPROF,1:KFLEV)=PVF5(KSTART:KPROF,1:KFLEV)
  ENDIF

  ! --- part of the RHS requiring a trilinear interpolation:
  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
   & PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & PVSL2,PVSL25,ZVF,ZVF5)  
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
      PVF5(JROF,JLEV)=PVF5(JROF,JLEV) +ZVF5(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * Temperature equation:

! --- part of the RHS requiring a "high order" interpolation:
LLADV5=.FALSE.
CALL LAITRE_GMV_TL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
 & LSLHD_T,LLADV5, &
 & KL0(1,1,0),PDLO,PCLO,PCLOSLD, &
 & PDLAT,PCLA,PCLASLD,PVINTW,PVINTWSLD, &
 & PDLO5,PCLO5,PCLOSLD5, &
 & PDLAT5,PCLA5,PCLASLD5,PVINTW5,PVINTWSLD5, &
 & PTSL,PTSL5,PTF,ZDUM5)  

IF(ITLAG == 3) THEN
  ! --- part of the RHS requiring a trilinear interpolation:
  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
   & PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & PTSL2,PTSL25,ZTF,ZDUM5)  
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PTF(JROF,JLEV)=PTF(JROF,JLEV) + ZTF(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       3.    ORIGIN POINT INTERPOLATIONS FOR GFL VARIABLES.
!              ----------------------------------------------

! * The interpolations are tri-dimensional ones.

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) THEN
    ! --- part of the RHS requiring a "high order" interpolation:
    !     (LAITRE_GFL_TL = LAITRE_GMV_TL for the time being)
    LLADV5=YGFLC(JGFL)%LADV5
    LLSLHD_GFL=( YGFLC(JGFL)%CSLINT == 'LAITRI(SLD) ' )
    CALL LAITRE_GMV_TL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
     & LLSLHD_GFL,LLADV5, &
     & KL0(1,1,0),PDLO,PCLO,PCLOSLD, &
     & PDLAT,PCLA,PCLASLD,PVINTW,PVINTWSLD, &
     & PDLO5,PCLO5,PCLOSLD5, &
     & PDLAT5,PCLA5,PCLASLD5,PVINTW5,PVINTWSLD5, &
     & PGFLSL(1,KFLDN,YGFLC(JGFL)%MP_SL1),PGFLSL5(1,KFLDN,YGFLC(JGFL)%MP_SL1),&
     & PGFLF(1,1,JGFL),ZDUM5)  
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       4.    ORIGIN POINT INTERPOLATIONS FOR GMVS VARIABLES.
!              -----------------------------------------------

! The interpolations are tri-dimensional and 2D ones.

! * Continuity equation:

! --- 3D part of the RHS requiring a "high order" interpolation:
IF(IVLAG == 2) THEN
  LLADV5=.FALSE.
  LLSLHD_P=.FALSE.
  CALL LAITRE_GMV_TL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX, &
   & LLSLHD_P,LLADV5, &
   & KL0(1,1,0),PDLO,PCLO,PCLOSLD, &
   & PDLAT,PCLA,PCLASLD,PVINTW,PVINTWSLD, &
   & PDLO5,PCLO5,PCLOSLD5, &
   & PDLAT5,PCLA5,PCLASLD5,PVINTW5,PVINTWSLD5, &
   & PCSL,PCSL5,PCF,ZDUM5)  
ENDIF

! --- 3D part of the RHS requiring a trilinear interpolation:
IF(IVLAG == 3) THEN
  CALL LAITLITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
   & PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PDLAT5,PDLO5(1,1,1),PDVER5,&
   & PCSL,PCSL5,PCF,ZDUM5)  
ENDIF

! --- 2D part of the RHS requiring a "high order" interpolation:
CALL LAIDDITL(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & PCLA,PDLO,PCLO,PCLA5,PDLO5,PCLO5,KLH0(1,1,0),&
 & PX,PX5,PDP,ZDUM5)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINBTL',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINBTL

