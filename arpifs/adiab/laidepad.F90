SUBROUTINE LAIDEPAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,&
 & KFLDX,KSTABUF,KVSEPC,KVSEPL,&
 & KVLAG,KWLAG,KTLAG,LDPLANE,&
 & LD2TLFF1,&
 & KFLDSLB1,PSLBUF1,&
 & PURL,PVRL,&
 & PURL5,PVRL5,&
 & PVETAF,PVETAH,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PDLO,PDLAT,PCLA,PDVER,PVINTW,&
 & PLON,PLAT,&
 & PO,PQ,&
 & PDP9,PU9,PV9,PT9,PGFL9,&
 & PC9,&
 & PLON5,PLAT5,&
 & PO5,PQ5,&
 & PDP95,PU95,PV95,PT95,PGFL95,&
 & KLOCK,CDLOCK)  

#ifdef DOC
!**** *LAIDEPAD- semi-LAgrangian scheme:   (adjoint version)
!                INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.

!**   Interface.
!     ----------
!        *CALL* *LAIDEPAD(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1 array.
!          KPROMA  - horizontal dimension of point handled by this call.
!          KSTGLO  - global offset into nproma buffer.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KVSEPC  - vertical separation for use in LARCINAD (cubic interp.)
!          KVSEPL  - vertical separation for use in LARCINAD (linear interp.)
!          KVLAG   - switch for discretization of continuity equation.
!          KWLAG   - switch for discretization of momentum equation.
!          KTLAG   - switch for discretization of temperature equation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          KFLDSLB1- second dimension of PSLBUF1
! ------------------------- trajectory variables -----------------------
!          PURL5   - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL5   - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
! ----------------------------------------------------------------------
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          KRLEVX  - Dimension of KVAUTF
!          PVRLEVX - REAL(KRLEVX).
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sinus of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosinus of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sinus of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sinus of the grid-point geographical latitude.
!          PGSQM2  - cosinus of the grid-point geographical latitude.
!          PGECLO  - cosinus of the grid-point geographical longitude.
!          PGESLO  - sinus of the grid-point geographical longitude.
!          PDP9    - Interpolated 2D quantity at the origin point
!                    for the continuity equation.
!          PU9     - Interpolated quantity at the origin point for the
!                    U-component of the wind equation.
!          PV9     - Interpolated quantity at the origin point for the
!                    V-component of the wind equation.
!          PT9     - Interpolated quantity at the origin point for the
!                    temperature equation.
!          PGFL9   - Interpolated quantity at the origin point for GFL
!          PC9     - Interpolated 3D quantity at the origin point
!                    for the continuity equation.

!        INPUT AND OUTPUT:
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sinus of the interpolation point geographical latitude.
!          PCOPHI  - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
! ------------------------- trajectory variables -----------------------
!          PCOSCO5 - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO5 - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA5 - sinus of the interpolation point geographical latitude.
!          PCOPHI5 - cosinus of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV5   - vertical coordinate of the interpolation point.
! ----------------------------------------------------------------------
!          PSLBUF1 - semi-Lagrangian buffers for interpolation
!          PURL    - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL    - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PO      - first element of the wind displacement matrix.
!          PQ      - second element of the wind displacement matrix.
! ------------------------- trajectory variables -----------------------
!          PLON5   - computational sphere longitude of interpolation point.
!          PLAT5   - computational sphere latitude of interpolation point.
!          PO5     - first element of the wind displacement matrix.
!          PQ5     - second element of the wind displacement matrix.
!          PDP95   - Interpolated 2D quantity at the origin point
!                    for the continuity equation.
!          PU95    - Interpolated quantity at the origin point for the
!                    U-component of the wind equation.
!          PV95    - Interpolated quantity at the origin point for the
!                    V-component of the wind equation.
!          PT95    - Interpolated quantity at the origin point for the
!                    temperature equation.
!          PGFL95  - Interpolated quantity at the origin point -GFL
! ----------------------------------------------------------------------

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCINAD.
!        Is called by LAPINEAD (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)
!        (LAINORAD renamed LAIDEPAD 05/02/02)

!     Modifications.
!     --------------
!      Original : 99/10/08 
!      Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                         when NVLAG=3.
!      Modified 00-02-09 by C. Temperton: better vectorization in LARCINAD
!      Modified 00-06-12 by C. Temperton: Bugfixes related to vertical
!                                         bounding of departure point.
!      Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!      Modified 03-04-14 by D. Salmond FIX for event logic
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 05-01-11 by C. Temperton: streamlining.
!      Modified 05-02-02 by C. Temperton: transfer computations from
!                               end of LAIDEPAD to start of LARMESAD.
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLBUF1(KASLB1,KFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,2:4) 

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDP9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PU9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PV9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL9(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PC9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PU95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PV95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFL95(KPROMA,KFLEV,YGFL%NUMFLDS) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOCK(7) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IXLAG(6)

INTEGER(KIND=JPIM) :: IDIM, IROT
INTEGER(KIND=JPIM) :: IL0(1,1,0:3)

REAL(KIND=JPRB) :: ZUF0(1), ZVF0(1), ZWF0(1), ZWRL0(1), &
 &  ZWRL05(1)  
REAL(KIND=JPRB) :: ZDLO5(1,1,0:3),ZDLAT5(1,1),ZDVER5(1,1)

LOGICAL :: LLOCK_UP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinaad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDEPAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAIDEPAD') CALL ABOR1('LAIDEPAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       0.    PRELIMINARIES.
!              --------------

IWISA=3

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(4)=KWLAG

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

! Compute number of updates for LARCINAD:

IDIM=1

LLOCK_UP=.FALSE.

IWISA=3

CALL LARCINAAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,KFLDX,&
 & KSTABUF,IWISA,IROT,&
 & KVSEPC,KVSEPL,LDPLANE,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & IL0,ZDLO5,ZDLAT5,ZDVER5,&
 & PDLO,PDLAT,PCLA,PDVER,PVINTW,&
 & PVETAF,PVETAH,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
 & IDIM,KFLDSLB1,PSLBUF1,&
 & PURL,PVRL,ZWRL0,&
 & PURL5,PVRL5,ZWRL05,&
! --- OUTPUT ------------------------------------------------------------
 & PLON,PLAT,PO,PQ,&
 & ZUF0,ZVF0,ZWF0,&
 & PLON5,PLAT5,PO5,PQ5,&
 & KLOCK,LLOCK_UP,'LARCINAAD')  

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------
!              (transferred to LARMESAD)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDEPAD',1,ZHOOK_HANDLE)

END SUBROUTINE LAIDEPAD

