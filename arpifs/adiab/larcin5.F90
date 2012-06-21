SUBROUTINE LARCIN5(&
 ! --- INPUT ---------------------------------------------------
 & CDCONF,&
 & KASLB1,KPROMA,KPROMVC,&
 & KSTART,KPROF,KFLEV,KFLDN,KFLDX,&
 & KHVI,&
 & LDFINDVSEP,&
 & LDVERCOR,LDADVFW,&
 & KWISA,KXLAG,KROT,LDPLANE,LDNHDYN,&
 & LDQMW,LDQMHW,LDQMT,LDQMHT,LDQMP,LDQMHP,&
 & LDQMVD,LDQMHVD,LDQMPD,LDQMHPD,&
 & LDSLPHY,LD2TLFF1,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
 & PLOCEN,PMUCEN,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,&
 & KL0,KLH0,PDLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,PVINTWS,&
 & PVDERW,PHVW,&
 & PURL0,PVRL0,PX,&
 & PUSL,PVSL,PUSL2,PVSL2,PTSL,PTSL2,&
 & PGFLSL,PGFLSPSL,PCSL,&
 & PSVDSL,PSVDSL2,PSVDAUXSL,PSPDSL,PSPDSL2,PYSL,&
 & PVCRSSASL,&
 & PUSLP,PVSLP,PTSLP,PGFLSLP,&
 & PDBBC,PDPHI,PGWS,&
 & POSC,&
 ! --- OUTPUT --------------------------------------------------
 & KVSEPC,KVSEPL,&
 & PLON,PLAT,PO,PQ,&
 & PDP,&
 & PUF,PVF,PTF,&
 & PGFLF,PCF,PSVDF,PSVDAUXF,PSPDF,PYF,&
 & PVCRSSAF,&
 & PUFZ,PVFZ,&
 & PUPF,PVPF,PTPF,PGFLPF,&
 & PDBBCF,PDPHIF,PGWSF,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

#ifdef DOC
!**** *LARCIN5    -  semi-LAgrangian scheme:(Interpolation)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LARCIN5(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF      - configuration of work (will be needed for impl. physics)
!          KASLB1      - horizontal dimension of SLBUF1.
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KSTART      - first element of arrays where
!                        computations are performed.
!          KPROF       - depth of work.
!          KFLEV       - vertical dimension.
!          KFLDN       - number of the first field.
!          KFLDX       - number of the last field.
!          KHVI        - 1/0: Cubic Hermite vert. interp. are needed/not needed.
!          LDFINDVSEP  - compute KVSEPC, KVSEPL if .TRUE.
!          LDVERCOR    - .T./.F.: thin layer hypothesis relaxed/applied.
!          LDADVFW     - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                        formulation for "- 2 Omega Vec W k" Coriolis term.
!          KWISA       - switch :
!                        KWISA=3: origin point interp.
!                        KWISA=4: origin point interpolations, U and V only
!                                    (used in adjoint of semi-Lagrangian scheme)
!          KXLAG       - array containing switches concerning discretisations
!                        of equations (NVLAG,NTLAG,NWLAG,NSVDLAG,NSPDLAG).
!          KROT        - KROT=1: computation of the elements po and pq
!                        of the wind displacement matrix.
!                        KROT=0: no computation.
!          LDPLANE     - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDNHDYN     - switch: .T./.F.: NH/hydrostatic dynamics.
!          LDQM[X]     - Use three-dimensional quasi-monotone interpolation
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDQMH[X]    - Use quasi-monotone interpolation in the horizontal
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDSLPHY     - split physics in semi lagrangian mode.
!          LD2TLFF1    - .T./.F.: Refined treatement of (2*Omega Vec r) at
!                        the origin point when there is t-dt (or t in SL2TL)
!                        physics / Other cases.
!          KSTTYP      - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET     - 2*c (where c is the stretching factor).
!          PC2M1       - c*c-1.
!          PC2P1       - c*c+1.
!          PI          - number PI
!          PDEPI       - 2 * PI
!          PLOCEN      - geographical longitude of the stretching pole.
!          PMUCEN      - sine of the geographical lat. of the stretching pole.
!          PCOLON      - cosine of the grid-point longitude on the
!                        computational sphere.
!          PSILON      - sine of the grid-point longitude on the
!                        computational sphere.
!          PGEMU       - sine of the grid-point geographical latitude.
!          PGSQM2      - cosine of the grid-point geographical latitude.
!          PGECLO      - cosine of the grid-point geographical longitude.
!          PGESLO      - sine of the grid-point geographical longitude.
!          PCOSCO      - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                        of the interpolation point (geographical longitude
!                        and latitude).
!                        ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO      - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                        of the interpolation point (geographical longitude
!                        and latitude).
!                        ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA      - sine of the interpolation point geographical latitude.
!          PCOPHI      - cosine of the geographical angle between the
!                        interpolation point and the grid-point.
!          KL0         - index of the four western points
!                        of the 16 points interpolation grid.
!          KLH0        - second value of index of the four western points
!                        of the 16 points interpolation grid if needed.
!          PDLO        - weights (distances) for horizontal interpolation
!                        on a same longitude.
!          PDLAT       - weight (distance) for horizontal interpolation
!                        on a same latitude.
!          PCLA        - weights (distances) for horizontal cubic interpolation
!                        on a same latitude.
!          KLEV        - lower level of the vertical interpolation
!                        grid needed for vertical interpolations.
!          PDVER       - weights (distances) for vertical linear interpolation
!                        on a same vertical.
!          PVINTW      - Vertical cubic interpolation weights.
!          PVINTWS     - Vertical spline interpolation weights.
!          PVDERW      - weights to compute vertical derivatives necessary for
!                        Hermite cubic vertical interpolation.
!          PHVW        - Hermite vertical cubic interpolation weights.
!          PURL0       - U-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PVRL0       - V-component of "(a/rs)*wind", to be interpolated at O
!                        if L2TLFF=.T. and not lagged physics.
!          PX          - 2D quantity to interpolate at O in continuity eqn.
!          PUSL        - Quantity to interpolate at O in U-wind eqn.
!          PVSL        - Quantity to interpolate at O in V-wind eqn.
!          PUSL2       - Second quantity to interpolate at O
!                        (if NWLAG=3) in the U-wind equation.
!          PVSL2       - Second quantity to interpolate at O
!                        (if NWLAG=3) in the V-wind equation.
!          PTSL        - Quantity to interpolate at O in temperature eqn.
!          PTSL2       - Second quantity to interpolate at O
!                        (if NTLAG=3) in the temperature equation.
!          PGFLSL      - Quantity to interpolate at O in 
!                         unified_treatment grid-point fields
!          PGFLSPSL    - Spline representation of above.
!          PCSL        - 3D quantity to interpolate at O in continuity eqn.
!          PSVDSL      - 3D quantity to interpolate at O in vert.div. eqn.
!          PSVDSL2     - Second quantity to interpolate at O
!                        (if NSVDLAG=3) in vert.div. equation.
!          PSVDAUXSL   - 3D quantity to interpolate at O in auxiliary
!                        vertical divergence equation (if NVDVAR==4).
!          PSPDSL      - 3D quantity to interpolate at O in pressure dep. eqn.
!          PSPDSL2     - Second quantity to interpolate at O
!                        (if NSPDLAG=3) in pressure dep. equation.
!          PYSL        - 3D quantity to interpolate at O in the Y-term.
!          PVCRSSASL   - "rs/a" to interpolate at O.
!          PUSLP       - additional quantity in U-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PVSLP       - additional quantity in V-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PTSLP       - additional quantity in T eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PGFLSLP     - additional quantity in unified_treatment g.p. fields
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PDBBC       - (dgw_s/dt)/pressure depth (3D) to interpolate at O.
!          PDPHI       - (p/mRT) (3D) to interpolate at O.
!          PGWS        - 2D quantity (gw_s) to interpolate at O(L).
!          POSC        - kappa function controlling mergence in the SLHD scheme.

!        OUTPUT:
!          KVSEPC      - vertical separation (used in SL adjoint, cubic interp.)
!          KVSEPL      - vertical separation (used in SL adjoint, linear interp)
!          PLON        - computational sphere longitude of interpolation point.
!          PLAT        - computational sphere latitude of interpolation point.
!          PO          - first element of the wind displacement matrix.
!          PQ          - second element of the wind displacement matrix.
!          PDP         - Interpolated 2D term at O for continuity equation.
!          PUF         - Interpolated quantity at O in the U-wind eqn.
!          PVF         - Interpolated quantity at O in the V-wind eqn.
!          PTF         - Interpolated quantity at O in the temperature eqn.
!          PGFLF       - Interpolated quantity at O in the 
!                          unified_treatment grid-point fields
!          PCF         - Interpolated 3D quantity at O in the cont. eqn.
!          PSVDF       - Interpolated 3D quantity at O in vert.div. eqn.
!          PSVDAUXF    - Interpolated 3D quantity at O in auxiliary
!                        vertical divergence equation (if NVDVAR=4).
!          PSPDF       - Interpolated 3D quantity at O in pressure dep. eqn.
!          PYF         - Interpolated 3D quantity at O in the Y-term.
!          PVCRSSAF    - Interpolated "rs/a" at O.
!          PUFZ and PVFZ for SL2TL scheme:
!          PUFZ        - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ        - Interpolated V-wind at O for L2TLFF=.T. option.
!          PUPF        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PVPF        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PTPF        - Interpolated quantity at O in T eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PGFLPF      - Interpolated quantity at O in 
!                        unified_treatment grid-point fields.
!          PDBBCF      - interpolated (dgw_s/dt)/(pressure depth)_L at O.
!          PDPHIF      - interpolated (p/mRT)_L at O.
!          PGWSF       - interpolated (gw_s) at O(L).

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAPINEAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        D. SALMOND, from LARCINB.

!     Modifications.
!     --------------
!        Original : DEC 2003.
!        Modifications:
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDYNA  , ONLY : LSLHD
USE YOM_YGFL , ONLY : YGFL    ,YGFLC    ,YQ       ,YO3
USE YOMDYN   , ONLY : NSITER  ,NCURRENT_ITER

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
CHARACTER(LEN=1)                 :: CDCONF ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
LOGICAL           ,INTENT(IN)    :: LDFINDVSEP 
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
LOGICAL           ,INTENT(IN)    :: LDADVFW 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWISA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KXLAG(6) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDNHDYN 
LOGICAL           ,INTENT(IN)    :: LDQMW 
LOGICAL           ,INTENT(IN)    :: LDQMHW 
LOGICAL           ,INTENT(IN)    :: LDQMT 
LOGICAL           ,INTENT(IN)    :: LDQMHT 
LOGICAL           ,INTENT(IN)    :: LDQMP 
LOGICAL           ,INTENT(IN)    :: LDQMHP 
LOGICAL           ,INTENT(IN)    :: LDQMVD 
LOGICAL           ,INTENT(IN)    :: LDQMHVD 
LOGICAL           ,INTENT(IN)    :: LDQMPD 
LOGICAL           ,INTENT(IN)    :: LDQMHPD 
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLOCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMUCEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOLON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSILON(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGSQM2(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGECLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGESLO(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCOPHI(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMA,KFLEV,2:4) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMA,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTWS(KPROMA,KFLEV,1:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVDERW(KPROMA,KFLEV,2*KHVI,2*KHVI) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHVW(KPROMA,KFLEV,4*KHVI) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KASLB1,1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSL(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSPSL(KASLB1,KFLDN:KFLDX,YGFL%NDIM_SPL) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDSL2(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PYSL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSASL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUSLP(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLP(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSLP(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLSLP(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBC(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHI(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWS(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POSC(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KVSEPL 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLF(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDAUXF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PYF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCRSSAF(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVFZ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUPF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVPF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTPF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLPF(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCF(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIF(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWSF(KPROMA) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISEP (KPROMA)
REAL(KIND=JPRB) :: ZUF     (KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZVF     (KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: ISPDLAG, &
 & ISVDLAG, ITLAG, IVLAG, IWLAG, JLEV, &
 & JROF, IMINSEP, IVSEP, JGFL  

LOGICAL :: LLDONE
LOGICAL :: LLSLHD_W                 ! for U and V
LOGICAL :: LLSLHD_T                 ! for T
LOGICAL :: LLSLHD_SPD               ! for NH pressure departure
LOGICAL :: LLSLHD_SVD               ! for NH vertical divergence
LOGICAL :: LLSLHD_GFL(YGFL%NUMFLDS) ! for GFL variables
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "laitli.intfb.h"
#include "laitri.intfb.h"
#include "larche.intfb.h"
#include "elarche.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCIN5',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCIN5') CALL ABOR1('LARCIN5: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS + ALLOCATIONS.
!              ------------------------------------------

! * I[X]LAG:
IVLAG=KXLAG(1)
ITLAG=KXLAG(2)
IWLAG=KXLAG(4)
IF(LDNHDYN) THEN
  ISVDLAG=KXLAG(5)
  ISPDLAG=KXLAG(6)
ELSE
  ISVDLAG=0
  ISPDLAG=0
ENDIF

! * SL horizontal diffusion:
IF (NSITER == 0 ) THEN
  ! * GMV variables:
  LLSLHD_W = LSLHD 
  LLSLHD_T = LSLHD 
  LLSLHD_SPD = LSLHD 
  LLSLHD_SVD = LSLHD 
  ! * GFL variables (currently SLHD can be activated only for q and O3):
  LLSLHD_GFL(1:YGFL%NUMFLDS)=.FALSE.
  DO JGFL=1,YGFL%NUMFLDS
    IF(JGFL == YQ%MP .AND. YGFLC(JGFL)%LADV) THEN
      ! * the current GFL is "q" and is advected.
      LLSLHD_GFL(JGFL) = LSLHD
    ENDIF
    IF(JGFL == YO3%MP .AND. YGFLC(JGFL)%LADV) THEN
      ! * the current GFL is "O3" and is advected.
      LLSLHD_GFL(JGFL) = LSLHD
    ENDIF
  ENDDO
ELSE

  ! - In this case the PC scheme is activated and the SLHD interpolations
  !   are activated at the last iteration of the corrector step only.

  ! * GMV variables:
  LLSLHD_W = LSLHD .AND. (NSITER == NCURRENT_ITER)
  LLSLHD_T = LSLHD .AND. (NSITER == NCURRENT_ITER)
  LLSLHD_SPD = LSLHD .AND. (NSITER == NCURRENT_ITER)
  LLSLHD_SVD = LSLHD .AND. (NSITER == NCURRENT_ITER)
  ! * GFL variables (currently SLHD can be activated only for q and O3):
  LLSLHD_GFL(1:YGFL%NUMFLDS)=.FALSE.
  DO JGFL=1,YGFL%NUMFLDS
    IF(JGFL == YQ%MP .AND. YGFLC(JGFL)%LADV) THEN
      ! * the current GFL is "q" and is advected.
      LLSLHD_GFL(JGFL) = LSLHD .AND. (NSITER == NCURRENT_ITER)
    ENDIF
    IF(JGFL == YO3%MP .AND. YGFLC(JGFL)%LADV) THEN
      ! * the current GFL is "O3" and is advected.
      LLSLHD_GFL(JGFL) = LSLHD .AND. (NSITER == NCURRENT_ITER)
    ENDIF
  ENDDO
ENDIF

! ===================================================================

IF (LDPLANE) THEN

  IF (KROT == 1) THEN
    CALL ELARCHE(KPROMA,KSTART,KPROF,KFLEV,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PO,PQ,PLON,PLAT)  
  ENDIF

ELSE

  CALL LARCHE(KPROMA,KSTART,KPROF,KFLEV,&
   & KSTTYP,PDSTRET,PC2M1,PC2P1,PI,PDEPI,&
   & PLOCEN,PMUCEN,PCOLON,PSILON,&
   & PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,&
   & KROT,PLON,PLAT,PO,PQ)  

ENDIF

! ===================================================================

! * calculation of KVSEPC and KVSEPL:
IF (LDFINDVSEP) THEN

  IVSEP=KVSEPC-1
  LLDONE=.FALSE.
  DO WHILE (.NOT.LLDONE)
    IVSEP=IVSEP+1
    DO JROF=KSTART,KPROF
      ISEP(JROF)=KLEV(JROF,IVSEP+1)-KLEV(JROF,1)
    ENDDO
    DO JLEV=2,KFLEV-IVSEP
      DO JROF=KSTART,KPROF
        ISEP(JROF)=MIN(ISEP(JROF),(KLEV(JROF,JLEV+IVSEP)-KLEV(JROF,JLEV)))
      ENDDO
    ENDDO
    IMINSEP=KFLEV
    DO JROF=KSTART,KPROF
      IMINSEP=MIN(IMINSEP,ISEP(JROF))
    ENDDO
    LLDONE = IMINSEP >= 4 .OR. IVSEP == KFLEV-1
  ENDDO
  IF (IMINSEP < 4) THEN
    CALL ABOR1('LARCIN5: UNABLE TO COMPUTE NVSEPC')
  ENDIF
  KVSEPC=MAX(KVSEPC,IVSEP)

  IVSEP=KVSEPL-1
  LLDONE=.FALSE.
  DO WHILE (.NOT.LLDONE)
    IVSEP=IVSEP+1
    DO JROF=KSTART,KPROF
      ISEP(JROF)=KLEV(JROF,IVSEP+1)-KLEV(JROF,1)
    ENDDO
    DO JLEV=2,KFLEV-IVSEP
      DO JROF=KSTART,KPROF
        ISEP(JROF)=MIN(ISEP(JROF),(KLEV(JROF,JLEV+IVSEP)-KLEV(JROF,JLEV)))
      ENDDO
    ENDDO
    IMINSEP=KFLEV
    DO JROF=KSTART,KPROF
      IMINSEP=MIN(IMINSEP,ISEP(JROF))
    ENDDO
    LLDONE = IMINSEP >= 2 .OR. IVSEP == KFLEV-1
  ENDDO
  IF (IMINSEP < 2) THEN
    CALL ABOR1('LARCIN5: UNABLE TO COMPUTE NVSEPL')
  ENDIF
  KVSEPL=MAX(KVSEPL,IVSEP)

ENDIF

!     ------------------------------------------------------------------

!*       6.    ORIGIN POINT INTERPOLATIONS FOR U AND V.
!              ----------------------------------------

!  (U and V only; used in adjoint of semi-Lagrangian. Assumes NWLAG=3,
!  simple cubic and linear interpolations)

IF (KWISA == 4) THEN

  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
   & PUSL,PUF)  
  CALL LAITRI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PCLA,PDLO,KL0(1,1,0),PDVER,PVINTW,&
   & PVSL,PVF)  
  ! * Save PUF,PVF in case of refined treatment of
  !   Coriolis term and lagged physics in 2TL scheme:
  PUFZ(KSTART:KPROF,1:KFLEV)=PUF(KSTART:KPROF,1:KFLEV)
  PVFZ(KSTART:KPROF,1:KFLEV)=PVF(KSTART:KPROF,1:KFLEV)
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PUSL2,ZUF)  
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PVSL2,ZVF)  
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PUF(JROF,JLEV)=PUF(JROF,JLEV) +ZUF(JROF,JLEV)
      PVF(JROF,JLEV)=PVF(JROF,JLEV) +ZVF(JROF,JLEV)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCIN5',1,ZHOOK_HANDLE)
END SUBROUTINE LARCIN5
