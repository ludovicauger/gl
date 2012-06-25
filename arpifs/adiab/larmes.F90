SUBROUTINE LARMES(KASLB1,KPROMA,KSTART,KPROF,&
 & KFLEV,KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & LDVERCOR,LDFINDVSEP,LDSLHD,LDSLHDQUAD,&
 & KULOUT,KSTABUF,&
 & KITER,PVMAX1,PVMAX2,&
 & LDPLANE,LDSETTLS,LDELTRA,PINDX,PINDY,&
 & PURL0,PVRL0,PWRL0,PWRLA,PURL,PVRL,PWRL,&
 & PVETAF,PVETAH,PVETAON,PVETAOX,KRLEVX,KVAUTF,PVCUICO,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PDTSA,PDTS62,PDTS22,PDT,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PNORDL,PNORDM,&
 & KVSEPC,KVSEPL,&
 & PLON,PLAT,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PR,PS,&
 & PUF,PVF,&
 & KL0,KLH0,PDLO,PCLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,PVINTWS,PEXTRA,&
 & CDLOCK)  

!**** *LARMES - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles.
!     Finally we find the departure (origin) point "O".

!**   Interface.
!     ----------
!        *CALL* *LARMES(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          LDVERCOR- .T./.F.: thin layer hypothesis relaxed/applied.
!          LDFINDVSEP - compute KVSEPC, KVSEPL if .TRUE.
!          LDSLHD  - key activating SLHD weights precomputation
!          LDSLHDQUAD - key activating quadratic weights precomputation
!          KULOUT  - output logical unit.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KITER   - Number of iterations for computing the medium point.
!          PVMAX1  - For "(a/rs)*wind" above this value, print of a warning.
!          PVMAX2  - For "(a/rs)*wind" above this value, CALL ABOR1.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSETTLS- .T./.F.: Stable/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          LDELTRA - .T./.F.: "Elegant"/Conventional algorithm of trajectory
!                    research in the 2TLSL scheme.
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PURL0   - U-component of "(a/rs)*wind", to be interpolated.
!          PVRL0   - V-component of "(a/rs)*wind", to be interpolated.
!          PWRL0   - "etadot", to be interpolated.
!          PWRLA   - "etadot", to be smoothly interpolated to the arrival point.
!          PURL    - U-component of "(a/rs)*wind".
!          PVRL    - V-component of "(a/rs)*wind".
!          PWRL    - "etadot".
!          PVETAF  - Values of ETA at full-levels.
!          PVETAH  - Values of ETA at half levels.
!          PVETAON - PVETAON*PVETAF(1)+(1.-PVETAON)*PVETAH(0) is the lower
!                    value allowed for ETA of the origin/anterior point.
!          PVETAOX - PVETAOX*PVETAF(KFLEV)+(1.-PVETAOX)*PVETAH(KFLEV) is the
!                    upper value allowed for ETA of the origin/anterior point.
!          KRLEVX  - Dimension of KVAUTF
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVRLEVX - REAL(KRLEVX).
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PDTSA   - (0.5 PDT /a)
!          PDTS62  - (0.5 PDT /a)*(0.5 PDT /a)/6 
!          PDTS22  - (0.5 PDT /a)*(0.5 PDT /a)/2
!          PDT     - For leap-frog scheme (EU or 3TLSL):
!                      Delta t at the first time-step.
!                      2 * Delta t otherwise.
!                    For a 2TLSL scheme, PDT is always the timestep Delta t.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PCOLON  - cosine of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sine of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
!          PNORDL  - zonal component of the normalized vector directed
!                    towards the geographical north pole.
!          PNORDM  - meridian component of the normalized vector directed
!                    towards the geographical north pole.

!        INPUT/OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)

!        OUTPUT:
!          PLON    - computational sphere longitude of interpolation point.
!          PLAT    - computational sphere latitude of interpolation point.
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PR      - first element of the wind displacement matrix.
!          PS      - second element of the wind displacement matrix.
!          PUF     - U-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          PVF     - V-comp of "(a/rs)*wind" at the medium point necessary to
!                    find the positions of the medium and origin points,
!                    in a local repere linked to computational sphere.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!          PDLO    - distances for horizontal linear interpolations
!                    in longitude (latitude rows 0, 1, 2, 3)
!          PCLO    - weights for horizontal cubic interpolations in
!                    longitude (latitude rows 1, 2)
!          PDLAT   - distance for horizontal linear interpolations
!                    in latitude
!          PCLA    - weights for horizontal cubic interpolations
!                    in latitude
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - distance for vertical linear interpolation
!          PVINTW  - Vertical cubic interpolation weights.
!          PVINTWS - Vertical spline interpolation weights.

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
!        Calls  LARCINA.
!        Is called by LAPINEA (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD after LAGRMIL and a part of CPLGDY2 written by
!        Maurice IMBARD     METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP): 21/11/1991.
!        K. YESSAD: February 1992 (optimisation, consistency with IO scheme).
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!               (possible use of an irregularly spaced vertical coordinate).
!        K. YESSAD: December 1992 (non interpolating vertical scheme).
!        M. HORTAL and K. YESSAD: March 1993 (in the research of the
!           trajectory, origin points are put on a layer at each iteration
!           in case of non interpolating vertical scheme).
!        K. YESSAD: NOVEMBER 1993. Optimisation of loop 215.
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!                                      + optimisation of loop 215.
!        Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!        Modified 93-02-15 by K. YESSAD: replacing switch IWIS by IWISA and
!                                      IXLAG.
!        Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!        K. YESSAD (JAN 1995):
!             - Introduction of array PCUDWM for optimisations of CUD-5
!               meridian derivatives.
!             - Simplification of treatment of NVLAG=2 formulation of
!               2D shallow-water continuity equation.
!             - Remove of useless quantity KBFLDOP.
!        R. Bubnova (25 JAN 1995):
!             - plane geometry after developments of Martin Janousek.
!        K. YESSAD (AUGUST 1995): 
!             - update number of dummy arguments in CALL LARCIN for
!               accurate version and second-order decentering in the
!               two-time level semi-lagrangian scheme.
!             - DO loops updated according to F90 norms.
!        Modified 95-10-01 by MPP Group *ECMWF*:  Distributed memory version
!        K. YESSAD (MARCH 1996):
!             - ZLON, ZLAT become dummy arguments PLON, PLAT.
!        M. Janousek and R. Bubnova (3 JUN 1996):
!             - non-hydrostatic dynamics.
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!        Modified by K. YESSAD (AUGUST 1996):
!               - Hermite cubic vertical interpolations for passive scalars.
!                 Not yet coded for plane geometry.
!                 Not yet coded for CUD-5 scheme.
!        Modified 96-10-23 by M. Hortal:
!           wind averaged along trajectory to find midpoint in 2TL scheme.
!        Modified 97-05-19 by C. Temperton: LDCUTRA switch added (for SWE)
!        Modified 97-09-11 by K. YESSAD: bug corrections.
!        Modified 98-01-19 by C. Temperton:
!                 2D (SWE) options removed and transferred to LARMES2
!        Modified 98-03-04 by C. Temperton: remove redundant ILOC function
!        Modified 98-09-01 by N. Wedi:add new dummy variables to larcin
!        Modified July 1998 by K. YESSAD: cleaning
!             - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!             - removal of useless dummy arguments.
!             - complete declaration of dummy arguments.
!             - correction of false comments.
!        Modified 98-05-27 by E. Holm: Order of ozone changed in call and
!               in call to LARCIN.
!        Modified 98-12-04 by K. YESSAD: 'zuf,zvf' become 'puf,pvf'
!        Modified 98-12_18 by K. YESSAD and I. GOSPODINOV:
!             - option LDELTRA.
!             - simplification and optimisation of code to compute PLEV.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-09-21 by D. SALMOND : On demand Semi-Lagrangian comms
!        Modified 00-02-11 by C. Temperton: added KVSEP, LDFINDVSEP
!        Modified 00-06-15 by C. Temperton: NVSEP -> NVSEPC,NVSEPL.
!        Modified 99-11-16 by K. YESSAD:
!             - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!               'krlatx', 'kindlat' and 'pdllat' become useless.
!        Modified April 2000 by Malgorzata Szczech:
!             - bug corrections for thermodynamical ozon.
!             - add option "lhvo3" for thermodynamical ozon.
!        Renamed August 2000 by Deborah Salmond for split into _traj and _int
!        Modified 00-11-07 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD:
!         - cleanings (remove useless variables),
!           update or correct some comments, especially in the context of the
!           introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!           are interpolated and no longer winds if lvercor=true).
!         - relaxation of thin layer hypothesis.
!         - Restore options with Hermite vertical interpolations.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hortal      01-Dec-2003 Extra-fields from the dynamics
!        Modified 05-01-11 by C. Temperton: streamlining.
!        Modified 05-01-14 by C. Temperton: transfer computations from
!                                start of LAIDEP to end of LARMES.
!        F. Vana  2004-Nov: New argument to larcina
!        O. Spaniel  05-2005: phasing 2005
!        M.Hortal    22-Nov-2005  Write to NULERR if Max wind too big
!        F.Vana   09-Jan-2007 New argument to LARCINA
!        F. Vana  28-Aug-2007: One less dummy array to LARCINA
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!        30-Jun-2008 J. Masek    Dataflow for new SLHD interpolators.
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK
USE YOMDPHY   , ONLY : NVEXTRDYN
USE YOMGEM    , ONLY : VBH
USE YOMCT0    , ONLY : NCONF    ,LPC_NESCT
USE YOMCVER   , ONLY : LSVTSM
USE YOMDYNA   , ONLY : LRWSDLR
USE YOMDYN    , ONLY : NCURRENT_ITER
USE YOMLUN    , ONLY : NULERR
USE YOMCST    , ONLY : RPI

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
LOGICAL           ,INTENT(IN)    :: LDFINDVSEP 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KITER 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVMAX1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVMAX2 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDELTRA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRLA(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAON 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAOX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDSTRET 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2M1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PC2P1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTSA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS62 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS22 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNORDM(KPROMA) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPL 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVF(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLO(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,3)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWS(KPROMA,KFLEV,1:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(KPROMA,KFLEV,NVEXTRDYN)
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHVI
INTEGER(KIND=JPIM) :: ILEVEXP
INTEGER(KIND=JPIM) :: IROFEXP
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: ISTESB(KPROMA)
INTEGER(KIND=JPIM) :: ISTEST(KPROMA)
INTEGER(KIND=JPIM) :: ISTEST0(KPROMA)
INTEGER(KIND=JPIM) :: ITIP
INTEGER(KIND=JPIM) :: JITER
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JROF
INTEGER(KIND=JPIM) :: IL0A (KPROMA,KFLEV,0:3)
INTEGER(KIND=JPIM) :: IDEP (KPROMA,KFLEV)

LOGICAL :: LLINTV
LOGICAL :: LLO

REAL(KIND=JPRB) :: ZDTS22, ZDTS62, ZDTSA
REAL(KIND=JPRB) :: ZEW, ZEWX
REAL(KIND=JPRB) :: ZFAC
REAL(KIND=JPRB) :: ZINT
REAL(KIND=JPRB) :: ZLEVB, ZLEVO, ZLEVT
REAL(KIND=JPRB) :: ZNOR, ZNOR2, ZNORX
REAL(KIND=JPRB) :: ZPU, ZPV
REAL(KIND=JPRB) :: ZSPHSV
REAL(KIND=JPRB) :: ZVMAX1, ZVMAX2
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZWF(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZWFSM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZWFASM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZSINLA(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZCOSCO(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZSINCO(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZCOPHI(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZPLEV(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! unused arguments in call to LARCINA:
! a) input arrays - will not be used since LSLHD was set to .FALSE.
!    in LAPINEA before call to LARMES/ELARMES => dimensions can be
!    contracted
REAL(KIND=JPRB) :: ZUN_SLD1(1)
REAL(KIND=JPRB) :: ZUN_SLD2(1)
REAL(KIND=JPRB) :: ZUN_SLD3(1)
REAL(KIND=JPRB) :: ZUN_SLDW(1)
REAL(KIND=JPRB) :: ZUN_VSLD(1)
REAL(KIND=JPRB) :: ZUN_VSLDW(1)
REAL(KIND=JPRB) :: ZUN_KAPPA(1)
! b) output arrays - dimensions kept for safety
REAL(KIND=JPRB) :: ZUN_CLOSLD(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB) :: ZUN_CLASLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_VINTWSLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB) :: ZUN_VDERW(KPROMA,KFLEV,0,0)  ! case KHVI=0
REAL(KIND=JPRB) :: ZUN_HVW(KPROMA,KFLEV,0)      ! case KHVI=0

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcina.intfb.h"
#include "laismoa.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMES',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARMES') CALL ABOR1('LARMES: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

ZNOR=0.0_JPRB
ZEW=0.0_JPRB
ZVMAX1=PVMAX1*PVMAX1
ZVMAX2=PVMAX2*PVMAX2
ZEPS=1.E-6_JPRB

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZNOR=MAX(PVRL(JROF,JLEV)*PVRL(JROF,JLEV),ZNOR)
    ZEW =MAX(PURL(JROF,JLEV)*PURL(JROF,JLEV),ZEW )
  ENDDO
ENDDO

IF (ZNOR > ZVMAX1) THEN
  IF (LDVERCOR) THEN
    WRITE(NULERR,*) ' MAX (a/rs)*V WIND=',SQRT(ZNOR)
  ELSEIF (LRWSDLR) THEN
    WRITE(NULERR,*) ' MAX (a/r)*V WIND=',SQRT(ZNOR)
  ELSE
    WRITE(NULERR,*) ' MAX V WIND=',SQRT(ZNOR)
  ENDIF
ENDIF
IF (ZEW > ZVMAX1) THEN
  IF (LDVERCOR) THEN
    WRITE(NULERR,*) ' MAX (a/rs)*U WIND=',SQRT(ZEW)
  ELSEIF (LRWSDLR) THEN
    WRITE(NULERR,*) ' MAX (a/r)*U WIND=',SQRT(ZEW)
  ELSE
    WRITE(NULERR,*) ' MAX U WIND=',SQRT(ZEW)
  ENDIF
ENDIF
IF (ZNOR > ZVMAX2) THEN
  ZNOR=0.0_JPRB
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZNORX=PVRL(JROF,JLEV)*PVRL(JROF,JLEV)
      ZNOR=MAX(ZNORX,ZNOR)
      IF(ZNOR == ZNORX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  IF (LDVERCOR) THEN
    WRITE(NULERR,*) ' (a/rs)*V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  ELSEIF (LRWSDLR) THEN
    WRITE(NULERR,*) ' (a/r)*V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  ELSE
    WRITE(NULERR,*) ' V WIND =',SQRT(ZNOR),' IS TOO STRONG, EXPLOSION.'
  ENDIF
  WRITE(NULERR,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(NULERR,*) ' LON  = ',ACOS(PCOLON(IROFEXP))*180._JPRB/RPI
  WRITE(NULERR,*) ' LAT  = ',ASIN(PGEMU(IROFEXP))*180._JPRB/RPI
  IF (LDVERCOR) THEN
    CALL ABOR1(' !(a/rs)*V WIND TOO STRONG, EXPLOSION!!!')
  ELSEIF (LRWSDLR) THEN
    CALL ABOR1(' !(a/r)*V WIND TOO STRONG, EXPLOSION!!!')
  ELSE
    CALL ABOR1(' !V WIND TOO STRONG, EXPLOSION!!!')
  ENDIF
ENDIF
IF (ZEW > ZVMAX2) THEN
  ZEW=0.0_JPRB
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZEWX=PURL(JROF,JLEV)*PURL(JROF,JLEV)
      ZEW=MAX(ZEWX,ZEW)
      IF(ZEW == ZEWX) THEN
        ILEVEXP=JLEV
        IROFEXP=JROF
      ENDIF
    ENDDO
  ENDDO
  IF (LDVERCOR) THEN
    WRITE(NULERR,*) ' (a/rs)*U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  ELSEIF (LRWSDLR) THEN
    WRITE(NULERR,*) ' (a/r)*U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  ELSE
    WRITE(NULERR,*) ' U WIND =',SQRT(ZEW),' IS TOO STRONG, EXPLOSION.'
  ENDIF
  WRITE(NULERR,*) ' LEVEL= ',ILEVEXP,' POINT= ',IROFEXP
  WRITE(NULERR,*) ' LON  = ',ACOS(PCOLON(IROFEXP))*180._JPRB/RPI
  WRITE(NULERR,*) ' LAT  = ',ASIN(PGEMU(IROFEXP))*180._JPRB/RPI
  IF (LDVERCOR) THEN
    CALL ABOR1(' !(a/rs)*U WIND TOO STRONG, EXPLOSION!!!')
  ELSEIF (LRWSDLR) THEN
    CALL ABOR1(' !(a/r)*U WIND TOO STRONG, EXPLOSION!!!')
  ELSE
    CALL ABOR1(' !U WIND TOO STRONG, EXPLOSION!!!')
  ENDIF
ENDIF

LLO=LDSETTLS.OR.LPC_NESCT.OR.(NCURRENT_ITER>0)

IF(LLO.OR.LDELTRA) THEN
  ZDTS22=PDTS22*4._JPRB
  ZDTSA=PDTSA*2._JPRB
  ZDTS62=PDTS62*4._JPRB
ELSE
  ZDTS22=PDTS22
  ZDTSA=PDTSA
  ZDTS62=PDTS62
ENDIF

!     ------------------------------------------------------------------
!*     COMPUTATION OF WEIGHTS FOR SMOOTH INTERPOLATION AT ARRIVAL POINT

IF(LSVTSM) THEN
!*     SMOOTH INTERPOLATION AT ARRIVAL POINT
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZSINLA(JROF,JLEV)= PGEMU(JROF)-ZEPS
      ZCOSCO(JROF,JLEV)= PGSQM2(JROF)
      ZSINCO(JROF,JLEV)=ZEPS
      ZCOPHI(JROF,JLEV)=1.0_JPRB-ZEPS
      ZPLEV(JROF,JLEV)=PVETAF(JLEV)
    ENDDO
  ENDDO
  IHVI=0
  IROT=0
  ITIP=1
  LLINTV=.FALSE.
  CALL LARCINA(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
   & KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
   & IHVI,KSTABUF,LDFINDVSEP,LDSLHD,LDSLHDQUAD,LLINTV,&
   & ITIP,IROT,LDPLANE,&
   & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
   & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
   & ZUN_SLD1,ZUN_SLD2,ZUN_SLD3,ZUN_SLDW,&
   & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
   & ZCOSCO,ZSINCO,ZSINLA,ZCOPHI,ZPLEV,&
   & PVETAF,PVETAH,KRLEVX,KVAUTF,PVCUICO,ZUN_VSLD,ZUN_VSLDW,&
   & PVRLEVX,ZUN_KAPPA,PURL0,PVRL0,PWRLA,&
   & KVSEPC,KVSEPL,&
   & PLON,PLAT,PR,PS,&
   & PUF,PVF,ZWF,ZWFASM,&
   & IL0A,KLH0,PDLO,PCLO,ZUN_CLOSLD,&
   & PDLAT,PCLA,ZUN_CLASLD,&
   & KLEV,PDVER,PVINTW,ZUN_VINTWSLD,PVINTWS,&
   & ZUN_VDERW,ZUN_HVW,IDEP,&
   & 'LARCINA')  
  CALL LAISMOA(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLO,IL0A,PDVER,PWRLA,ZWFASM)  
ENDIF

!*       2.    ITERATIONS.
!              -----------

ISTEST0(:)=0
DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

! Computation of the norm of the real "(a/rs)*wind" vector.
! Computation of the angle (PHI=DT . NORM OF V ON RADIUS)**2
! then computation of the coordinates of the medium point "M".
! If (LLO=T or LDELTRA=T) the origin point "O" is computed
! instead of the medium point "M".

  ZLEVT=PVETAF(0)
  ZLEVB=PVETAF(KFLEV+1)
  ZVETAON=(1.0_JPRB-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
  ZVETAOX=(1.0_JPRB-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)
  ZFAC=REAL(KRLEVX,JPRB)/(PVETAF(KFLEV+1)-PVETAF(0))
  ISTEST(:)=0
  ISTESB(:)=0

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * computations on horizontal plans.

        PUF(JROF,JLEV)=PURL(JROF,JLEV)
        PVF(JROF,JLEV)=PVRL(JROF,JLEV)
        ZNOR2=( PURL(JROF,JLEV)*PURL(JROF,JLEV)&
         & +PVRL(JROF,JLEV)*PVRL(JROF,JLEV) )  
        PCOPHI(JROF,JLEV)=1.0_JPRB-ZDTS22*ZNOR2
        ZSPHSV=ZDTSA*(1.0_JPRB-ZDTS62*ZNOR2)
        ZINT=( PURL(JROF,JLEV)*PNORDL(JROF)&
         & +PVRL(JROF,JLEV)*PNORDM(JROF))*ZSPHSV  
        PSINLA(JROF,JLEV)= PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO(JROF,JLEV)= PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT* PGEMU(JROF)
        PSINCO(JROF,JLEV)=-( PURL(JROF,JLEV)*PNORDM(JROF)&
         & -PVRL(JROF,JLEV)*PNORDL(JROF) )*ZSPHSV  

!       * computations on a vertical.

        IF(VBH(JLEV) > 1.E-5_JPRB .OR. (NCONF /= 1 .AND. NCONF /= 302) .OR..NOT.LSVTSM) THEN
          ZWF(JROF,JLEV)=PWRL(JROF,JLEV)
        ELSE
          ZWF(JROF,JLEV)=ZWFASM(JROF,JLEV)
        ENDIF
        ZLEVO=PVETAF(JLEV)-PDT*ZWF(JROF,JLEV)
        ISTEST(JROF)=ISTEST(JROF)-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
        ISTESB(JROF)=ISTESB(JROF)-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
        ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
        IF(LLO.OR.LDELTRA) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*(ZLEVO+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * ZPU,ZPV are the coordinates of VM in the local repere
!         related to F.

        IF(LLO) THEN
          ZPU= 0.5_JPRB*(PR(JROF,JLEV)*PUF(JROF,JLEV)&
           & +PS(JROF,JLEV)*PVF(JROF,JLEV)&
           & +PURL(JROF,JLEV)*PNORDM(JROF)&
           & -PVRL(JROF,JLEV)*PNORDL(JROF))  
          ZPV=0.5_JPRB*(-PS(JROF,JLEV)*PUF(JROF,JLEV)&
           & +PR(JROF,JLEV)*PVF(JROF,JLEV)&
           & +PURL(JROF,JLEV)*PNORDL(JROF)&
           & +PVRL(JROF,JLEV)*PNORDM(JROF))  
          IF(VBH(JLEV) > 1.E-5_JPRB .OR. (NCONF /= 1 .AND. NCONF /= 302) .OR..NOT.LSVTSM) THEN
            ZWF(JROF,JLEV)=0.5_JPRB*(ZWF(JROF,JLEV)+PWRL(JROF,JLEV))
          ELSE
            ZWF(JROF,JLEV)=0.5_JPRB*(ZWFSM(JROF,JLEV)+ZWFASM(JROF,JLEV))
          ENDIF
        ELSE
          ZPU= PR(JROF,JLEV)*PUF(JROF,JLEV)+PS(JROF,JLEV)*PVF(JROF,JLEV)
          ZPV=-PS(JROF,JLEV)*PUF(JROF,JLEV)+PR(JROF,JLEV)*PVF(JROF,JLEV)
        ENDIF
        ZNOR2             =(ZPU*ZPU+ZPV*ZPV)
        IF(JITER == KITER) THEN
!         * save (zpu,zpv) in (puf,pvf) with a rotation.
          PUF(JROF,JLEV)= ZPU*PNORDM(JROF)+ZPV*PNORDL(JROF)
          PVF(JROF,JLEV)=-ZPU*PNORDL(JROF)+ZPV*PNORDM(JROF)
        ENDIF
        PCOPHI(JROF,JLEV) =1.0_JPRB-ZDTS22*ZNOR2
        ZSPHSV            =ZDTSA*(1.0_JPRB-ZDTS62*ZNOR2)
        ZINT              =ZPV*ZSPHSV
        PSINLA(JROF,JLEV) = PGEMU(JROF)*PCOPHI(JROF,JLEV)-ZINT*PGSQM2(JROF)
        PCOSCO(JROF,JLEV) = PGSQM2(JROF)*PCOPHI(JROF,JLEV)+ZINT* PGEMU(JROF)
        PSINCO(JROF,JLEV) =-ZPU*ZSPHSV

!       * computations on a vertical.

        ZLEVO=PVETAF(JLEV)-PDT*ZWF(JROF,JLEV)
        ISTEST(JROF)=ISTEST(JROF)-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
        ISTESB(JROF)=ISTESB(JROF)-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
        ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
        IF(LLO.OR.LDELTRA) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*(ZLEVO+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  IF( ANY( ISTEST /= ISTEST0 ) .AND. JITER == KITER) THEN
    WRITE(NULERR,'(A,I6,A)') ' MAX SMILAG TRAJECTORY OUT OF ATM ',&
     & MAXVAL(ISTEST),' TIMES.'
    ! print statistics
    DO JROF=KSTART,KPROF
      IF( ISTEST(JROF) /= 0 ) THEN
        WRITE(NULERR,*) ' POINT= ',JROF,' MAX VERTICAL VEL.= ',&
         & MAXVAL(ZWF(JROF,:))
        WRITE(NULERR,*) ' LON  = ',ACOS(PCOLON(JROF))*180._JPRB/RPI
        WRITE(NULERR,*) ' LAT  = ',ASIN(PGEMU(JROF))*180._JPRB/RPI
      ENDIF
    ENDDO
  ENDIF
  IF( ANY( ISTESB /= ISTEST0 ) .AND. JITER == KITER) THEN
    WRITE(NULERR,'(A,I6,A)') ' MAX SMILAG TRAJECTORY UNDERGROUND ',&
     & MAXVAL(ISTESB),' TIMES.'
    ! print statistics
    DO JROF=KSTART,KPROF
      IF(ISTESB(JROF) /= 0 ) THEN
        WRITE(NULERR,*) ' POINT= ',JROF,' MAX VERTICAL VEL.= ', & 
         & MAXVAL(ZWF(JROF,:))
        WRITE(NULERR,*) ' LON  = ',ACOS(PCOLON(JROF))*180._JPRB/RPI
        WRITE(NULERR,*) ' LAT  = ',ASIN(PGEMU(JROF))*180._JPRB/RPI  
      ENDIF
    ENDDO
  ENDIF

!*       2.2   DETERMINATION OF THE "(a/rs)*wind" AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

!   If (LLO=T or LDELTRA=T) "(a/rs)*wind" is interpolated at
!   the origin point "O" instead of at the medium point "M".
!   In the other cases the wind is interpolated at "M".

    IHVI=0
    IROT=1
    ITIP=1
    LLINTV=.TRUE.

    CALL LARCINA(KASLB1,KPROMA,KSTART,KPROF,KFLEV,&
     & KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
     & IHVI,KSTABUF,LDFINDVSEP,LDSLHD,LDSLHDQUAD,LLINTV,&
     & ITIP,IROT,LDPLANE,&
     & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
     & PLOCEN,PMUCEN,PLSDEPI,PLATI,&
     & PIPI0,PIPI1,PIPI2,ZUN_SLD1,ZUN_SLD2,ZUN_SLD3,&
     & ZUN_SLDW,&
     & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
     & PVETAF,PVETAH,KRLEVX,KVAUTF,PVCUICO,ZUN_VSLD,ZUN_VSLDW,&
     & PVRLEVX,ZUN_KAPPA,PURL0,PVRL0,PWRL0,&
     & KVSEPC,KVSEPL,&
     & PLON,PLAT,&
     & PR,PS,&
     & PUF,PVF,ZWF,ZWFSM,&
     & KL0,KLH0,PDLO,PCLO,ZUN_CLOSLD,&
     & PDLAT,PCLA,ZUN_CLASLD,&
     & KLEV,PDVER,PVINTW,ZUN_VINTWSLD,PVINTWS,&
     & ZUN_VDERW,ZUN_HVW,IDEP,&
     & 'LARCINA')  

  ELSE

!!! There used to be an optional call here to LARCIN to interpolate
!!! quantities at the medium point for NxLAG=1 options 
!!! - no longer supported (it was broken anyway!).

  ENDIF

ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------
! (Transferred from the start of LAIDEP)

IF (.NOT.(LLO.OR.LDELTRA)) THEN

  ZVETAON=(1.0_JPRB-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
  ZVETAOX=(1.0_JPRB-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

        ! computations on horizontal plans.

        PSINLA(JROF,JLEV)=2.0_JPRB*PCOPHI(JROF,JLEV)*PSINLA(JROF,JLEV)&
         & -PGEMU (JROF)
        PSINCO(JROF,JLEV)=2.0_JPRB*PCOPHI(JROF,JLEV)*PSINCO(JROF,JLEV)
        PCOSCO(JROF,JLEV)=2.0_JPRB*PCOPHI(JROF,JLEV)*PCOSCO(JROF,JLEV)&
         & -PGSQM2(JROF)

        ! computations on a vertical.

        PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)-PVETAF(JLEV)
        PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

        ! Computation of the angle <0,G> before calling LARCIN:

        PCOPHI(JROF,JLEV)=2.0_JPRB*PCOPHI(JROF,JLEV)*PCOPHI(JROF,JLEV)-1.0_JPRB

      ENDDO
    ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARMES',1,ZHOOK_HANDLE)
END SUBROUTINE LARMES
