SUBROUTINE LAINORAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,&
 & KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KSTABUF,KVSEPC,KVSEPL,&
 & KVLAG,KWLAG,KTLAG,LDPLANE,&
 & LDSLPHY,LD2TLFF1,&
 & KFLDSLB1,PSLBUF1,&
 & PURL,PVRL,PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PGFLL9,&
 & PCL9,PCL0,PX,PX0,&
 & PURL5,PVRL5,PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PGFLL95,&
 & PCL95,PCL05,PX5,PX05,&
 & PINDX,PINDY,PVETAF,PVETAH,PVETAON,PVETAOX,&
 & KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PLON,PLAT,&
 & PO,PQ,&
 & PDP9,PU9,PV9,PT9,PGFL9,&
 & PC9,&
 & PZUZ9,PZVZ9,&
 & PLON5,PLAT5,&
 & PO5,PQ5,&
 & PDP95,PU95,PV95,PT95,PGFL95,&
 & PC95,PZUZ95,PZVZ95,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PUP9,PVP9,PTP9,PGFLP9,&
 & KLOCK,CDLOCK)  

#ifdef DOC
!**** *LAINORAD- semi-LAgrangian scheme:   (adjoint version)
!                INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      Once the medium point M is known, this subroutine determines
!      the origin O in computing a bow on a great circle and calls
!      a subroutine that performs interpolations at the origin point
!      of the SL trajectory.

!       Remark: AD code matches with an old version of the direct + TL
!       code where "LAPINE" had not yen been splitted into LAPINEA+LAPINEB.
!       Rewriting (using LAPINEAAD+LAPINEBAD) and cleaning (especially
!       comments and declaration of dummy arguments) has to be done
!       in the future.

!**   Interface.
!     ----------
!        *CALL* *LAINORAD(...)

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
!          KDLUN   - first column on the cartesian plane grid.
!          KDLUX   - last  column on the cartesian plane grid.
!          KDGUN   - first row    on the cartesian plane grid.
!          KDGUX   - last  row    on the cartesian plane grid.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          KVSEPC  - vertical separation for use in LARCINAD (cubic interp.)
!          KVSEPL  - vertical separation for use in LARCINAD (linear interp.)
!          KVLAG   - switch for discretization of continuity equation.
!          KWLAG   - switch for discretization of momentum equation.
!          KTLAG   - switch for discretization of temperature equation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          LDSLPHY - split physics in semi lagrangian mode
!          LD2TLFF1- .T./.F.: Refined treatement of (2*Omega Vec r) at
!                    the origin point when there is t-dt (or t in SL2TL)
!                    physics / Other cases.
!          KFLDSLB1- second dimension of PSLBUF1
! ------------------------- trajectory variables -----------------------
!          PURL5   - U-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PVRL5   - V-component of the wind to be interpolated at the
!                    origin point (if LD2TLFF1=.T. only).
!          PUL95   - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL95   - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PUL05   - Second quantity to interpolate at the origin point
!                    in the U-component of the wind equation (if NWLAG=3).
!          PVL05   - Second quantity to interpolate at the origin point
!                    in the V-component of the wind equation (if NWLAG=3).
!          PTL95   - Quantity to interpolate at the origin point in the
!                    temperature equation.
!          PTL05   - Second quantity to interpolate at the origin point
!                    in the temperature equation (if NTLAG=3).
!          PGFLL95 - Quantity to interpolate at the origin point -GFL
!          PCL95   - 3D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PCL05   - 3D quantity to interpolate at the origin point
!                    in the continuity equation (expanded copy of PX5).
!          PX5     - 2D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PX05    - 2D quantity to interpolate linearly
!                    at the origin point in the continuity equation
!                    in the case NVLAG=3.
! ----------------------------------------------------------------------
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PVETAF  - Values of ETA at full levels.
!          PVETAH  - Values of ETA at half levels.
!          PVETAON - PVETAON*PVETAF(1)+(1.-PVETAON)*PVETAH(0) is the lower
!                    value allowed for ETA of the origin/anterior point.
!          PVETAOX - PVETAOX*PVETAF(KFLEV)+(1.-PVETAOX)*PVETAH(KFLEV) is the
!                    upper value allowed for ETA of the origin/anterior point.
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
!          PI      - number PI
!          PDEPI   - 2 * PI
!          PIS2    - PI / 2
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
!          PZUZ9   - Interpolated quantity at the origin point for the
!                    U-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store U interpolated at O]
!          PZVZ9   - Interpolated quantity at the origin point for the
!                    V-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store V interpolated at O]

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
!          PUL9    - Quantity to interpolate at the origin point in the
!                    U-component of the wind equation.
!          PVL9    - Quantity to interpolate at the origin point in the
!                    V-component of the wind equation.
!          PUL0    - Second quantity to interpolate at the origin point
!                    in the U-component of the wind equation (if NWLAG=3).
!          PVL0    - Second quantity to interpolate at the origin point
!                    in the V-component of the wind equation (if NWLAG=3).
!          PTL9    - Quantity to interpolate at the origin point in the
!                    temperature equation.
!          PTL0    - Second quantity to interpolate at the origin point
!                    in the temperature equation (if NTLAG=3).
!          PGFLL9  - Quantity to interpolate at the origin point K- GFLin the
!          PCL9    - 3D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PCL0    - 3D quantity to interpolate at the origin point
!                    in the continuity equation (expanded copy of PX).
!          PX      - 2D quantity to interpolate at the origin point
!                    in the continuity equation.
!          PX0     - 2D quantity to interpolate linearly
!                    at the origin point in the continuity equation
!                    in the case NVLAG=3.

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
!          PC95    - Interpolated 3D quantity at the origin point
!                    for the continuity equation.
!          PZUZ95  - Interpolated quantity at the origin point for the
!                    U-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store U interpolated at O]
!          PZVZ95  - Interpolated quantity at the origin point for the
!                    V-component of the wind equation,
!                    containing the vertical derivative.
!                    [Also used if L2TLFF=.T. to store V interpolated at O]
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
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : YGFL     ,YGFLC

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
INTEGER(KIND=JPIM)               :: KSTGLO ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM)               :: KDLUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDLUX ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KDGUX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSEPL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLBUF1(KASLB1,KFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)                  :: PX(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PX0(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL5(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL95(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS_SL1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL95(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCL05(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)                  :: PX5(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PX05(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PINDX(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: PINDY(KPROMA) ! Argument NOT used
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDEPI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2 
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOSCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINCO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSINLA5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCOPHI5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLEV5(KPROMA,KFLEV) 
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZUZ9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PZVZ9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLON5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLAT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PU95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PV95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFL95(KPROMA,KFLEV,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PC95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZUZ95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZVZ95(KPROMA,KFLEV) 
REAL(KIND=JPRB)                  :: PULP9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVLP9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTLP9(KASLB1,KFLDN:KFLDX) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGFLLP9(KASLB1,KFLDN:KFLDX,YGFL%NUMFLDS) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUP9(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVP9(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PTP9(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PGFLP9(KPROMA,KFLEV,YGFL%NUMFLDS) ! Argument NOT used
INTEGER(KIND=JPIM)               :: KLOCK(7) ! Argument NOT used
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IWISA
INTEGER(KIND=JPIM) :: IXLAG(6)

INTEGER(KIND=JPIM) :: IDIM, IROT, JLEV, JROF, JGFL

REAL(KIND=JPRB) :: ZUF0(1), ZVETAON, ZVETAOX, ZVF0(1), ZWF0(1), ZWRL0(1), &
 & ZUF05(1), ZVF05(1), ZWF05(1), ZWRL05(1)  

REAL(KIND=JPRB) :: ZCOSCO5(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZSINCO5(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZSINLA5(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZCOPHI5(KPROMA,KFLEV)

LOGICAL :: LLOCK_UP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "larcinad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAINORAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAINORAD') CALL ABOR1('LAINORAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IWISA=3

IXLAG(1)=KVLAG
IXLAG(2)=KTLAG
IXLAG(4)=KWLAG

ZVETAON=(1.0_JPRB-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
ZVETAOX=(1.0_JPRB-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)

IF(LDPLANE) THEN    !!! AD not done !!!

! DO JLEV=1,KFLEV
!   DO JROF=KSTART,KPROF

!             computations on horizontal plans.

!     PSINCO(JROF,JLEV)=_TWO_*PSINCO(JROF,JLEV)-PINDY(JROF)
!     PCOSCO(JROF,JLEV)=_TWO_*PCOSCO(JROF,JLEV)-PINDX(JROF)

!             computations on a vertical.

!     PLEV(JROF,JLEV)=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
!     PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

!   ENDDO
! ENDDO

ELSE

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

!             computations on horizontal plans.   (TRAJECTORY)

      ZSINLA5(JROF,JLEV)=PSINLA5(JROF,JLEV)
      ZSINCO5(JROF,JLEV)=PSINCO5(JROF,JLEV)
      ZCOSCO5(JROF,JLEV)=PCOSCO5(JROF,JLEV)
      PSINLA5(JROF,JLEV)=2.0_JPRB*PCOPHI5(JROF,JLEV)*PSINLA5(JROF,JLEV)&
       & -PGEMU (JROF)  
      PSINCO5(JROF,JLEV)=2.0_JPRB*PCOPHI5(JROF,JLEV)*PSINCO5(JROF,JLEV)
      PCOSCO5(JROF,JLEV)=2.0_JPRB*PCOPHI5(JROF,JLEV)*PCOSCO5(JROF,JLEV)&
       & -PGSQM2(JROF)  

!             computations on a vertical.

      PLEV5(JROF,JLEV)=2.0_JPRB*PLEV5(JROF,JLEV)-PVETAF(JLEV)
      IF (PLEV5(JROF,JLEV) <= ZVETAON) THEN
        PLEV5(JROF,JLEV)=ZVETAON
      ELSEIF (PLEV5(JROF,JLEV) >= ZVETAOX) THEN
        PLEV5(JROF,JLEV)=ZVETAOX
      ENDIF

!             Computation of the angle <0,G> before calling LARCIN:

      ZCOPHI5(JROF,JLEV)=PCOPHI5(JROF,JLEV)
      PCOPHI5(JROF,JLEV)=  &
       & 2.0_JPRB*PCOPHI5(JROF,JLEV)*PCOPHI5(JROF,JLEV)-1.0_JPRB  

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    CALL OF LARCIN FOR INTERPOLATIONS.
!              ----------------------------------

IROT=1

! Compute number of updates for LARCINAD:

IDIM=0
IF (KWLAG == 3) IDIM=IDIM+8
IF (KWLAG == 3 .AND. LD2TLFF1) IDIM=IDIM+32
IDIM=IDIM+32
IF (KWLAG == 3) IDIM=IDIM+8
IF (KWLAG == 3 .AND. LD2TLFF1) IDIM=IDIM+32
IDIM=IDIM+32
IF (KTLAG == 3) IDIM=IDIM+8
IDIM=IDIM+32
DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV) IDIM=IDIM+32
ENDDO
IF (KVLAG == 2) IDIM=IDIM+32
IF (KVLAG == 3) IDIM=IDIM+8
IDIM=IDIM+12


!IDIM=96
!IF (LD2TLFF1) IDIM=IDIM+64
!IF (KVLAG == 2) IDIM=IDIM+32
!! 3D-linear interpolations, 8 each :
!IF (KWLAG == 3) IDIM=IDIM+16
!IF (KTLAG == 3) IDIM=IDIM+8
!IF (KVLAG == 3) IDIM=IDIM+8
!! 2D-cubic interpolations, 12 each (1 basic one to start with):
!IDIM=IDIM+12

!  Warning: ZWRL0,ZUF0,ZVF0,ZWF0,ZWRL05,ZUF05,ZVF05,ZWF05,ZWRL05  are not
!              used in this call to LARCINAD.

LLOCK_UP=.TRUE.
CALL LARCINAD(KASLB1,KPROMA,KSTGLO,KSTART,KPROF,KFLEV,KGLN,KGLX,KFLDN,KFLDX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KSTABUF,IWISA,IXLAG,IROT,&
 & KVSEPC,KVSEPL,LDPLANE,&
 & LDSLPHY,LD2TLFF1,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,PI,PDEPI,PIS2,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PCOSCO5,PSINCO5,PSINLA5,PCOPHI5,PLEV5,&
 & PVETAF,PVETAH,KVAUTF,PVCUICO,KRLEVX,PVRLEVX,&
 & IDIM,KFLDSLB1,PSLBUF1,&
 & PURL,PVRL,ZWRL0,&
 & PUL9,PVL9,PUL0,PVL0,PTL9,PTL0,PGFLL9,&
 & PCL9,PCL0,&
 & PURL5,PVRL5,ZWRL05,&
 & PUL95,PVL95,PUL05,PVL05,PTL95,PTL05,PGFLL95,&
 & PCL95,PCL05,&
 & PLON,PLAT,&
 & PO,PQ,&
 & ZUF0,ZVF0,ZWF0,PDP9,&
 & PU9,PV9,PT9,PGFL9,&
 & PC9,&
 & PZUZ9,PZVZ9,&
 & PLON5,PLAT5,&
 & PO5,PQ5,&
 & ZUF05,ZVF05,ZWF05,PDP95,&
 & PU95,PV95,PT95,PGFL95,&
 & PC95,&
 & PZUZ95,PZVZ95,&
 & PULP9,PVLP9,PTLP9,PGFLLP9,&
 & PUP9,PVP9,PTP9,PGFLP9,&
 & KLOCK,LLOCK_UP,'LARCINAD')  

!     ------------------------------------------------------------------

!*       1.    COMPUTATION OF THE ORIGIN POINT "O" COORDINATES.
!              ------------------------------------------------

IF(LDPLANE) THEN    !!! AD not done !!!

! DO JLEV=1,KFLEV
!   DO JROF=KSTART,KPROF

!             computations on horizontal plans.

!     PSINCO(JROF,JLEV)=_TWO_*PSINCO(JROF,JLEV)-PINDY(JROF)
!     PCOSCO(JROF,JLEV)=_TWO_*PCOSCO(JROF,JLEV)-PINDX(JROF)

!             computations on a vertical.

!     PLEV(JROF,JLEV)=_TWO_*PLEV(JROF,JLEV)-PVETAF(JLEV)
!     PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))

!   ENDDO
! ENDDO

ELSE

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

!             Computation of the angle <0,G> after calling LARCINAD:

      PCOPHI(JROF,JLEV)=4._JPRB*PCOPHI(JROF,JLEV)*ZCOPHI5(JROF,JLEV)

!             computations on a vertical.

! Use of <=, >= is necessary here because PLEV5 has already been
! bounded!
      IF (PLEV5(JROF,JLEV) <= ZVETAON) THEN
        PLEV(JROF,JLEV)=0.0_JPRB
      ELSEIF (PLEV5(JROF,JLEV) >= ZVETAOX) THEN
        PLEV(JROF,JLEV)=0.0_JPRB
      ENDIF
      PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)

!             computations on horizontal plans.

      PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)+     &
       & 2.0_JPRB*ZCOSCO5(JROF,JLEV)*PCOSCO(JROF,JLEV)  
      PCOSCO(JROF,JLEV)=2.0_JPRB*ZCOPHI5(JROF,JLEV)*PCOSCO(JROF,JLEV)
      PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)+     &
       & 2.0_JPRB*ZSINCO5(JROF,JLEV)*PSINCO(JROF,JLEV)  
      PSINCO(JROF,JLEV)=2.0_JPRB*ZCOPHI5(JROF,JLEV)*PSINCO(JROF,JLEV)
      PCOPHI(JROF,JLEV)=PCOPHI(JROF,JLEV)+     &
       & 2.0_JPRB*ZSINLA5(JROF,JLEV)*PSINLA(JROF,JLEV)  
      PSINLA(JROF,JLEV)=2.0_JPRB*ZCOPHI5(JROF,JLEV)*PSINLA(JROF,JLEV)

    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAINORAD',1,ZHOOK_HANDLE)

END SUBROUTINE LAINORAD

