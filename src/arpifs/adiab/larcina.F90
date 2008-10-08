SUBROUTINE LARCINA( &
 ! --- INPUT ---------------------------------------------------------
 & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KGLN,KGLX,&
 & KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & KHVI,KSTABUF,LDFINDVSEP,LDSLHD,LDSLHDQUAD,LDINTV,&
 & KTIP,KROT,LDPLANE,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PSLD1,PSLD2,PSLD3,PSLDW,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PVETAF,PVETAH,KRLEVX,KVAUTF,PVCUICO,PVSLD,PVSLDW,&
 & PVRLEVX,PKAPPA,PURL0,PVRL0,PWRL0,&
 ! --- INPUT/OUTPUT --------------------------------------------------
 & KVSEPC,KVSEPL,&
 ! --- OUTPUT --------------------------------------------------------
 & PLON,PLAT,PO,PQ,&
 & PUF0,PVF0,PWF0,PWFSM,&
 & KL0,KLH0,PDLO,PCLO,PCLOSLD,&
 & PDLAT,PCLA,PCLASLD,&
 & KLEV,PDVER,PVINTW,PVINTWSLD,PVINTWS,&
 & PVDERW,PHVW,KDEP,&
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

!**** *LARCINA  -  semi-LAgrangian scheme:(Trajectory)
!                 Research of the Coordinates (of the medium or origin
!                 point) and INterpolations.

!     Purpose.
!     --------
!       Computes the longitude and latitude of the interpolation
!       point from its cartesian coordinates.
!       Then computes the vector displacement matrix
!                        I po pq I
!                        I       I
!                        I-pq po I
!       from the interpolation point to the grid point.
!       At last determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - optionally, interpolates "(a/rs)*wind" field for next iteration 
!         of the algorithm to find the medium/departure point.

!**   Interface.
!     ----------
!        *CALL* *LARCINA(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1  - horizontal dimension of SLBUF1.
!          KPROMA  - horizontal dimension.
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
!          KHVI    - 1/0: Cubic Hermite vertical interpolations are needed/not
!                         needed.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMA arrays.
!          LDFINDVSEP - compute KVSEPC, KVSEPL if .TRUE.
!          LDSLHD  - key activating SLHD weights precomputation
!          LDSLHDQUAD - key activating quadratic weights precomputation
!          LDINTV  - if .TRUE., interpolate "(a/rs)*wind" components.
!          KTIP    - 1: interpolation grid for wind used in the traj research.
!                    2: interpolation grid for origin point (RHS of eqns).
!                    3: interpolation grid for origin point, U and V only
!                       (used in adjoint of semi-Lagrangian scheme). 
!          KROT    - KROT=1: computation of the elements po and pq
!                    of the wind displacement matrix.
!                    KROT=0: no computation.
!          LDPLANE - switch: .T. = plane geometry; .F. = spherical geometry.
!          KSTTYP  - 1: Not tilted pole;  2: Tilted pole.
!          PDSTRET - 2*c (where c is the stretching factor).
!          PC2M1   - c*c-1.
!          PC2P1   - c*c+1.
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PLOCEN  - geographical longitude of the stretching pole.
!          PMUCEN  - sine of the geographical latitude of the stretching pole.
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   -      "
!          PIPI2   -      "
!          PSLD1   - auxiliary quantity for SLHD interpolation in latitude
!          PSLD2   - auxiliary quantity for SLHD interpolation in latitude
!          PSLD3   - auxiliary quantity for SLHD interpolation in latitude
!          PSLDW   - weights for SLHD Laplacian smoother in latitude
!          PCOLON  - cosine of the grid-point longitude on the
!                    computational sphere.
!          PSILON  - sine of the grid-point longitude on the
!                    computational sphere.
!          PGEMU   - sine of the grid-point geographical latitude.
!          PGSQM2  - cosine of the grid-point geographical latitude.
!          PGECLO  - cosine of the grid-point geographical longitude.
!          PGESLO  - sine of the grid-point geographical longitude.
!          PCOSCO  - cos(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: x - coordinate (fractional system).
!          PSINCO  - sin(Longitude-Longitude(grid-point))*cos(Latitude)
!                    of the interpolation point (geographical longitude
!                    and latitude).
!                    ! if LDPLANE: y - coordinate (fractional system).
!          PSINLA  - sine of the interpolation point geographical latitude.
!          PCOPHI  - cosine of the geographical angle between the
!                    interpolation point and the grid-point.
!          PLEV    - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels
!          KRLEVX  - Dimension of KVAUTF
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          PVCUICO - Contains denominators of the weights of cubic
!                    vertical interpolations.
!          PVSLD   - auxiliary quantities for vertical SLHD interpolation
!          PVSLDW  - weights for SLHD vertical Laplacian smoother
!          PVRLEVX - REAL(KRLEVX).
!          PKAPPA  - kappa function ("coefficient of SLHD") based on the
!                    rescaled horizontal deformation of the flow evaluated
!                    at instant "t" for the final point F
!          PURL0   - U-component of "(a/rs)*wind".
!          PVRL0   - V-component of "(a/rs)*wind".
!          PWRL0   - "etadot".

!        INPUT/OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)

!        OUTPUT:
!          PLON      - computational sphere longitude of interpolation point.
!          PLAT      - computational sphere latitude of interpolation point.
!          PO        - first element of the wind displacement matrix.
!          PQ        - second element of the wind displacement matrix.
!          PUF0      - Interpolated U-"(a/rs)*wind".
!          PVF0      - Interpolated V-"(a/rs)*wind".
!          PWF0      - Interpolated "etadot".
!          PWFSM     - Smoothly interpolated "etadot".
!          KL0       - index of the four western points
!                      of the 16 points interpolation grid.
!          KLH0      - second value of index of the four western points
!                      of the 16 points interpolation grid if needed.
!          PDLO      - distances for horizontal linear interpolations
!                      in longitude (latitude rows 0, 1, 2, 3)
!          PCLO      - weights for horizontal cubic interpolations in
!                      longitude (latitude rows 1, 2)
!          PCLOSLD   - weights for horizontal cubic interpolations in
!                      longitude, SLHD case (latitude rows 1, 2)
!          PDLAT     - distance for horizontal linear interpolations
!                      in latitude
!          PCLA      - weights for horizontal cubic interpolations
!                      in latitude
!          PCLASLD   - weights for horizontal cubic interpolations
!                      in latitude, SLHD case
!          KLEV      - lower level of the vertical interpolation
!                      grid needed for vertical interpolations.
!          PDVER     - distance for vertical linear interpolation
!          PVINTW    - vertical cubic interpolation weights
!          PVINTWSLD - vertical cubic interpolation weights, SLHD case
!          PVINTWS   - Vertical spline interpolation weights.
!          PVDERW    - weights to compute vertical derivatives necessary for
!                      Hermite cubic vertical interpolation.
!          PHVW      - Hermite vertical cubic interpolation weights.
!          KDEP      - indication of the interpolation stencil latitudial
!                      dependences (used for LVECADIN=.T. option in adjoint)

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

!        Called by LARMES, ELARMES and LAIDEP.
!        Calls LARCHE, LAITLI, LASCAW, ELASCAW, ELARCHE.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!        Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : JUNE 1991.
!        Modifications:
!        K. YESSAD (METEO-FRANCE CNRM/GMAP): 21/11/1991.
!        K. YESSAD: February 1992 (optimisation, consistency with IO scheme).
!        M. HORTAL (ECMWF) and K. YESSAD (CNRM/GMAP): 04/11/1992.
!               (possible use of an irregularly spaced vertical coordinate).
!        K. YESSAD: December 1992 (non interpolating vertical scheme).
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!        Modified 93-02-15 by K. YESSAD: replacing switch KWIS by KWISA and
!                                      KXLAG.
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations
!        Modified 94-09-30 by M. Hortal: Quasi-monotone interpolations
!        Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!        Modified JAN 1995 by M. Tolstykh and K. YESSAD:
!               - CUD-5 interpolation for vertical interpolating scheme.
!               - CUD-5 interpolation for liquid water, ice and cloudiness.
!               - CUD-5 interpolation for options NVLAG=3, NWLAG=3, NTLAG=3.
!               - Merge of routines LAICDN and LAICDSW into LAICDD for
!                 horizontal CUD-5 interpolations.
!               - Harmonisation of conventions (notations, numbering of
!                 latitudes) in CUD-5 interpolations with 12 or 32 points
!                 interpolations routines.
!               - Introduction of array PCUDWM for optimisations of CUD-5
!                 meridian derivatives.
!               - Simplification of treatment of NVLAG=2 formulation of
!                 2D shallow-water continuity equation.
!               - Remove of useless quantity KBFLDOP.
!        Modified 95-01-17 by R. Bubnova:
!               - Plane geometry after developments of M. Janousek.
!        Modified by K. YESSAD (AUGUST 1995):
!               - Accurate two-time level SL scheme (after Tolstykh/Janousek).
!               - Second-order decentering in two-time level SL scheme.
!               - DO loops updated according to F90 norms.
!        Modified 95-10-01 by MPP Group *ECMWF* Distributed memory version
!        K. YESSAD (MARCH 1996):
!             - ZLON, ZLAT become dummy arguments PLON, PLAT.
!        Modified 96-06-03 by M. Janousek and R. Bubnova:
!               - non-hydrostatic dynamics and LCORAN option in plane geom.
!        Modified 96-03 by A. Untch : grid-point prognostic ozone
!        Modified 96-04-17 by C. Temperton:
!               - Refined treatment of Coriolis term in 2TL scheme
!        Modified by K. YESSAD (AUGUST 1996):
!               - Hermite cubic vertical interpolations for passive scalars.
!                 Not yet coded for plane geometry.
!                 Not yet coded for CUD-5 scheme.
!        Modified 97-05-14 by C. Temperton:
!               - Options NVLAG=3 and NWLAG=3 added to SWE model
!        Modified 97-05-19 by C. Temperton:
!               - Strange quasi-monotone options removed from SWE model
!               - and add switch for linear/cubic interp. to find trajectory.
!        Modified 98-01-19 by C. Temperton:
!                 2D (SWE) options removed and transferred to LARCIN2
!        Modified 98-09-01 by N. Wedi:
!                 split physics in semi-lagrangian mode
!        Modified 98-03-20 by K. YESSAD: bug corrections.
!        Modified 98-05-07 by K. YESSAD: adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 1998 by K. YESSAD: cleaning
!               - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!               - complete declaration of dummy arguments.
!               - correction of false comments.
!               - improvement of code readability (indentation and numbering
!                 of comments for ex.).
!        Modified 98-05-27 by E. Holm: 
!               - Changed order of ozone in call and inside routine.
!        Modified 99-11-16 by C. Temperton: added KWISA(2)=4 option.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-09-21 by D.SALMOND: On Demand Semi-Lagrangian Comms
!        Modified 00-02-07 by C. Temperton: removed redundant use of PX0
!                                           when NVLAG=3.
!        Modified 00-02-11 by C. Temperton: added computation of KVSEP
!        Modified 00-06-15 by C. Temperton: KVSEP -> KVSEPC,KVSEPL.
!                                           (and logic corrected!)
!        Modified NOV 1999 by K. YESSAD:
!         - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!           'krlatx', 'kindlat' and 'pdllat' become useless.
!        K. YESSAD (Nov 1999): cleaning
!         - recode SL3TL like SL2TL and eliminate useless interpolations
!           in continuity equation.
!        Modified 99-12-22 by C. Fischer: clean out call to elacudw
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified August 2000 by Deborah Salmond to split into _traj and _int
!        Modified 00-11-07 by C. Temperton: streamlining.
!        Modified 00-11-23 by C. Temperton: renamed _TRAJ and _INT routines.
!        Modified 01-06-26 by K. YESSAD: cleanings (remove useless variables),
!         update or correct some comments, especially in the context of the
!         introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!         are interpolated and no longer winds if lvercor=true).
!         Restore options with Hermite vertical interpolations.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        Modified 03-05-01 by A. Bogatchev: add arg in call elascaw
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hortal      01-Dec-2003 Vertical trajectory smoothing
!        Modified 05-01-11 by C. Temperton: streamlining.
!        F. Vana   2004-Nov: new arguments PVINTDS for (E)LASCAW
!        F. Vana 08-Jan-2007 new argument KDEP for LAM adjoint
!        F. Vana 28-Aug-2007 cleaning of PVINTDS for (E)LASCAW
!  30-Jun-2008 J. Masek   Dataflow for new SLHD interpolators.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVER  , ONLY : LVSPLIP  ,LSVTSM
USE YOMCST   , ONLY : RPI

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
LOGICAL           ,INTENT(IN)    :: LDFINDVSEP 
LOGICAL           ,INTENT(IN)    :: LDSLHD
LOGICAL           ,INTENT(IN)    :: LDSLHDQUAD
LOGICAL           ,INTENT(IN)    :: LDINTV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTIP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KROT 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLD3(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLDW(3,3,KGLN:KGLX) 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUTF(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLD(3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVSLDW(3,3,0:KFLEV-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAPPA(KPROMA,KFLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL0(KASLB1,KFLDN:KFLDX) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPL 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQ(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWF0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWFSM(KPROMA,KFLEV)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLO(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLOSLD(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLA(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLASLD(KPROMA,KFLEV,3)
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTW(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWSLD(KPROMA,KFLEV,3)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVINTWS(KPROMA,KFLEV,1:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVDERW(KPROMA,KFLEV,2*KHVI,2*KHVI) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHVW(KPROMA,KFLEV,4*KHVI) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDEP(KPROMA,KFLEV)
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISEP(KPROMA)
INTEGER(KIND=JPIM) :: IHOR, IMINSEP, IVSEP, IWIS, JLEV, JROF
LOGICAL :: LLDONE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZDEPI, ZPIS2

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "elarche.intfb.h"
#include "elascaw.intfb.h"
#include "laitli.intfb.h"
#include "larche.intfb.h"
#include "lascaw.intfb.h"
#include "laismoo.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LARCINA') CALL ABOR1('LARCINA: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

ZDEPI=2.0_JPRB*RPI
ZPIS2=0.5_JPRB*RPI
! * Input variable IWIS for LASCAW.
IF (KTIP == 1) THEN
! * trajectory research.
  IWIS=101
  IHOR=1
ELSEIF (KTIP == 2) THEN
! * origin point interpolations.
  IWIS=103+KHVI
  IF (LVSPLIP) IWIS=105
  IHOR=1
ELSEIF (KTIP == 3) THEN
  IWIS=103
  IHOR=0    ! Used by adjoint - I wish I could remember why ! CT
ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF LAT LON OF THE INTERPOLATION POINT.
!              IF KROT=1 COMPUTATION OF THE WIND DISPLACEMENT MATRIX
!              FROM THE INTERPOLATION POINT TO THE FINAL POINT.
!              ( T FOR LATITUDE THETA, L FOR LONGITUDE LAMBDA).
!              PO = ( 1 / (1+cos(PHI)) )
!                  *( cos(TG)*cos(T) + (1+sin(TG)*sin(T))*cos(L-LG) )
!              PQ = (-1 / (1+cos(PHI)) )
!                  *( sin(TG)+sin(T) ) * sin(L-LG)
!     ------------------------------------------------------------------

IF (LDPLANE) THEN

  IF (KROT == 1) THEN
    CALL ELARCHE(KPROMA,KSTART,KPROF,KFLEV,&
     & PGEMU,PGSQM2,PGECLO,PGESLO,&
     & PCOSCO,PSINCO,PO,PQ,PLON,PLAT)  
  ENDIF

  CALL ELASCAW( &
   ! --- INPUT ----------------------------------------------------------------
   & KASLB1,KPROMA,KSTART,KPROF,1,KFLEV,KGLN,KGLX,&
   & KDLUN,KDLUX,KDGUN,KDGUX,&
   & KFLDN,KFLDX,KSTABUF,IWIS,IHOR,KHVI,&
   & LDSLHD,LDSLHDQUAD,&
   & PCOSCO,PSINCO,PLEV,&
   & PVETAF,PVETAH,KVAUTF,&
   & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,PKAPPA,&
   ! --- OUTPUT ---------------------------------------------------------------
   & PDLAT,PCLA(1,1,1),PCLASLD(1,1,1),&
   & PDLO(1,1,0),PCLO(1,1,1,1),PCLOSLD(1,1,1,1),&
   & KL0(1,1,0),KLH0(1,1,0),KLEV,&
   & PDVER,PVINTW,PVINTWSLD,PVINTWS,&
   & PVDERW,PHVW,KDEP,&
   ! --- INPUT-TEST -----------------------------------------------------------
   & 'ELASCAW')  

ELSE

  CALL LARCHE(KPROMA,KSTART,KPROF,KFLEV,&
   & KSTTYP,PDSTRET,PC2M1,PC2P1,RPI,ZDEPI,&
   & PLOCEN,PMUCEN,PCOLON,PSILON,&
   & PGEMU,PGSQM2,PGECLO,PGESLO,&
   & PCOSCO,PSINCO,PSINLA,PCOPHI,&
   & KROT,PLON,PLAT,PO,PQ)  

  CALL LASCAW(KASLB1,KPROMA,KSTART,KPROF,1,KFLEV,KGLN,KGLX,&
   & KFLDN,KFLDX,KSTABUF,IWIS,IHOR,KHVI, &
   & LDSLHD,LDSLHDQUAD,&
   & P4JP,ZPIS2,PLSDEPI,PLATI, &
   & PIPI0,PIPI1,PIPI2,PSLD1,PSLD2,PSLD3,PSLDW, &
   & PLON,PLAT,PLEV, &
   & PVETAF,PVETAH,KVAUTF, &
   & PVCUICO,PVSLD,PVSLDW,KRLEVX,PVRLEVX,PKAPPA, &
   & PDLAT,PCLA(1,1,1),PCLASLD(1,1,1), &
   & PDLO(1,1,0),PCLO(1,1,1,1),PCLOSLD(1,1,1,1), &
   & KL0(1,1,0),KLH0(1,1,0),KLEV, &
   & PDVER,PVINTW,PVINTWSLD,PVINTWS, &
   & PVDERW,PHVW)

ENDIF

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
    CALL ABOR1('LARCINA: UNABLE TO COMPUTE NVSEPC')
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
    CALL ABOR1('LARCINA: UNABLE TO COMPUTE NVSEPL')
  ENDIF
  KVSEPL=MAX(KVSEPL,IVSEP)

ENDIF

!     ------------------------------------------------------------------

!*       3.    INTERPOLATIONS OF ((a/rs)*U;(a/rs)*V;etadot)
!              FOR TRAJECTORY RESEARCH.
!              --------------------------------------------

!*      Trilinear interpolations.

IF (LDINTV) THEN
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PURL0,PUF0)  
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PVRL0,PVF0)  
  CALL LAITLI(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
   & KFLDX,PDLAT,PDLO(1,1,1),KL0(1,1,1),PDVER,&
   & PWRL0,PWF0)  
  IF(LSVTSM) THEN
    CALL LAISMOO(KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,&
     & KFLDX,PDLAT,PDLO,KL0,PDVER,&
     & PWRL0,PWFSM)  
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINA',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINA
