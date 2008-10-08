SUBROUTINE ELARMES(KASLB1,KPROMA,KSTART,KPROF,&
 & KFLEV,KGLN,KGLX,KFLDN,KFLDX,KDLUN,KDLUX,KDGUN,KDGUX,&
 & LDVERCOR,LDFINDVSEP,LDSLHD,LDSLHDQUAD,&
 & KSTABUF,&
 & KITER,PVMAX1,PVMAX2,&
 & LDPLANE,LDSETTLS,LDELTRA,&
 & PURL0,PVRL0,PWRL0,PWRLA,PURL,PVRL,PWRL,&
 & PINDX,PINDY,PGMDTX,PGMDTY,&
 & PVETAF,PVETAH,PVETAON,PVETAOX,KRLEVX,KVAUTF,PVCUICO,PVRLEVX,&
 & KSTTYP,PDSTRET,PC2M1,PC2P1,P4JP,&
 & PDT,&
 & PLOCEN,PMUCEN,PLSDEPI,PLATI,PIPI0,PIPI1,PIPI2,&
 & PCOLON,PSILON,PGEMU,PGSQM2,PGECLO,PGESLO,&
 & KVSEPC,KVSEPL,&
 & PLON,PLAT,&
 & PCOSCO,PSINCO,PSINLA,PCOPHI,PLEV,&
 & PR,PS,&
 & PUF,PVF,&
 & KL0,KLH0,PDLO,PCLO,&
 & PDLAT,PCLA,KLEV,PDVER,PVINTW,PVINTWS,POUT,&
 & CDLOCK)  

!     ------------------------------------------------------------------
!**** *ELARMES - semi-LAgrangian scheme:
!                Research of the MEdium point on the Sphere.

!     Purpose.
!     --------

!      The computation of the location of the medium point "M" of
!     the lagrangian trajectory is performed by an iterative
!     method described by Robert and adapted to the sphere by M. Rochas.
!     Trajectories are great circles for spherical geometry.
!      In ELARMES the trajectories are straight lines on the plane.
!     Finally we find the departure (origin) point "O".

!**   Interface.
!     ----------
!        *CALL* *ELARMES(...)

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
!          PURL0   - U-component of "(a/rs)*wind", to be interpolated.
!          PVRL0   - V-component of "(a/rs)*wind", to be interpolated.
!          PWRL0   - "etadot", to be interpolated.
!          PWRLA   - "etadot", to be smoothly interpolated 
!          PURL    - U-component of "(a/rs)*wind".
!          PVRL    - V-component of "(a/rs)*wind".
!          PWRL    - "etadot".
!          PINDX   - x coordinate on the plane.
!          PINDY   - y coordinate on the plane.
!          PGMDTX  - m * DELTA t / DELTA x.
!          PGMDTY  - m * DELTA t / DELTA y.
!          PVETAF  - Values of ETA at full-levels.
!          PVETAH  - Values of ETA at half levels.
!          PVETAON - PVETAON*PVETAF(1)+(1.-PVETAON)*PVETAH(0) is the lower
!                    value allowed for ETA of the origin/anterior point.
!          PVETAOX - PVETAOX*PVETAF(KFLEV)+(1.-PVETAOX)*PVETAH(KFLEV) is the
!                    upper value allowed for ETA of the origin/anterior point.
!          KRLEVX  - Dimension of KVAUTF.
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

!        INPUT/OUTPUT:
!          KVSEPC  - vertical separation (used in S/L adjoint, cubic interp.)
!          KVSEPL  - vertical separation (used in S/L adjoint, linear interp.)

!        OUTPUT:
!          PLON    - x-coordinate of the "true" origin point.
!          PLAT    - y-coordinate of the "true" origin point.
!          PCOSCO  - x-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
!          PSINCO  - y-coordinate of the medium point (projection back to C+I
!                    zone if trajectory goes outside). The protection concerns
!                    the whole length of the trajectory.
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
!          PVINTW  - vertical cubic interpolation weights
!          PVINTWS - Vertical spline interpolation weights.
!          POUT    - equal to 1 if O is out of the C+I zone, zero elsewhere.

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
!       !Attention: some input dummies apparently relevant to the spherical
!        geometry are still present due to the call to LARCINA, even if they
!        are not really used.

!     Reference.
!     ----------

!     Author.
!     -------
!        R. Bubnova after LARMES (by Karim Yessad) and developments
!        by Martin Janousek      CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : JANUARY 1995
!        Modifications:
!        M. EL ABED phasing with cy15t4
!        Modified 96-10-23 by M. Hortal:
!           wind averaged along trajectory to find midpoint in 2TL scheme.
!        Modified 97-05-19 by C. Temperton: LDCUTRA switch added (for SWE)
!        Modified 97-09-11 by K. YESSAD: bug corrections.
!        Modified 98-06-10 by C. Fischer: split for ELARMES2 +
!           remove ILOCV, LDVATRA + add LDSETTLS (Radmila's mod)
!        Modified 98-12_18 by K. YESSAD and I. GOSPODINOV:
!             - option LDELTRA.
!             - simplification and optimisation of code to compute PLEV.
!        Modified 98-12-04 by K. YESSAD: 'zuf,zvf' become 'puf,pvf'
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-11-16 by K. YESSAD and I. GOSPODINOV:
!             - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!               'krlatx', 'kindlat' and 'pdllat' become useless.
!        Modified 00-11-10 by I. GOSPODINOV: phasing.
!        Modified 01-03-16 by M. Janousek: adaptation to on-demand s-L comm.
!        Modified 01-06-26 by K. YESSAD:
!         - cleanings (remove useless variables),
!           update or correct some comments, especially in the context of the
!           introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!           are interpolated and no longer winds if lvercor=true).
!         - relaxation of thin layer hypothesis.
!        Modified 02-03-21 by K. YESSAD: pruning and some other cleanings.
!        O.Spaniel    : 03-04-15 phasing CY26
!        A. Bogatchev : 03-09-19 removing of KBUF
!        Modified 2003-08-19 by F. Vana: SL difusion.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. Zaaboul   : Dec 2003 correct shape and size for zuseless1/2
!        A. Bogatchev : 06-Oct-2004 Phasing CY29
!        F. Vana      : Nov-2004 one more field for spline + cleaning
!        O. Spaniel   : 05-2005 phasing al30
!        A. Bogatchev : 21-Feb-2006 Phasing to CY30R2
!        F. Vana      : 08-Jan-2007 IDEP array (used in adjoint only)
!        F. Vana      : 28-Aug-2007 removing 3D splines
!        07-Nov-2007 J. Masek      Dataflow for new SLHD interpolators.
!     ------------------------------------------------------------------

USE PARKIND1  , ONLY : JPIM     ,JPRB
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK
USE YOMGEM    , ONLY : VBH
USE YOMCT0    , ONLY : NCONF    ,LPC_NESCT
USE YOMCVER   , ONLY : LSVTSM
USE YOMDYNA   , ONLY : LRWSDLR
USE YOMDYN    , ONLY : NCURRENT_ITER
USE YOMLUN    , ONLY : NULERR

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
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KITER 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVMAX1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVMAX2 
LOGICAL           ,INTENT(IN)    :: LDPLANE 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDELTRA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL0(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRLA(KASLB1,KFLDN:KFLDX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PURL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWRL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINDY(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMDTX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMDTY(KPROMA) 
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
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPC 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KVSEPL 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLON(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOSCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINCO(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSINLA(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOPHI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PS(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVF(KPROMA,KFLEV) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KPROMA,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(KPROMA,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLO(KPROMA,KFLEV,3,2)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMA,KFLEV,3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLEV(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDVER(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMA,KFLEV,3) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWS(KPROMA,KFLEV,1:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IHVI
INTEGER(KIND=JPIM) :: ILEVEXP
INTEGER(KIND=JPIM) :: IROFEXP
INTEGER(KIND=JPIM) :: IROT
INTEGER(KIND=JPIM) :: ISTESB
INTEGER(KIND=JPIM) :: ISTEST
INTEGER(KIND=JPIM) :: ITIP
INTEGER(KIND=JPIM) :: JITER
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JROF
INTEGER(KIND=JPIM) :: IL0A (KPROMA,KFLEV,0:3)
INTEGER(KIND=JPIM) :: IDEP (KPROMA,KFLEV)

LOGICAL :: LLINTV
LOGICAL :: LLO

REAL(KIND=JPRB) :: ZDGUN, ZDGUX, ZDLUN, ZDLUX
REAL(KIND=JPRB) :: ZEW, ZEWX
REAL(KIND=JPRB) :: ZINDX, ZINDY, ZINEZ, ZINEZV(KPROMA)
REAL(KIND=JPRB) :: ZLEVB, ZLEVO, ZLEVT
REAL(KIND=JPRB) :: ZNOR, ZNORX
REAL(KIND=JPRB) :: ZPU, ZPV
REAL(KIND=JPRB) :: ZTXO, ZTYO
REAL(KIND=JPRB) :: ZVMAX1, ZVMAX2
REAL(KIND=JPRB) :: ZXPM, ZYPM

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZVETAON, ZVETAOX

REAL(KIND=JPRB) :: ZWF(KPROMA,KFLEV), ZWFSM(KPROMA,KFLEV), ZWFASM(KPROMA,KFLEV)
REAL(KIND=JPRB)  :: ZSINLA(KPROMA,KFLEV)
REAL(KIND=JPRB)  :: ZCOSCO(KPROMA,KFLEV)
REAL(KIND=JPRB)  :: ZSINCO(KPROMA,KFLEV)
REAL(KIND=JPRB)  :: ZCOPHI(KPROMA,KFLEV)
REAL(KIND=JPRB)  :: ZPLEV(KPROMA,KFLEV)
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

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('ELARMES',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'ELARMES') CALL ABOR1('ELARMES: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS AND TESTS.
!              --------------------------------------

!*** The displacement matrix PR, PS is set here.
!    If ever, PR and PS needs to be
!    calculated by ELARCHE (analog to PP, PQ matrix).

ZNOR=0.0_JPRB
ZEW=0.0_JPRB
ZDLUN=REAL(KDLUN,JPRB)
ZDLUX=REAL(KDLUX,JPRB)
ZDGUN=REAL(KDGUN,JPRB)
ZDGUX=REAL(KDGUX,JPRB)
ZVMAX1=PVMAX1*PVMAX1
ZVMAX2=PVMAX2*PVMAX2
ZEPS=1.E-6_JPRB
DO JROF=KSTART,KPROF
  ZINEZV(JROF)=MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDX(JROF)-ZDLUN)*&
   & (ZDLUX-PINDX(JROF))))*&
   & MAX(0.0_JPRB,SIGN(1.0_JPRB,(PINDY(JROF)-ZDGUN)*(ZDGUX-PINDY(JROF))))  
ENDDO

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZNOR=MAX(PVRL(JROF,JLEV)*PVRL(JROF,JLEV),ZNOR)
    ZEW =MAX(PURL(JROF,JLEV)*PURL(JROF,JLEV),ZEW )
    PR(JROF,JLEV)=1.0_JPRB
    PS(JROF,JLEV)=0.0_JPRB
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
  WRITE(NULERR,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(NULERR,*) ' PGEMU = ',PGEMU(IROFEXP)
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
  WRITE(NULERR,*) ' PCOLON= ',PCOLON(IROFEXP)
  WRITE(NULERR,*) ' PGEMU = ',PGEMU(IROFEXP)
  IF (LDVERCOR) THEN
    CALL ABOR1(' !(a/rs)*U WIND TOO STRONG, EXPLOSION!!!')
  ELSEIF (LRWSDLR) THEN
    CALL ABOR1(' !(a/r)*U WIND TOO STRONG, EXPLOSION!!!')
  ELSE
    CALL ABOR1(' !U WIND TOO STRONG, EXPLOSION!!!')
  ENDIF
ENDIF

LLO=LDSETTLS.OR.LPC_NESCT.OR.(NCURRENT_ITER>0)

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
   & PLOCEN,PMUCEN,PLSDEPI,PLATI,&
   & PIPI0,PIPI1,PIPI2,ZUN_SLD1,ZUN_SLD2,ZUN_SLD3,&
   & ZUN_SLDW,&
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

DO JITER=1,KITER

!*       2.1   DETERMINATION OF THE MEDIUM POINT "M".

! Computation of the coordinates of the medium point "M".
! If (LLO=T or LDELTRA=T) the origin point "O" is computed
! instead of the medium point "M".

  ZLEVT=PVETAF(0)
  ZLEVB=PVETAF(KFLEV+1)
  ZVETAON=(1.0_JPRB-PVETAON)*PVETAH(0)+PVETAON*PVETAF(1)
  ZVETAOX=(1.0_JPRB-PVETAOX)*PVETAH(KFLEV)+PVETAOX*PVETAF(KFLEV)
  ISTEST=0
  ISTESB=0

  IF (JITER == 1) THEN

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF

!       * computations on horizontal plans.

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

!         - Compute the relative coordinates of departure point of trajectory

        PUF(JROF,JLEV)=PURL(JROF,JLEV)
        PVF(JROF,JLEV)=PVRL(JROF,JLEV)
        ZTXO = ZINDX-2.0_JPRB*PURL(JROF,JLEV)*PGMDTX(JROF)
        ZTYO = ZINDY-2.0_JPRB*PVRL(JROF,JLEV)*PGMDTY(JROF)
        PLON(JROF,JLEV) = ZTXO*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PLAT(JROF,JLEV) = ZTYO*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

!         - Return back the departure point if it is out of the C+I zone

        ZXPM = ZTXO
        ZYPM = ZTYO 
        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)
        IF((ZXPM /= ZTXO).OR.(ZYPM /= ZTYO)) THEN
          POUT(JROF,JLEV)=1.0_JPRB
        ELSE
          POUT(JROF,JLEV)=0.0_JPRB
        ENDIF

!         - Fill the array elements by coordinates of the middle point
!           Set the middle point to the arrival point if it is left or right
!           out of C+I zone

        IF((LLO.OR.LDELTRA)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PCOSCO(JROF,JLEV) = 0.5_JPRB*(ZTXO+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO(JROF,JLEV) = 0.5_JPRB*(ZTYO+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF

!       * computations on a vertical.

        IF(VBH(JLEV) > 1.E-5_JPRB .OR. NCONF /= 1 .OR..NOT.LSVTSM) THEN
          ZWF(JROF,JLEV)=PWRL(JROF,JLEV)
        ELSE
          ZWF(JROF,JLEV)=ZWFASM(JROF,JLEV)
        ENDIF
        ZLEVO=PVETAF(JLEV)-PDT*ZWF(JROF,JLEV)*ZINEZ
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
        ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
        IF((LLO.OR.LDELTRA)) THEN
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

        ZINDX=PINDX(JROF)
        ZINDY=PINDY(JROF)
        ZINEZ=ZINEZV(JROF)

!         - Compute the relative coordinates of departure point of trajectory

        IF(LLO) THEN
          ZPU=0.5_JPRB*(PUF(JROF,JLEV)+PURL(JROF,JLEV))
          ZPV=0.5_JPRB*(PVF(JROF,JLEV)+PVRL(JROF,JLEV))
          IF(VBH(JLEV) > 1.E-5_JPRB .OR. NCONF /= 1 .OR..NOT.LSVTSM) THEN
            ZWF(JROF,JLEV)=0.5_JPRB*(ZWF(JROF,JLEV)+PWRL(JROF,JLEV)*ZINEZ)
          ELSE
            ZWF(JROF,JLEV)=0.5_JPRB*(ZWFSM(JROF,JLEV)+ZWFASM(JROF,JLEV)*ZINEZ)
          ENDIF
        ELSE
          ZPU=PUF(JROF,JLEV)
          ZPV=PVF(JROF,JLEV)
        ENDIF

        ZTXO = ZINDX-2.0_JPRB*ZPU*PGMDTX(JROF)
        ZTYO = ZINDY-2.0_JPRB*ZPV*PGMDTY(JROF)

        PLON(JROF,JLEV) = ZTXO*ZINEZ +ZINDX*(1.0_JPRB-ZINEZ)
        PLAT(JROF,JLEV) = ZTYO*ZINEZ +ZINDY*(1.0_JPRB-ZINEZ)

!         - Return back the departure point if it is out of the C+I zone

        ZXPM = ZTXO
        ZYPM = ZTYO 
        ZTXO = MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO = MIN(MAX(ZTYO,ZDGUN),ZDGUX)
        IF((ZXPM /= ZTXO).OR.(ZYPM /= ZTYO)) THEN
          POUT(JROF,JLEV)=1.0_JPRB
        ELSE
          POUT(JROF,JLEV)=0.0_JPRB
        ENDIF

!         - Fill the array elements by coordinates of the middle point
!           Set the middle point to the arrival point if it is left or right
!           out of C+I zone

        IF((LLO.OR.LDELTRA)) THEN
          PCOSCO(JROF,JLEV) = ZTXO*ZINEZ+ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO(JROF,JLEV) = ZTYO*ZINEZ+ZINDY*(1.0_JPRB-ZINEZ)
        ELSE
          PCOSCO(JROF,JLEV) = 0.5_JPRB*(ZTXO+ZINDX)*ZINEZ &
           & + ZINDX*(1.0_JPRB-ZINEZ)
          PSINCO(JROF,JLEV) = 0.5_JPRB*(ZTYO+ZINDY)*ZINEZ &
           & + ZINDY*(1.0_JPRB-ZINEZ)
        ENDIF
        IF(JITER == KITER) THEN
!         * save (zpu,zpv) in (puf,pvf) with a rotation equal to identity
!           in plane geometry.
          PUF(JROF,JLEV)=ZPU
          PVF(JROF,JLEV)=ZPV
        ENDIF

!       * computations on a vertical.

        ZLEVO=PVETAF(JLEV)-PDT*ZWF(JROF,JLEV)*ZINEZ
        ISTEST=ISTEST-MIN(0,MAX(-1,NINT(ZLEVO-ZLEVT-0.5_JPRB)))
        ISTESB=ISTESB-MIN(0,MAX(-1,NINT(ZLEVB-ZLEVO-0.5_JPRB)))
        ZLEVO=MIN(ZVETAOX,MAX(ZVETAON,ZLEVO))
        IF((LLO.OR.LDELTRA)) THEN
          PLEV(JROF,JLEV)=ZLEVO
        ELSE
          PLEV(JROF,JLEV)=0.5_JPRB*(ZLEVO+PVETAF(JLEV))
        ENDIF

      ENDDO
    ENDDO

  ENDIF

  IF(ISTEST /= 0 .AND. JITER==KITER) THEN
    WRITE(NULERR,'(A,I6,A)') ' SMILAG TRAJECTORY OUT OF ATM ',&
     & ISTEST,' TIMES.'  
  ENDIF
  IF(ISTESB /= 0 .AND. JITER==KITER) THEN
    WRITE(NULERR,'(A,I6,A)') ' SMILAG TRAJECTORY UNDERGROUND ',&
     & ISTESB,' TIMES.'  
  ENDIF

!*       2.2   DETERMINATION OF THE "(a/rs)*wind" AT THE MEDIUM POINT "M".

  IF(JITER /= KITER) THEN

!   If (LLO=T or LDELTRA=T)
!   and JITER < KITER "(a/rs)*wind" is interpolated at
!   the origin point "O" instead of at the medium point "M".
!   In the other cases the wind is interpolated at "M".

    IHVI=0
    IROT=0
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
!!! - no longer supported (it was broken anyway!)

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
        PSINCO(JROF,JLEV)=2.0_JPRB*PSINCO(JROF,JLEV)-PINDY(JROF)
        PCOSCO(JROF,JLEV)=2.0_JPRB*PCOSCO(JROF,JLEV)-PINDX(JROF)
                                                                                            
        ! computations on a vertical.
                                                                                            
        PLEV(JROF,JLEV)=2.0_JPRB*PLEV(JROF,JLEV)-PVETAF(JLEV)
        PLEV(JROF,JLEV)=MAX(ZVETAON,MIN(ZVETAOX,PLEV(JROF,JLEV)))
         
      ENDDO
    ENDDO

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELARMES',1,ZHOOK_HANDLE)
END SUBROUTINE ELARMES
