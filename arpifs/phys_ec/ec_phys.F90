#ifdef RS6K        
@PROCESS NOCHECK
#endif
SUBROUTINE EC_PHYS(YDGEOMETRY,YDGMV,YDSURF,CDCONF,DIMS,&
 & PUT9,PVT9,PTT9,PSPT9,&
 & PGMVT1,PGMVT1S,PGFLT1,PGFL,PGFLSLP,&
 & PAUX, PSURF, PRAD,&
 & PPERT,PPERT2,PSLPHY9,&
 & PSAVTEND, PTRAJ_PHYS,&
 & LDRAIN_LB, KHLPRDY, KT ,&
 & PSMOS_OBS_BUF,PSMOS_TB_BUF,PSMOS_ANGLE,PSMOS_FARAD,PSMOS_GEOMET,&
 & KSMOS_BUF,&
 & PGBRAD_OBS_BUF,PGBRAD_RR_BUF,&
 & KGBRAD_BUF,&
 & PRAINGG_OBS_BUF,PRAINGG_RR_BUF,&
 & KRAINGG_BUF)

!**** *EC_PHYS* - ECMWF PHYSICS

!     Purpose.
!     --------
!           Grid point calculations lagged part.

!**   Interface.
!     ----------
!        *CALL* *EC_PHYS*

!        Explicit arguments :
!        --------------------
!        CDCONF    : configuration of work
!        --- other dummy : missing some comments ---

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by EC_PHYS_DRV and EC_PHYSG.

!     Reference.
!     ----------

!     Author.
!     -------
!        Deborah Salmond *ECMWF*

!     Modifications.
!     --------------
!      Modified 01-11-27 by S. Abdalla: Passing 7 fields to wave model.
!        D.Salmond (15-10-01) FULLIMP mods
!        K.YESSAD (04-JAN-2002): Pruning.
!        JJMorcrette 02-09-30 PAR, UV, CAPE
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hortal      01-Dec-2003 Introduce extra-fields coming from the dynamics
!        A.Tompkins    03-feb-2004 adding TCLW,TCIW
!        A.Untch  (Mar-2004) Passed full GFL arrays to callpar
!        P. Viterbo  24-05-2004  ZENES as callpar/postphy argument; Change surface units
!        J. Hague      06-Dec-2004  Load balancing for Rain assimilation
!        J. Hague      17-Feb-2005  Multiple Helpers for Load balancing
!        S.Serrar      17-Oct-2005  add total column for CO2 and SF6
!        M. Janiskova  25-Oct-2005  Initialization of GPCLOUDIN used by cloudsttl/ad
!        D.Salmond     22-Nov-2005  Mods for coarser/finer physics
!        J. Hague      22-Nov-2005  Clean Load balancing
!        M.Hamrud      15-Jan-2006  Revised GPRCP
!        JJMorcrette   20060525     MODIS albedo
!        R. Engelen    02-Jun-2006  generic GHG total column
!        A.Geer        04-Apr-2006  1DVar rain assimilation: modified failure codes
!        M. Ko"hler    06-Jun-2006  Single Column Model option (LSCMEC) 
!        JJMorcrette 20060721 PP of clear-sky PAR and TOA incident solar radiation
!        JJMorcrette 20060807 PP of vertically integrated mass divergence VIMD
!        S. Serrar     07-Sep-2006  changes to include few tracers used for diagnostics
!        JJMorcrette   20060715     Desert dust climatological fields
!        M.Hamrud      01-Jul-2006  Revised surface fields
!        J. Bidlot     01-Dec-2006  add sea ice fraction to the list of fields for WAM
!        JJMorcrette   20060925     DU, BC, OM, SO2, SOA climatological fields
!        JJMorcrette   20061002     DDH for aerosol physics
!        JJMorcrette   20070321     Prognostic aerosols for radiation and clouds
!        A.Geer        23-Oct-2006  1DVar rain assimilation: more failure information
!        C.O'Dell      30-Jan-2007  Added zenith & azimuth angles for 1DVar
!        A.Geer        06-Mar-2007  Multiple sensors and streams in 1DVar
!        M. Drusch     20-Mar-2007  Add call to save soil moisture for SEKF
!        A. Geer       15-Apr-2008  Multiple sensors for rainy 4D-Var
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!        A. Beljaars   27-Mar-2009  WST instead of ZIDL to wave model
!        A. Geer       01-Oct-2008  Rainy 4D-Var tidying and centralised initialisation
!      GMozdzynski/JJMorcrette 20090128 bugfix dynamical extra fields
!        Y. Takaya     01-Feb-2009  Ocean mixed layer fields
!        P. de Rosnay  13- Feb-2009 Offline Jacobians in surface analysis SEKF
!        K. Yessad (March 2009): correct false comments for LRWSDLG=T
!        W. Bell       06-Mar-2009  Add azimuthal angles for Windsat
!        A. Geer       10-Jun-2009  Rainy 4D-Var passive mode and diagnostics
!        F. Karbou     16-Dec-2009  Surface emissivity estimation
!        H. Hersbach   04-Dec-2009 10-m neutral wind and friction velocity
!        J. Munoz Sabater (Oct.2009) Introduced SMOS data treatment
!        S. Boussetta/G.Balsamo      May 2009   (Add variable LAI) 
!        JJMorcrette   20091201     Total and clear-sky direct SW radiation flux at surface 
!        R. Forbes     01-Mar-2010  Adding TCRW,TCSW
!        JJMorcrette   20100212     PP of CBASE, 0DEGL and VISIH
!        T. Wilhelmsson (25 Mar 2010) Add 6 hourly min/max fields
!        K. Yessad (Jan 2011): remove useless overdimension.
!        A. Geer       21-Sep-2010  All-sky AMSU-A
!        P. Lopez      07-Oct-2010 Added handling of ground-based radar precip data (GBRAD)
!        G.Balsamo/S.Boussetta 17-Apr-2011 Added land carbon dioxide
!        P. Bechtold   09-Aug-2011  PP of CIN, CONVIND
!        M. Ahlgrimm  31-Oct-2011 Add rain, snow and PEXTRA to DDH output
!        M. Ahlgrimm  31-Oct-2011 Clear-sky downward radiation at surface 
!        L. Jones      26-Oct-2011  Tidied MACC fluxes in CALLPAR call
!        A. Geer       13-Jan-2012  Removed all-sky (MWAVE) obs operator
!        P. Bechtold   24-Apr-2012  Replace hard coded RG RD RETV RCPD by general values for wave
!        A. Inness     28-Mar-2012  Add total column chemistry fields
!        J. Bidlot     19-Feb-2013  switch from 2m specific humidity to lowest model level value for surface air density
!        JJMorcrette   20130213     PP optical depths GEMS/MACC aerosols
!        P. Lopez      10-Aug-2012  Added rain gauge assimilation
!        F. Vana       15-Mar-2013  New detaflow with derive structures
!        PdeRosnay     April-2013   SEKF code cleaning
!        F. Vana       28-Nov-2013 : Redesigned trajectory handling
!        K. Yessad (July 2014): Move some variables.
!        J. Munoz-Sabater Nov-2014 : Mixed-layer lake temperature introduced in SMOS forward operator
!        R. Hogan      24-Apr-2015: Solar zenith angle computed in cos_sza
! End Modifications
!     -----------------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF, GPPOPER
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSLPHY , ONLY : YRSLPHY
USE YOMCT0   , ONLY : NFRCO, N6BINS, LTWOTL, LSCREEN
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMPHY2  , ONLY : YRPHY2
USE YOMDYNA  , ONLY : LRWSDLR
USE YOMRIP   , ONLY : YRRIP
USE YOERIP   , ONLY : YRERIP
USE YOEPHY   , ONLY : YREPHY
USE YOMCST   , ONLY : RG, RD, RETV, RCPD
USE TRAJECTORY_MOD, ONLY : LTRAJSAVE, LTRAJPHYS
USE YOPHNC   , ONLY : YRPHNC
USE YOM_YGFL , ONLY : YGFL
USE YOEWCOU  , ONLY : YREWCOU
USE YOMANCS  , ONLY : RMDI
USE PARONEDVAR,ONLY : NMAX_CHANNELS
USE YOMONEDVAR,ONLY : STREAM1D_NUM, STREAM1D_MODE, STREAM1D_ACTIVE
USE YOM_PTR_SSMI, ONLY : MFLDS_1D,&
 & M_P0, M_T0, M_U10_FG, M_V10_FG, M_PS_FG, M_PC_FG, M_PS_AN, M_PC_AN,&
 & M_WV_FG, M_WV_AN, M_ER_FG, M_ER_AN, M_U10_AN, M_V10_AN, M_CO_AN,&
 & MFLDS_1DDIAG, MFLDS_2DLEV, MFLDS_2DCHAN,&
 & M_P_FG,&
 & M_T_FG, M_Q_FG, M_R_FG, M_S_FG, M_W_FG, M_I_FG, M_C_FG,&
 & M_T_AN, M_Q_AN, M_R_AN, M_S_AN, M_W_AN, M_I_AN, M_C_AN,&
 & M_TB_OB, M_TB_ER, M_TB_FG, M_TB_AN, M_TB_BI, M_TB_3D,&
 & LERAIN_ACTIVE
USE YOM_SSMI , ONLY : RAIN_1D_GP, RAIN_1DDIAG_GP, RAIN_2DCHAN_GP, MID_GP,&
 & MIT_GP, MIS_GP, MEPSG_GP, MIM_GP, MISATID_GP, MIFOV_GP, MIZEN_GP, MIAZI_GP
USE YOMNCL   , ONLY : YRNCL
USE YOMRAIN_LB,ONLY : CLPROC, JPHLP, ICOPROCS
USE YOMSMOS  , ONLY : LESMOS_ACTIVE, LESMOS_SEKF, SMOS_TB_TYPE, NPOL_MAX,&
 & NANG_MAX, SMOS_USE, SMOS_SEA, SMOS_PHYS_TYPE
USE YOMGBRAD , ONLY : LEGBRAD_ACTIVE, GBRAD_RR_TYPE, GBRAD_NO_OBS, GBRAD_PHYS_TYPE
USE YOMRAINGG, ONLY : LERAINGG_ACTIVE, RAINGG_RR_TYPE, RAINGG_NO_OBS, RAINGG_PHYS_TYPE,&
 & NACCLX, NACCST, NACCTOT, NACCEND, RACCPR3, KACCLT, KACCL
USE YOMSEKF  , ONLY : LUSEKF_REF
USE INTDYN_MOD,ONLY : YYTXYB
USE YOMPHYDER  , ONLY : DIMENSION_TYPE, AUX_TYPE, SURF_AND_MORE_TYPE, PERTURB_IN_TYPE, PERTURB_INOUT_TYPE,&
  & MODEL_STATE_TYPE, AUX_RAD_TYPE, STATE_TYPE, AUX_DIAG_TYPE, FLUX_TYPE, DDH_SURF_TYPE
USE YOMTRAJ  , ONLY : TRAJ_PHYS_TYPE, LPRTTRAJ

!     -----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)           ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)               ,INTENT(INOUT) :: YDGMV
TYPE(TSURF)              ,INTENT(INOUT) :: YDSURF
CHARACTER(LEN=1)         ,INTENT(IN)    :: CDCONF 
TYPE (DIMENSION_TYPE)    ,INTENT(INOUT) ::  DIMS
REAL(KIND=JPRB)          ,INTENT(IN)    :: PUT9(DIMS%KLON,DIMS%KLEV) 
REAL(KIND=JPRB)          ,INTENT(IN)    :: PVT9(DIMS%KLON,DIMS%KLEV) 
REAL(KIND=JPRB)          ,INTENT(IN)    :: PTT9(DIMS%KLON,DIMS%KLEV) 
REAL(KIND=JPRB)          ,INTENT(IN)    :: PSPT9(DIMS%KLON) 
REAL(KIND=JPRB)          ,INTENT(INOUT) :: PGMVT1(DIMS%KLON,DIMS%KLEV,YDGMV%YT1%NDIM) 
REAL(KIND=JPRB)          ,INTENT(IN)    :: PGMVT1S(DIMS%KLON,YDGMV%YT1%NDIMS) 
REAL(KIND=JPRB)          ,INTENT(INOUT) :: PGFLT1(DIMS%KLON,DIMS%KLEV,YGFL%NDIM1) 
REAL(KIND=JPRB)          ,INTENT(INOUT) :: PGFL(DIMS%KLON,DIMS%KLEV,YGFL%NDIM) 
REAL(KIND=JPRB)          ,INTENT(OUT)   :: PGFLSLP(DIMS%KLON,DIMS%KLEV,YGFL%NDIMSLP) 
TYPE (AUX_TYPE)          ,INTENT(INOUT) :: PAUX
TYPE (SURF_AND_MORE_TYPE),INTENT(INOUT) :: PSURF
TYPE (AUX_RAD_TYPE)      ,INTENT(INOUT) :: PRAD
TYPE (PERTURB_IN_TYPE)   ,INTENT(IN)    :: PPERT
TYPE (PERTURB_INOUT_TYPE),INTENT(INOUT) :: PPERT2
TYPE (MODEL_STATE_TYPE)  ,INTENT(IN)    :: PSLPHY9
REAL(KIND=JPRB)          ,INTENT(INOUT) :: PSAVTEND (DIMS%KLON,DIMS%KLEV,YRSLPHY%NVTEND)
TYPE (TRAJ_PHYS_TYPE)    ,INTENT(INOUT) :: PTRAJ_PHYS  ! not to coincide with MF part
LOGICAL                  ,INTENT(IN)    :: LDRAIN_LB
INTEGER(KIND=JPIM)       ,INTENT(IN)    :: KHLPRDY(JPHLP+1)
INTEGER(KIND=JPIM)       ,INTENT(IN)    :: KT
REAL(KIND=JPRB)          ,INTENT(IN)    :: PSMOS_OBS_BUF(YDGEOMETRY%YRGEM%NGPTOT,0:NPOL_MAX-1,NANG_MAX)
REAL(KIND=JPRB)          ,INTENT(IN)    :: PSMOS_ANGLE(YDGEOMETRY%YRGEM%NGPTOT,0:NPOL_MAX-1,NANG_MAX)
REAL(KIND=JPRB)          ,INTENT(IN)    :: PSMOS_FARAD(YDGEOMETRY%YRGEM%NGPTOT,0:NPOL_MAX-1,NANG_MAX)
REAL(KIND=JPRB)          ,INTENT(IN)    :: PSMOS_GEOMET(YDGEOMETRY%YRGEM%NGPTOT,0:NPOL_MAX-1,NANG_MAX)
REAL(KIND=JPRB)          ,INTENT(OUT)   :: PSMOS_TB_BUF(YDGEOMETRY%YRGEM%NGPTOT,0:NPOL_MAX-1,NANG_MAX)
INTEGER(KIND=JPIM)       ,INTENT(INOUT) :: KSMOS_BUF(YDGEOMETRY%YRGEM%NGPTOT,0:NPOL_MAX-1,NANG_MAX)
REAL(KIND=JPRB)          ,INTENT(IN)    :: PGBRAD_OBS_BUF(YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB)          ,INTENT(OUT)   :: PGBRAD_RR_BUF(YDGEOMETRY%YRGEM%NGPTOT)
INTEGER(KIND=JPIM)       ,INTENT(INOUT) :: KGBRAD_BUF(YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB)          ,INTENT(IN)    :: PRAINGG_OBS_BUF(YDGEOMETRY%YRGEM%NGPTOT,NACCLX)
REAL(KIND=JPRB)          ,INTENT(OUT)   :: PRAINGG_RR_BUF(YDGEOMETRY%YRGEM%NGPTOT,NACCLX)
INTEGER(KIND=JPIM)       ,INTENT(INOUT) :: KRAINGG_BUF(YDGEOMETRY%YRGEM%NGPTOT,NACCLX)
!     ------------------------------------------------------------------
REAL(KIND=JPRB), TARGET :: ZXYB9(DIMS%KLON,DIMS%KLEV,YYTXYB%NDIM)
REAL(KIND=JPRB) :: ZTENQD(DIMS%KLON,DIMS%KLEV) 

! ZR9    : (DIMS%KLON,DIMS%KLEV)       ; R

REAL(KIND=JPRB) :: ZR9(DIMS%KLON,DIMS%KLEV)

! ZPHI9  : (DIMS%KLON,0:DIMS%KLEV)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF9 : (DIMS%KLON,  DIMS%KLEV)     ; FULL LEVEL GEOPOTENTIAL
! ZGEOM1 : (DIMS%KLON,  DIMS%KLEV)     ; ZPHIF9-ZPHI9(:,DIMS%KLEV)
! ZGEOMH : (DIMS%KLON,0:DIMS%KLEV)     ; ZPHI9 -ZPHI9(:,DIMS%KLEV)


REAL(KIND=JPRB) :: ZPREC(DIMS%KLON,DIMS%KLEV)
! Stored tendencies from dynamics
REAL(KIND=JPRB) :: ZTENDDU(DIMS%KLON,DIMS%KLEV), ZTENDDV(DIMS%KLON,DIMS%KLEV)
REAL(KIND=JPRB) :: ZTENDDT(DIMS%KLON,DIMS%KLEV), ZTENDDQ(DIMS%KLON,DIMS%KLEV)

INTEGER(KIND=JPIM) :: JLEV, JL, JK, JROF, JROF_ONED, IPOL, IANG, JFLD
INTEGER(KIND=JPIM) :: JBIN, IN6BINS, I6BIN, I6PREVBIN, I6BINLEN

LOGICAL :: LLFSTEP, LLMLPP, LLRS6, LLACCRS

REAL(KIND=JPRB) :: ZCONS_PJ, ZKAPPA_PJ, ZGZNLEV_PJ, ZNLEV_PJ
REAL(KIND=JPRB) :: ZIPBL_PJ, Z1D3_PJ 
REAL(KIND=JPRB) :: ZRHO_A, ZTAU_U, ZTAU_V, ZUST, ZLOG 
REAL(KIND=JPRB) :: ZRHO_A_M1
REAL(KIND=JPRB) :: ZROWQ, ZROWT, ZBUO, ZWST
REAL(KIND=JPRB) :: ZEANG(DIMS%KLON,STREAM1D_NUM), ZAZIM(DIMS%KLON,STREAM1D_NUM)
INTEGER(KIND=JPIM) :: IID(DIMS%KLON,STREAM1D_NUM)
INTEGER(KIND=JPIM) :: IIT(DIMS%KLON,STREAM1D_NUM), IIM(DIMS%KLON,STREAM1D_NUM)
INTEGER(KIND=JPIM) :: IIS(DIMS%KLON,STREAM1D_NUM)
REAL(KIND=JPRB) :: ZEPSG(DIMS%KLON,STREAM1D_NUM)
INTEGER(KIND=JPIM) :: IISATID(DIMS%KLON,STREAM1D_NUM)
INTEGER(KIND=JPIM) :: IIFOV(DIMS%KLON,STREAM1D_NUM)
REAL(KIND=JPRB) :: ZRAIN_1D(DIMS%KLON,STREAM1D_NUM,MFLDS_1D)
REAL(KIND=JPRB) :: ZRAIN_1DDIAG(DIMS%KLON,STREAM1D_NUM,MFLDS_1DDIAG)
REAL(KIND=JPRB) :: ZRAIN_2DCHAN(DIMS%KLON,STREAM1D_NUM,NMAX_CHANNELS,MFLDS_2DCHAN)
REAL(KIND=JPRB) :: ZRAIN_2DLEV(DIMS%KLON,DIMS%KLEV,MFLDS_2DLEV)
REAL(KIND=JPRB) :: ZFPLCLPSL(DIMS%KLON,1:DIMS%KLEV), ZFPLCNPSN(DIMS%KLON,1:DIMS%KLEV)
REAL(KIND=JPRB) :: ZFPL1D(DIMS%KLON,1:DIMS%KLEV), ZFPI1D(DIMS%KLON,1:DIMS%KLEV)
REAL(KIND=JPRB) :: ZFPA1D(DIMS%KLON,1:DIMS%KLEV)

!*     Local arrays for SMOS L-band radiances assimilation
TYPE (SMOS_TB_TYPE) :: YL_SMOS_TB  (DIMS%KLON)

!*     Local arrays for rain radar assimilation
TYPE (GBRAD_RR_TYPE) :: YL_GBRAD_RR  (DIMS%KLON)

!*     Local arrays for rain gauge assimilation
TYPE (RAINGG_RR_TYPE) :: YL_RAINGG_RR  (DIMS%KLON)
TYPE (RAINGG_PHYS_TYPE) :: YL_RAINGG_PHYS (DIMS%KLON)
INTEGER(KIND=JPIM) :: IACCL, IACC

!*     Local arrays for level-1c SMOS radiances assimilation
INTEGER(KIND=JPIM) :: IPROM
REAL (KIND=JPRB), TARGET :: ZPHYSMOS_SM   (DIMS%KLON,DIMS%KLEVS)
REAL (KIND=JPRB), TARGET :: ZPHYSMOS_ST   (DIMS%KLON,DIMS%KLEVS)

TYPE (SMOS_PHYS_TYPE) :: YL_SMOS_PHYS (DIMS%KLON)

!*     Local arrays for rain radar assimilation
REAL (KIND=JPRB), TARGET :: ZPHYS2_P    (DIMS%KLON,DIMS%KLEV)
REAL (KIND=JPRB), TARGET :: ZPHYS2_PH   (DIMS%KLON,DIMS%KLEV+1)
REAL (KIND=JPRB), TARGET :: ZPHYS2_T    (DIMS%KLON,DIMS%KLEV)
REAL (KIND=JPRB), TARGET :: ZPHYS2_Q    (DIMS%KLON,DIMS%KLEV)

TYPE (GBRAD_PHYS_TYPE) :: YL_GBRAD_PHYS (DIMS%KLON)


REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB),ALLOCATABLE :: ZPRS1O(:,:),ZPRSF1O(:,:),ZSPD9(:,:)
REAL(KIND=JPRB) :: ZASR2(YDGEOMETRY%YRDIM%NPROMDLR,DIMS%KLEV)
REAL(KIND=JPRB) :: ZRSAH(YDGEOMETRY%YRDIM%NPROMDLR,0:DIMS%KLEV)

!--------  Load Balancing Start --------------
INTEGER(KIND=JPIM) :: IENDJ(JPHLP+1), ISTJ(JPHLP+1), IENDLOCAL, ISTLOCAL
INTEGER(KIND=JPIM) :: J, JJ, ISTREAM1D
!--------  Load Balancing End ----------------

!     ------------------------------------------------------------------

TYPE (DDH_SURF_TYPE)  :: ZDDHS
TYPE (FLUX_TYPE)   :: FLUX
TYPE (AUX_DIAG_TYPE) :: ZDIAG

#include "callpar.intfb.h"
#include "phys_arrays_ini.intfb.h"
#include "phys_arrays_fin.intfb.h"
#include "smos_screen.intfb.h"
#include "cumcoe.intfb.h"
#include "gnhdlrb.intfb.h"
#include "gpgeo.intfb.h"
#include "gphpre.intfb.h"
#include "gprcp.intfb.h"
#include "postphy_layer.intfb.h"
#include "onedvar_raintb.intfb.h"
#include "onedvar_raintb_snd.intfb.h"
#include "onedvar_raintb_rcv.intfb.h"
#include "onedvar_raintb_set.intfb.h"
#include "store_sekf_cv.intfb.h"
#include "store_traj_phys_layer.intfb.h"
#include "update_fields.intfb.h"
#include "gbrad_screen.intfb.h"
#include "gbrad_obsop.intfb.h"
#include "raingg_screen.intfb.h"
#include "raingg_obsop.intfb.h"
#include "cos_sza.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EC_PHYS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDSPGEOM=>YDGEOMETRY%YSPGEOM, YDCSGEOM=>YDGEOMETRY%YRCSGEOM, YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,  &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDHSLMER=>YDGEOMETRY%YRHSLMER,  &
 & YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDSTA=>YDGEOMETRY%YRSTA, YDSTADLR=>YDGEOMETRY%YRSTADLR,  &
 & YDVAB=>YDGEOMETRY%YRVAB, &
  & YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDVSLETA=>YDGEOMETRY%YRVSLETA, YDVSPLIP=>YDGEOMETRY%YRVSPLIP)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NDIMSLP=>YGFL%NDIMSLP, &
 & NERA40=>YGFL%NERA40, YA=>YGFL%YA, YERA40=>YGFL%YERA40, YI=>YGFL%YI, &
 & YL=>YGFL%YL, YO3=>YGFL%YO3, YQ=>YGFL%YQ, &
 & NPROMDLR=>YDDIM%NPROMDLR, &
 & LEGBRAD=>YREPHY%LEGBRAD, LERAINGG=>YREPHY%LERAINGG, &
 & LFPOS_EC_PHYS=>YREPHY%LFPOS_EC_PHYS, NPRACCL=>YREPHY%NPRACCL, &
 & LFPOS_ACC_RESET=>YREPHY%LFPOS_ACC_RESET, &
 & NATMFLX=>YREWCOU%NATMFLX, &
 & LWCOU=>YREWCOU%LWCOU, LWCUR=>YREWCOU%LWCUR, RMISSW=>YREWCOU%RMISSW, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & YT1=>YDGMV%YT1, &
 & LNCLIN=>YRNCL%LNCLIN, &
 & LENCLD2=>YRPHNC%LENCLD2, LETRAJP=>YRPHNC%LETRAJP, &
 & RCODECM=>YRERIP%RCODECM, RSIDECM=>YRERIP%RSIDECM, RCOVSRM=>YRERIP%RCOVSRM, &
 & RSIVSRM=>YRERIP%RSIVSRM, &
 & NSTART=>YRRIP%NSTART, RCODEC=>YRRIP%RCODEC, RCOVSR=>YRRIP%RCOVSR, &
 & RSIDEC=>YRRIP%RSIDEC, RSIVSR=>YRRIP%RSIVSR, TSTEP=>YRRIP%TSTEP, &
 & NVTEND=>YRSLPHY%NVTEND, &
 & YSD_VD=>YDSURF%YSD_VD, YSD_VF=>YDSURF%YSD_VF, YSD_VN=>YDSURF%YSD_VN, &
 & YSD_WW=>YDSURF%YSD_WW, YSP_OM=>YDSURF%YSP_OM, YSP_OMD=>YDSURF%YSP_OMD, &
 & YSP_RR=>YDSURF%YSP_RR, YSP_SB=>YDSURF%YSP_SB, YSP_SG=>YDSURF%YSP_SG, &
 & YSP_SL=>YDSURF%YSP_SL, YSP_X2D=>YDSURF%YSP_X2D, TSPHY=>YRPHY2%TSPHY)

!     ------------------------------------------------------------------

!*       1.1   INITIAL COMPUTATIONS

IF(NSTEP > 0) THEN
  LLFSTEP = .FALSE.
ELSE
  LLFSTEP = .TRUE.
ENDIF


IF(LFPOS_EC_PHYS) THEN
  LLMLPP = .TRUE.
ELSE
  LLMLPP = .FALSE.
ENDIF

IF(LFPOS_ACC_RESET) THEN
  LLACCRS = .TRUE.
ELSE
  LLACCRS = .FALSE.
ENDIF


I6BINLEN  = MAX(3600,INT(TSTEP))
IN6BINS   = 6*3600/I6BINLEN
I6BIN     = MOD(INT(( NSTEP   *TSTEP)/I6BINLEN),IN6BINS) + 1
I6PREVBIN = MOD(INT(((NSTEP-1)*TSTEP)/I6BINLEN),IN6BINS) + 1
LLRS6 = (I6BIN /= I6PREVBIN)

!Setup of phys space arrays
CALL PHYS_ARRAYS_INI(YDSURF,DIMS, PAUX, ZDDHS, ZDIAG, PSURF, PRAD, FLUX)
PAUX%PDELP => ZXYB9(:,:,YYTXYB%M_DELP)


!*       1.    Interface to global arrays.
!              ---------------------------

!*       1.6   SURFACE FIELDS FOR PHYSICS

IF(LLFSTEP .AND. .NOT. LTWOTL) THEN
  CALL GPPOPER('SET9TO0',YDSURF,PSP_SB=PSURF%PSP_SB,PSP_SG=PSURF%PSP_SG,PSP_SL=PSURF%PSP_SL,PSP_RR=PSURF%PSP_RR,&
  & PSP_OM=PSURF%PSP_OM,PSP_EP=PSURF%PSP_EP,PSP_X2=PSURF%PSP_X2)   !KPP
!KPP
!KPP
!KPP
!KPP
!KPP
ENDIF
IF(CDCONF == 'A'.OR.CDCONF == 'B')THEN
  CALL GPPOPER('SET1TO9',YDSURF,PSP_SB=PSURF%PSP_SB,PSP_SG=PSURF%PSP_SG,PSP_SL=PSURF%PSP_SL,PSP_RR=PSURF%PSP_RR,&
  & PSP_OM=PSURF%PSP_OM,PSP_EP=PSURF%PSP_EP,PSP_X2=PSURF%PSP_X2)   !KPP
!KPP
!KPP
!KPP
!KPP
!KPP
ELSE
  CALL GPPOPER('SET1TO0',YDSURF,PSP_SB=PSURF%PSP_SB,PSP_SG=PSURF%PSP_SG,PSP_SL=PSURF%PSP_SL,PSP_RR=PSURF%PSP_RR,&
  & PSP_OM=PSURF%PSP_OM,PSP_EP=PSURF%PSP_EP,PSP_X2=PSURF%PSP_X2)  !KPP
!KPP
!KPP
!KPP
!KPP
!KPP
ENDIF

IF (LLFSTEP) THEN
  DO JBIN=1,N6BINS
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMX2T6(JBIN)%MP) =   0.0_JPRB
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMN2T6(JBIN)%MP) = 999.0_JPRB
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%Y10FG6(JBIN)%MP) =   0.0_JPRB
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMXTPR6(JBIN)%MP) =   0.0_JPRB
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMNTPR6(JBIN)%MP) = 999.0_JPRB
  ENDDO
ELSEIF (LLRS6) THEN
  DO JBIN=N6BINS,2,-1
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMX2T6(JBIN)%MP) = PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMX2T6(JBIN-1)%MP)
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMN2T6(JBIN)%MP) = PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMN2T6(JBIN-1)%MP)
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%Y10FG6(JBIN)%MP) = PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%Y10FG6(JBIN-1)%MP)
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMXTPR6(JBIN)%MP)= PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMXTPR6(JBIN-1)%MP)
    PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMNTPR6(JBIN)%MP)= PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%YMNTPR6(JBIN-1)%MP)
  ENDDO
ENDIF

IF (NERA40 > 0) THEN
  IF (LLFSTEP) THEN
    DO JFLD=1,NERA40
      PGFL(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV,YERA40(JFLD)%MP)=0.0_JPRB
    ENDDO
  ENDIF
ENDIF

IF (NSTEP == NSTART) RACCPR3(DIMS%KIDIA:DIMS%KFDIA,1:NACCTOT,DIMS%KBL) = 0.0_JPRB

!     ------------------------------------------------------------------

!*       3.   PREPARE FOR PHYSICS  COMPUTATIONS
!             ---------------------------------

!*      3.1   Compute pressure

DO JROF=DIMS%KIDIA,DIMS%KFDIA
  PAUX%PAPRS (JROF,DIMS%KLEV) = EXP(PSPT9(JROF))
ENDDO

CALL GPHPRE(DIMS%KLON,DIMS%KLEV,DIMS%KIDIA,DIMS%KFDIA,YDVAB,PAUX%PAPRS,PXYB=ZXYB9,PRESF=PAUX%PAPRSF)

!*      3.3   Compute R, Cp 

CALL GPRCP(DIMS%KLON,DIMS%KIDIA,DIMS%KFDIA,DIMS%KLEV,PGFL=PGFL,KGFLTYP=9,PR=ZR9)

!*      3.4   Transform "presim" pressures into "prehyd" pressures
!             for input to the physics
!             (deep-layer NH equations in the dynamics, but physics keeps
!             the thin layer assumption and should see "prehyd" pressures
!             only). 

IF (LRWSDLR) THEN
  ALLOCATE(ZSPD9(DIMS%KLON,DIMS%KLEV))
  ! Ignore (provisionally) the NH effects in this calculation,
  ! because GMV attribute YPH9%MSPD is not ready for the time being.
  ! Normally, ZSPD9 should be <=> PGMV(.,.,YPH9%MSPD,IBL) in EC_PHYS_DRV.
  ZSPD9(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV)=0.0_JPRB
  ! Transform "presim" quantities into "prehyd" quantities.
  CALL GNHDLRB(YDGEOMETRY,DIMS%KLON,DIMS%KIDIA,DIMS%KFDIA,.TRUE.,PAUX%POROG,PTT9,ZR9,ZSPD9,&
   & PAUX%PAPRSF,PAUX%PAPRS,PAUX%PDELP,ZXYB9(1,1,YYTXYB%M_RDELP),ZXYB9(1,1,YYTXYB%M_LNPR),&
   & ZXYB9(1,1,YYTXYB%M_ALPH),PASR2=ZASR2,PRSAH=ZRSAH)
  DEALLOCATE(ZSPD9)
  ! PSPT9 should not be used from now on in the remaining part of EC_PHYS.
ENDIF

!*      3.5   Integrate Hydrostatics

! ky: this calculation is done according to the thin layer equations 
!     (LRWSDLR=F) in all cases.

DO JROF=DIMS%KIDIA,DIMS%KFDIA
  PAUX%PAPHI(JROF,DIMS%KLEV) = PAUX%POROG(JROF)
ENDDO

CALL GPGEO(DIMS%KLON,DIMS%KIDIA,DIMS%KFDIA,DIMS%KLEV,&
 & PAUX%PAPHI,PAUX%PAPHIF,PTT9,ZR9,ZXYB9(1,1,YYTXYB%M_LNPR),ZXYB9(1,1,YYTXYB%M_ALPH),&
 & YDGEOMETRY%YRVERT_GEOM)

DO JLEV=1,DIMS%KLEV
  DO JROF=DIMS%KIDIA,DIMS%KFDIA
    PAUX%PGEOM1(JROF,JLEV)=PAUX%PAPHIF(JROF,JLEV)-PAUX%PAPHI(JROF,DIMS%KLEV)
    PAUX%PGEOMH(JROF,JLEV)=PAUX%PAPHI(JROF,JLEV) -PAUX%PAPHI(JROF,DIMS%KLEV)
  ENDDO
ENDDO
DO JROF=DIMS%KIDIA,DIMS%KFDIA
  PAUX%PGEOMH(JROF,0)=PAUX%PAPHI(JROF,0)-PAUX%PAPHI(JROF,DIMS%KLEV)
ENDDO


!*      3.6   Astronomy.

! Solar zenith angle used each model timestep
CALL COS_SZA(DIMS%KIDIA, DIMS%KFDIA, YDDIM%NPROMA, PAUX%PGEMU,&
           & PAUX%PGELAM, .FALSE., PAUX%PMU0)

! Solar zenith angle used by the radiation scheme each radiation
! timestep - strictly this shouldn't be recalculated every model
! timestep
CALL COS_SZA(DIMS%KIDIA, DIMS%KFDIA, YDDIM%NPROMA, PAUX%PGEMU,&
           & PAUX%PGELAM, .TRUE., PAUX%PMU0M)


!*       3.7  ADIABATIC TENDENCIES AS INPUT FOR PHYSICS

DO JROF=DIMS%KIDIA,DIMS%KFDIA
  PAUX%PRS1(JROF,DIMS%KLEV) = EXP(PGMVT1S(JROF,YT1%MSP))
ENDDO
CALL GPHPRE(DIMS%KLON,DIMS%KLEV,DIMS%KIDIA,DIMS%KFDIA,YDVAB,PAUX%PRS1,PRESF=PAUX%PRSF1)

!*      3.8   Transform "presim" pressures into "prehyd" pressures
!             for input to the physics
!             We do the approximation that we can re-use the (a**2/r**2)*(g/G)
!             previously computed in ZASR2 (even if it is not computed
!             at the right instant) to avoid tricky calculations.
!             (if we want to use GNHDLRB, need to change the previous call
!             of GPPRE into GPPREH+GPXYB+GPPREF+GPRCP).

IF (LRWSDLR) THEN
  ALLOCATE(ZPRS1O(DIMS%KLON,0:DIMS%KLEV))
  ALLOCATE(ZPRSF1O(DIMS%KLON,DIMS%KLEV))
  ! Convert half level pressure:
  ZPRS1O(DIMS%KIDIA:DIMS%KFDIA,0)=PAUX%PRS1(DIMS%KIDIA:DIMS%KFDIA,0)
  DO JLEV=1,DIMS%KLEV
    DO JROF=DIMS%KIDIA,DIMS%KFDIA
      ZPRS1O(JROF,JLEV)=ZPRS1O(JROF,JLEV-1)+ZASR2(JROF,JLEV)* (&
       & PAUX%PRS1(JROF,JLEV)-PAUX%PRS1(JROF,JLEV-1))
    ENDDO
  ENDDO
  ! Convert full level pressure:
  DO JLEV=1,DIMS%KLEV 
    DO JROF=DIMS%KIDIA,DIMS%KFDIA
      ZPRSF1O(JROF,JLEV)=ZPRS1O(JROF,JLEV)+ZASR2(JROF,JLEV)* (&
       & PAUX%PRSF1(JROF,JLEV)-PAUX%PRS1(JROF,JLEV))
    ENDDO
  ENDDO
  ! Memory transfer:
  PAUX%PRS1(DIMS%KIDIA:DIMS%KFDIA,0:DIMS%KLEV)=ZPRS1O(DIMS%KIDIA:DIMS%KFDIA,0:DIMS%KLEV)
  PAUX%PRSF1(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV)=ZPRSF1O(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV)
  DEALLOCATE(ZPRS1O)
  DEALLOCATE(ZPRSF1O)
  ! PGMVT1S(.,YT1%MSP) should not be used from now on in the remaining part
  !  of EC_PHYS.
ENDIF

!     ------------------------------------------------------------------

!*       4.   CALL PHYSICS
!             -------------

!*     4.1  STORE THE MODEL TRAJECTORY AT T-DT

IF  (LTRAJSAVE .AND. LTRAJPHYS .AND. LETRAJP) THEN

  !*  Store trajectory rain accumulations (for rain gauge assimilation).
  IF (LERAINGG_ACTIVE) THEN
    DO IACC = 1, NACCTOT
      IF (NACCEND(IACC) == NSTEP) THEN
        DO IACCL = 1, NACCLX
          IF (KACCLT(IACC) == KACCL(IACCL)) EXIT
        ENDDO
        IF (IACCL <= NACCLX) THEN
          DO JROF = DIMS%KIDIA,DIMS%KFDIA
            PTRAJ_PHYS%RR2(JROF,IACCL) = RACCPR3(JROF,IACC,DIMS%KBL)
          ENDDO
        ENDIF
      ENDIF
    ENDDO
    IF (LPRTTRAJ.AND.PTRAJ_PHYS%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ STORE TRAJ_PHYS%RR2 in EC_PHYS'
  ENDIF

  CALL GSTATS(15,0)

  CALL STORE_TRAJ_PHYS_LAYER(YDGMV,YDSURF,DIMS,PUT9,PVT9,PTT9,PGFL,PAUX,PSPT9,PGMVT1,PGFLT1,PGMVT1S,&
    & PRAD, PSURF, PTRAJ_PHYS)
  IF (LPRTTRAJ.AND.PTRAJ_PHYS%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ STORE TRAJ_PHYS in EC_PHYS'

  CALL GSTATS(15,1)
ENDIF

!*     4.1b INITIALIZE CLOUD VARIABLES FOR CLOUDST

! There's no special reason this has to be done here,
! perhaps more ellegant would be to move it to EC_PHYS_DRV
IF (LENCLD2 .AND. LETRAJP .AND. (NSTEP == NSTART)) THEN
  IF (LNCLIN) THEN
    PTRAJ_PHYS%YA(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV) =&
       & PGFL(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV,YA%MP9_PH)
    PTRAJ_PHYS%YL(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV) =&
       & PGFL(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV,YL%MP9_PH)
    PTRAJ_PHYS%YI(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV) =&
       & PGFL(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV,YI%MP9_PH)
  ELSE
    PTRAJ_PHYS%YA(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV) = 0.0_JPRB
    PTRAJ_PHYS%YL(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV) = 0.0_JPRB
    PTRAJ_PHYS%YI(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV) = 0.0_JPRB
  ENDIF
  IF (LPRTTRAJ.AND.PTRAJ_PHYS%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ STORE INI STATE to TRAJ_PHYS in EC_PHYS'
ENDIF


! Other quantities
IF (YL%LACTIVE.AND.YI%LACTIVE) THEN
  DO JLEV=1,DIMS%KLEV
    DO JROF=DIMS%KIDIA,DIMS%KFDIA
      ZTENQD(JROF,JLEV) = -1._JPRB * (PGFLT1(JROF,JLEV,YQ%MP1) + PGFLT1(JROF,JLEV,YL%MP1) +&
                                    & PGFLT1(JROF,JLEV,YI%MP1))
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,DIMS%KLEV
    DO JROF=DIMS%KIDIA,DIMS%KFDIA
      ZTENQD(JROF,JLEV) = -1._JPRB * PGFLT1(JROF,JLEV,YQ%MP1) 
    ENDDO
  ENDDO
ENDIF

!Allocate derived types for SMOS
IF (LESMOS_ACTIVE .OR. LESMOS_SEKF) THEN
  DO IPROM=1,DIMS%KLON
     ALLOCATE(YL_SMOS_TB(IPROM) % SCREEN (0:NPOL_MAX-1,NANG_MAX))   
     ALLOCATE(YL_SMOS_TB(IPROM) % OBS    (0:NPOL_MAX-1,NANG_MAX))
     ALLOCATE(YL_SMOS_TB(IPROM) % ANG    (0:NPOL_MAX-1,NANG_MAX))
     ALLOCATE(YL_SMOS_TB(IPROM) % FAR    (0:NPOL_MAX-1,NANG_MAX))
     ALLOCATE(YL_SMOS_TB(IPROM) % GEO    (0:NPOL_MAX-1,NANG_MAX))
     ALLOCATE(YL_SMOS_TB(IPROM) % FW     (0:NPOL_MAX-1,NANG_MAX))
     ALLOCATE(YL_SMOS_TB(IPROM) % OERR)   
     ALLOCATE(YL_SMOS_TB(IPROM) % BIAS)   
  ENDDO
ENDIF

!* Obs. input and initialisations for CMEM forward operator     
IF (LESMOS_ACTIVE .OR. LESMOS_SEKF) THEN
  DO IPOL = 0, NPOL_MAX-1
   DO IANG = 1, NANG_MAX
    DO JROF = DIMS%KSTGLO, MIN (DIMS%KSTGLO-1+DIMS%KLON,NGPTOT)
      YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % SCREEN (IPOL,IANG) = KSMOS_BUF     (JROF,IPOL,IANG)
      YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % OBS    (IPOL,IANG) = PSMOS_OBS_BUF (JROF,IPOL,IANG)
      YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % ANG    (IPOL,IANG) = PSMOS_ANGLE   (JROF,IPOL,IANG)  
      YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % FAR    (IPOL,IANG) = PSMOS_FARAD   (JROF,IPOL,IANG)
      YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % GEO    (IPOL,IANG) = PSMOS_GEOMET  (JROF,IPOL,IANG)
      YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % FW     (IPOL,IANG) = 0.0_JPRB
      YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % OERR          = 0.0_JPRB
      YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % BIAS          = 0.0_JPRB
    ENDDO
   ENDDO
  ENDDO
ENDIF

!* Obs. input and initialisations for rain radar forward operator     
IF (LEGBRAD_ACTIVE) THEN
  DO JROF = DIMS%KIDIA, DIMS%KFDIA
    YL_GBRAD_RR (JROF) % SCREEN = KGBRAD_BUF (JROF)
    YL_GBRAD_RR (JROF) % OBS = PGBRAD_OBS_BUF(JROF)
    YL_GBRAD_RR (JROF) % FW = 0.0_JPRB
    YL_GBRAD_RR (JROF) % TL = 0.0_JPRB
    YL_GBRAD_RR (JROF) % AD = 0.0_JPRB
  ENDDO
ENDIF

!* Obs. input and initialisations for rain gauge forward operator     
IF (LERAINGG_ACTIVE) THEN
  DO IACCL = 1, NACCLX
    DO JROF = DIMS%KSTGLO, MIN (DIMS%KSTGLO-1+DIMS%KLON,NGPTOT)
      YL_RAINGG_RR (JROF-DIMS%KSTGLO+1) % SCREEN (IACCL) = KRAINGG_BUF (JROF,IACCL)
      YL_RAINGG_RR (JROF-DIMS%KSTGLO+1) % OBS (IACCL) = PRAINGG_OBS_BUF (JROF,IACCL)
      YL_RAINGG_RR (JROF-DIMS%KSTGLO+1) % FW (IACCL) = 0.0_JPRB
      YL_RAINGG_RR (JROF-DIMS%KSTGLO+1) % TL (IACCL) = 0.0_JPRB
      YL_RAINGG_RR (JROF-DIMS%KSTGLO+1) % AD (IACCL) = 0.0_JPRB
    ENDDO
  ENDDO
ENDIF

! Total physics tendencies for ERA40
IF (NERA40 > 0) THEN
  ! First step: store the tendencies from dynamics (only)
  CALL UPDATE_FIELDS(2,DIMS%KIDIA, DIMS%KFDIA, DIMS%KLON, DIMS%KLEV,&
    & PI1=PGMVT1(:,:,YT1%MT), PO1=ZTENDDT,&
    & PI2=PGFLT1(:,:,YQ%MP1), PO2=ZTENDDQ,&
    & PI3=PGMVT1(:,:,YT1%MU), PO3=ZTENDDU,&
    & PI4=PGMVT1(:,:,YT1%MV), PO4=ZTENDDV )
ENDIF

! -------------------------------------------------------------------------------------

!*     4.2  CALL ECMWF PHYSICS

CALL CALLPAR(YDGEOMETRY,YDGMV,YDSURF,DIMS,&
 & PAUX, PRAD, FLUX, ZDIAG, PSURF, ZDDHS,&
 ! - Quantities of current timestep
 & PUT9 ,PVT9 ,PTT9, PGFL,&
 ! Stochastics physics, cellular automata, SL physics quantities
 & PPERT, PPERT2, PSLPHY9,&
 ! - UPDATED TENDENCIES
 & PGMVT1, PGFLT1,&
 ! Stored quantities
 & PSAVTEND, PGFLSLP&
& )


! ----------------------------------------------------------------------------------------

!- accumulated clear-sky fluxes for full budget
!- extra radiation diagnostics for ERA-40
!-- accumulated clear-sky and total SW and LW heating rates

IF (NERA40 > 0) THEN

  CALL UPDATE_FIELDS(1,DIMS%KIDIA,DIMS%KFDIA,DIMS%KLON,DIMS%KLEV,&
   & PTA1=PRAD%PHRSW, PO1=PGFL(:,:,YERA40(1)%MP),&
   & PTA2=PRAD%PHRLW, PO2=PGFL(:,:,YERA40(2)%MP),&
   & PTA3=PRAD%PHRSC, PO3=PGFL(:,:,YERA40(3)%MP),&
   & PTA4=PRAD%PHRLC, PO4=PGFL(:,:,YERA40(4)%MP))

 ! 1-4 Convection, 5 Cloud Scheme (3D-precip), 6 Turbulent Diffusion
  !  Convection is updated globaly (no need of masking by LLCUM) to speed up the execution
  DO JK=1,DIMS%KLEV
    DO JL=DIMS%KIDIA,DIMS%KFDIA
      ZPREC(JL,JK)=FLUX%PFPLCL(JL,JK)+FLUX%PFPLCN(JL,JK)+FLUX%PFPLSL(JL,JK)+FLUX%PFPLSN(JL,JK)
    ENDDO
  ENDDO
  CALL UPDATE_FIELDS(1,DIMS%KIDIA,DIMS%KFDIA,DIMS%KLON,DIMS%KLEV,&
   & PTA1=ZDIAG%PMFU,        PO1=PGFL(:,:,YERA40(5)%MP),&
   & PTA2=ZDIAG%PMFD,        PO2=PGFL(:,:,YERA40(6)%MP),&
   & PTA3=ZDIAG%PMFUDE_RATE, PO3=PGFL(:,:,YERA40(7)%MP),&
   & PTA4=ZDIAG%PMFDDE_RATE, PO4=PGFL(:,:,YERA40(8)%MP),&
   & PTA5=ZPREC,             PO5=PGFL(:,:,YERA40(9)%MP),&
   & PTA6=ZDIAG%PKH_VDF,     PO6=PGFL(:,:,YERA40(10)%MP) )

  ! Total physics tendencies for ERA40
  ! Second step: add the cumulated tendencies from both dynamics and physics
  CALL UPDATE_FIELDS(1,DIMS%KIDIA, DIMS%KFDIA, DIMS%KLON, DIMS%KLEV,&
    & PTA1=PGMVT1(:,:,YT1%MT), PTS1=ZTENDDT, PO1=PGFL(:,:,YERA40(11)%MP),&
    & PTA2=PGFLT1(:,:,YQ%MP1), PTS2=ZTENDDQ, PO2=PGFL(:,:,YERA40(12)%MP),&
    & PTA3=PGMVT1(:,:,YT1%MU), PTS3=ZTENDDU, PO3=PGFL(:,:,YERA40(13)%MP),&
    & PTA4=PGMVT1(:,:,YT1%MV), PTS4=ZTENDDV, PO4=PGFL(:,:,YERA40(14)%MP) )

ENDIF
! ---------------------------------------------------------------------------------------

!*      xxx. PSEUDO-L1C SMOS RADIANCES MONITORING AND/OR ASSIMILATION IN SEKF

IF ((LSCREEN.AND.LESMOS_ACTIVE) .OR. LESMOS_SEKF) THEN
  
  DO JL = DIMS%KIDIA, DIMS%KFDIA

    YL_SMOS_PHYS (JL) % NLEVELSUR = DIMS%KLEVS
    YL_SMOS_PHYS (JL) % SM    => ZPHYSMOS_SM   (JL,:)
    YL_SMOS_PHYS (JL) % ST    => ZPHYSMOS_ST   (JL,:)

    YL_SMOS_PHYS (JL) % SM  (1:DIMS%KLEVS)  = PSURF%PSP_SB(JL,1:DIMS%KLEVS,YSP_SB%YQ%MP9)
    YL_SMOS_PHYS (JL) % ST  (1:DIMS%KLEVS)  = PSURF%PSP_SB(JL,1:DIMS%KLEVS,YSP_SB%YT%MP9) 

    YL_SMOS_PHYS (JL) % SKT   = PSURF%PSP_RR(JL,YSP_RR%YT%MP9)
    YL_SMOS_PHYS (JL) % T2M   = PSURF%PSD_VD(JL,YSD_VD%Y2T%MP)
    YL_SMOS_PHYS (JL) % TLK   = PSURF%PSP_SL(JL,YSP_SL%YLMLT%MP9)
    YL_SMOS_PHYS (JL) % SNDT  = PSURF%PSP_SG(JL,YSP_SG%YR%MP9)
    YL_SMOS_PHYS (JL) % SNDP  = PSURF%PSP_SG(JL,YSP_SG%YF%MP9) / PSURF%PSP_SG(JL,YSP_SG%YR%MP9)
    YL_SMOS_PHYS (JL) % LAIH  = PSURF%PLAIH (JL)
    YL_SMOS_PHYS (JL) % LAIL  = PSURF%PLAIL (JL)
    YL_SMOS_PHYS (JL) % FCH   = PSURF%PCVH  (JL)
    YL_SMOS_PHYS (JL) % FCL   = PSURF%PCVL  (JL)
    YL_SMOS_PHYS (JL) % VEGTH = PSURF%ITVH  (JL)
    YL_SMOS_PHYS (JL) % VEGTL = PSURF%ITVL  (JL)

    YL_SMOS_PHYS (JL) % OR    = PAUX%PAPHI (JL,DIMS%KLEV)
    YL_SMOS_PHYS (JL) % LSM   = PSURF%PSD_VF(JL,YSD_VF%YLSM%MP)
    YL_SMOS_PHYS (JL) % STP   = PSURF%ISOTY (JL)
  ENDDO

  !* Screening incl. forward operator
  CALL SMOS_SCREEN (DIMS%KIDIA, DIMS%KFDIA, DIMS%KLON, DIMS%KLEVS, YL_SMOS_PHYS, YL_SMOS_TB)

ENDIF
! ---------------------------------------------------------------------------------------

!*      xxx. ASSIMILATION OF ACCUMULATED RADAR RAIN OBSERVATIONS

IF (LEGBRAD) THEN

  ! Reset precipitation accumulation to zero at first time step 
  ! of accumulation period
  IF (MOD(NSTEP*NINT(TSPHY),NPRACCL) == 0) PSURF%PSD_VN(DIMS%KIDIA:DIMS%KFDIA,YSD_VN%YACCPR%MP) = 0.0_JPRB

  ! Update precipitation accumulation (mm)
  DO JL = DIMS%KIDIA, DIMS%KFDIA
    PSURF%PSD_VN(JL,YSD_VN%YACCPR%MP) = PSURF%PSD_VN(JL,YSD_VN%YACCPR%MP) + TSPHY * (&
             & FLUX%PFPLCL (JL,DIMS%KLEV) + FLUX%PFPLSL (JL,DIMS%KLEV)&
             & + FLUX%PFPLCN (JL,DIMS%KLEV) + FLUX%PFPLSN (JL,DIMS%KLEV))
  ENDDO
ENDIF

! This is only run at the end of each precipitation accumulation period
IF (LEGBRAD_ACTIVE) THEN

  DO JL = DIMS%KIDIA, DIMS%KFDIA
    YL_GBRAD_PHYS (JL) % NLEVELS   = DIMS%KLEV
    YL_GBRAD_PHYS (JL) % NPROFILES = DIMS%KLON       

    YL_GBRAD_PHYS (JL) % P   => ZPHYS2_P   (JL,:)
    YL_GBRAD_PHYS (JL) % PH  => ZPHYS2_PH  (JL,:)
    YL_GBRAD_PHYS (JL) % T   => ZPHYS2_T   (JL,:)
    YL_GBRAD_PHYS (JL) % Q   => ZPHYS2_Q   (JL,:)

    YL_GBRAD_PHYS (JL) % P   (1:DIMS%KLEV)   = PAUX%PAPRSF (JL,1:DIMS%KLEV)  
    YL_GBRAD_PHYS (JL) % PH  (1:DIMS%KLEV+1) = PAUX%PAPRS  (JL,0:DIMS%KLEV)
    YL_GBRAD_PHYS (JL) % T   (1:DIMS%KLEV)   = PTT9        (JL,1:DIMS%KLEV)
    YL_GBRAD_PHYS (JL) % Q   (1:DIMS%KLEV)   = PGFL        (JL,1:DIMS%KLEV,YQ%MP9_PH)

    YL_GBRAD_PHYS (JL) % PRECS = PSURF%PSD_VN(JL,YSD_VN%YACCPR%MP)

    YL_GBRAD_PHYS (JL) % T2M  = PSURF%PSD_VD(JL,YSD_VD%Y2T%MP)
    YL_GBRAD_PHYS (JL) % LSM  = PSURF%PSD_VF(JL,YSD_VF%YLSM%MP)
    YL_GBRAD_PHYS (JL) % SDO  = PSURF%PHSTD (JL)

    YL_GBRAD_PHYS (JL) % SLAT = PAUX%PGEMU (JL)
    YL_GBRAD_PHYS (JL) % SLON = PAUX%PSLON (JL)
    YL_GBRAD_PHYS (JL) % CLON = PAUX%PCLON (JL)
  ENDDO

  !* Screening incl. forward operator
  IF (LSCREEN) THEN
    CALL GBRAD_SCREEN (DIMS%KIDIA, DIMS%KFDIA, DIMS%KLON, DIMS%KLEV, YL_GBRAD_PHYS, YL_GBRAD_RR)
  ELSE
    !* Forward operator only for updates
    CALL GBRAD_OBSOP  (DIMS%KIDIA, DIMS%KFDIA, DIMS%KLON, DIMS%KLEV, YL_GBRAD_PHYS, YL_GBRAD_RR)
  ENDIF

ENDIF

! ---------------------------------------------------------------------------------------

!*     xxx. ASSIMILATION OF ACCUMULATED RAIN GAUGE OBSERVATIONS

IF (LERAINGG) THEN
! Update all precipitation accumulations that encompass current time step (mm).
  DO IACC = 1, NACCTOT
    IF (NSTEP >= NACCST(IACC) .AND. NSTEP <= NACCEND(IACC)) THEN
      DO JL = DIMS%KIDIA, DIMS%KFDIA
        RACCPR3(JL,IACC,DIMS%KBL) = RACCPR3(JL,IACC,DIMS%KBL) + TSPHY * (&
                       & FLUX%PFPLCL (JL,DIMS%KLEV) + FLUX%PFPLSL (JL,DIMS%KLEV)&
                       & + FLUX%PFPLCN (JL,DIMS%KLEV) + FLUX%PFPLSN (JL,DIMS%KLEV))
      ENDDO
    ENDIF
  ENDDO
ENDIF

IF (LERAINGG_ACTIVE) THEN
! This is only run at each round hour

  DO JL = DIMS%KIDIA, DIMS%KFDIA
     YL_RAINGG_PHYS (JL) % T2M  = PSURF%PSD_VD(JL,YSD_VD%Y2T%MP)
     YL_RAINGG_PHYS (JL) % LSM  = PSURF%PSD_VF(JL,YSD_VF%YLSM%MP)
     YL_RAINGG_PHYS (JL) % SDO  = PSURF%PHSTD (JL)
!LLL     
!LLL     YL_RAINGG_PHYS (JL) % SLAT = PAUX%PGEMU (JL)
!LLL     YL_RAINGG_PHYS (JL) % SLON = PAUX%PSLON (JL)
!LLL     YL_RAINGG_PHYS (JL) % CLON = PAUX%PCLON (JL)
  ENDDO

  DO JL = DIMS%KIDIA, DIMS%KFDIA
    YL_RAINGG_PHYS (JL) % PRECS (:) = -1.0_JPRB
  ENDDO

! Select all accumulations ending at current time step
  IACCL = 0
  DO IACC = 1, NACCTOT
    IF (NSTEP == NACCEND(IACC) .AND. ((&
     & NSTEP+1)*TSPHY - KACCLT(IACC)*3600._JPRB) >= 0.0_JPRB) THEN
      IACCL = IACCL + 1
      DO JL = DIMS%KIDIA, DIMS%KFDIA
        YL_RAINGG_PHYS (JL) % PRECS (IACCL) = RACCPR3(JL,IACC,DIMS%KBL)
      ENDDO
    ENDIF
  ENDDO

  IF (LSCREEN) THEN
    CALL RAINGG_SCREEN (DIMS%KIDIA, DIMS%KFDIA, DIMS%KLON, DIMS%KLEV, YL_RAINGG_PHYS, YL_RAINGG_RR)
!* Forward operator only for updates
  ELSE
    CALL RAINGG_OBSOP  (DIMS%KIDIA, DIMS%KFDIA, DIMS%KLON, DIMS%KLEV, YL_RAINGG_PHYS, YL_RAINGG_RR)
  ENDIF

ENDIF

! ---------------------------------------------------------------------------------------

!*  Ouput from CMEM forward operator
IF (LESMOS_ACTIVE .OR. LESMOS_SEKF) THEN
  DO IPOL = 0, NPOL_MAX-1
   DO IANG = 1, NANG_MAX
    DO JROF = DIMS%KSTGLO, MIN (DIMS%KSTGLO-1+DIMS%KLON,NGPTOT)
      KSMOS_BUF (JROF,IPOL,IANG) = YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % SCREEN (IPOL,IANG)
      !IF ( .NOT. BTEST( KSMOS_BUF (JROF,IPOL,IANG), SMOS_NO_OBS ) ) THEN
      IF (BTEST( KSMOS_BUF (JROF,IPOL,IANG), SMOS_USE ) .OR.&
        & BTEST( KSMOS_BUF (JROF,IPOL,IANG), SMOS_SEA) ) THEN
        PSMOS_TB_BUF (JROF,IPOL,IANG) = YL_SMOS_TB (JROF-DIMS%KSTGLO+1) % FW (IPOL,IANG)   
      ELSE
        PSMOS_TB_BUF (JROF,IPOL,IANG) = RMDI 
      ENDIF
    ENDDO
   ENDDO
  ENDDO
ELSE
  ! Send RMDI values to Store SEKF if SMOS not used
  PSMOS_TB_BUF (:,:,:) = RMDI
ENDIF ! LESMOS_ACTIVE OR LESMOS_SEKF

IF (LESMOS_ACTIVE .OR. LESMOS_SEKF) THEN
  DO IPROM=1,DIMS%KLON
    DEALLOCATE(YL_SMOS_TB(IPROM) % SCREEN) 
    DEALLOCATE(YL_SMOS_TB(IPROM) % OBS)   
    DEALLOCATE(YL_SMOS_TB(IPROM) % ANG)  
    DEALLOCATE(YL_SMOS_TB(IPROM) % FAR) 
    DEALLOCATE(YL_SMOS_TB(IPROM) % GEO) 
    DEALLOCATE(YL_SMOS_TB(IPROM) % FW)   
    DEALLOCATE(YL_SMOS_TB(IPROM) % OERR)
    DEALLOCATE(YL_SMOS_TB(IPROM) % BIAS)
  ENDDO
ENDIF

!*  Ouput from rain radar forward operator
IF (LEGBRAD_ACTIVE) THEN
    DO JROF = DIMS%KIDIA, DIMS%KFDIA
      KGBRAD_BUF (JROF) = YL_GBRAD_RR (JROF) % SCREEN
    
      IF ( .NOT. BTEST( KGBRAD_BUF (JROF), GBRAD_NO_OBS ) ) THEN
        PGBRAD_RR_BUF    (JROF) = YL_GBRAD_RR (JROF) % FW   
      ENDIF
  ENDDO
ENDIF ! LEGBRAD_ACTIVE

!*  Ouput from rain gauge forward operator
IF (LERAINGG_ACTIVE) THEN
  DO IACCL = 1, NACCLX
    DO JROF = DIMS%KSTGLO, MIN (DIMS%KSTGLO-1+DIMS%KLON,NGPTOT)
      KRAINGG_BUF (JROF,IACCL) = YL_RAINGG_RR (JROF-DIMS%KSTGLO+1) % SCREEN (IACCL)
    
      IF ( .NOT. BTEST( KRAINGG_BUF (JROF,IACCL), RAINGG_NO_OBS ) ) THEN
        PRAINGG_RR_BUF (JROF,IACCL) = YL_RAINGG_RR (JROF-DIMS%KSTGLO+1) % FW (IACCL) 
      ENDIF
    ENDDO
  ENDDO
ENDIF ! LERAINGG_ACTIVE


IF(LERAIN_ACTIVE)THEN

  DO JROF=DIMS%KSTGLO,MIN(DIMS%KSTGLO-1+DIMS%KLON,NGPTOT)
  
    JROF_ONED = JROF-DIMS%KSTGLO+1
    
    ZEANG   (JROF_ONED,1:STREAM1D_NUM) = MIZEN_GP(JROF,1:STREAM1D_NUM)
    ZAZIM   (JROF_ONED,1:STREAM1D_NUM) = MIAZI_GP(JROF,1:STREAM1D_NUM)
    IISATID (JROF_ONED,1:STREAM1D_NUM) = MISATID_GP(JROF,1:STREAM1D_NUM)
    IIFOV   (JROF_ONED,1:STREAM1D_NUM) = MIFOV_GP(JROF,1:STREAM1D_NUM)
        
    ZRAIN_2DCHAN(JROF_ONED,1:STREAM1D_NUM,1:NMAX_CHANNELS,M_TB_OB)=&
        & RAIN_2DCHAN_GP(JROF,1:STREAM1D_NUM,1:NMAX_CHANNELS,M_TB_OB)
    
  ENDDO

  DO ISTREAM1D=1,STREAM1D_NUM
  
    ZRAIN_1D(DIMS%KIDIA:DIMS%KFDIA,ISTREAM1D,M_U10_FG)=PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%Y10U%MP )
    ZRAIN_1D(DIMS%KIDIA:DIMS%KFDIA,ISTREAM1D,M_V10_FG)=PSURF%PSD_VD(DIMS%KIDIA:DIMS%KFDIA,YSD_VD%Y10V%MP )

    ZRAIN_1D(DIMS%KIDIA:DIMS%KFDIA,ISTREAM1D,M_P0)=PAUX%PAPRSF(DIMS%KIDIA:DIMS%KFDIA,DIMS%KLEV)
    ZRAIN_1D(DIMS%KIDIA:DIMS%KFDIA,ISTREAM1D,M_T0)=PSURF%PSP_RR(DIMS%KIDIA:DIMS%KFDIA,YSP_RR%YT%MP9 )

  ENDDO
  
  ! Multiple sensors: There is deliberately no sensor dependency here because
  ! the corresponding outputs from onedvar_raintb.F90 are never used.
  ZRAIN_2DLEV(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV,M_T_FG) = PTT9(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV)
  ZRAIN_2DLEV(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV,M_Q_FG) = PGFL(DIMS%KIDIA:DIMS%KFDIA,1:DIMS%KLEV,YQ%MP9)
  
  DO JLEV=1,DIMS%KLEV
    DO JROF=DIMS%KIDIA,DIMS%KFDIA
    
      ! Rain/snow flux (combined convective and LSP) averaged to full levels 
      ZFPLCLPSL(JROF,JLEV)= 0.5_JPRB * ( FLUX%PFPLCL(JROF,JLEV-1) +&
        & FLUX%PFPLSL(JROF,JLEV-1) + FLUX%PFPLCL(JROF,JLEV) + FLUX%PFPLSL(JROF,JLEV))
      ZFPLCNPSN(JROF,JLEV)= 0.5_JPRB * ( FLUX%PFPLCN(JROF,JLEV-1) +&
        & FLUX%PFPLSN(JROF,JLEV-1) + FLUX%PFPLCN(JROF,JLEV) + FLUX%PFPLSN(JROF,JLEV))
        
      ! Cloud amounts after this timestep's moist physics
      ZFPL1D(JROF,JLEV) = PGFL(JROF,JLEV,YL%MP9_PH) + PGFLT1(JROF,JLEV,YL%MP1)*TSTEP
      IF ( ZFPL1D(JROF,JLEV) < 0.0_JPRB ) ZFPL1D(JROF,JLEV) = 0.0_JPRB  

      ZFPI1D(JROF,JLEV) = PGFL(JROF,JLEV,YI%MP9_PH) + PGFLT1(JROF,JLEV,YI%MP1)*TSTEP
      IF ( ZFPI1D(JROF,JLEV) < 0.0_JPRB ) ZFPI1D(JROF,JLEV) = 0.0_JPRB  

      ZFPA1D(JROF,JLEV) = PGFL(JROF,JLEV,YA%MP9_PH) + PGFLT1(JROF,JLEV,YA%MP1)*TSTEP
      IF ( ZFPA1D(JROF,JLEV) < 0.0_JPRB ) ZFPI1D(JROF,JLEV) = 0.0_JPRB  
   
    ENDDO
  ENDDO

  IID = -1
  ZRAIN_1DDIAG(:,:,:) = 0.0_JPRB

  ISTJ(1)=DIMS%KIDIA
  IENDJ(1)=DIMS%KFDIA

  !------------Load Balancing Start ------------------------
  IF(LDRAIN_LB .AND. CLPROC == 'M' .AND. KHLPRDY(1) > 0) THEN
  
    !--- MASTER: Set observation distribution to Helpers----
    CALL ONEDVAR_RAINTB_SET(&
    & YDGEOMETRY%YRDIM,ZRAIN_2DCHAN(:,:,:,M_TB_OB),&! OBSERVATIONS
    & PAUX%PGEMU                    ,&!SINE OF LATITUDE
    & PSURF%PSD_VF(:,YSD_VF%YCI%MP)  ,&!SEA-ICE MASK
    & PSURF%PSD_VF(:,YSD_VF%YLSM%MP) ,&!LAND/SEA MASK
    & ZRAIN_1D(:,1,M_T0)         ,&!SKIN TEMPERATURE 
    & DIMS%KIDIA, DIMS%KFDIA, ISTJ, IENDJ, KHLPRDY, IISATID)
    !-- MASTER: Send Part DIMS%KLON to Helper----
    DO ISTREAM1D=1,STREAM1D_NUM
      IF (STREAM1D_MODE(ISTREAM1D) == STREAM1D_ACTIVE) THEN
        JJ=1
        DO J=1,ICOPROCS(1)
          IF(KHLPRDY(J+1) > 0)THEN
            JJ=JJ+1
            IF(IENDJ(JJ) /= 0) THEN
              CALL ONEDVAR_RAINTB_SND(&
               & YDGEOMETRY,ISTJ(JJ),IENDJ(JJ),STREAM1D_MODE(ISTREAM1D),ICOPROCS(J+1),KT,&
               & ZRAIN_2DLEV(:,:,M_T_FG) ,&!TEMPERATURE
               & ZRAIN_2DLEV(:,:,M_Q_FG) ,&!HUMIDITY
               & ZDIAG%PZTENT            ,&!TENDENCY BEFORE CONVECTION
               & ZDIAG%PZTENQ            ,&!TENDENCY BEFORE CONVECTION
               & ZFPLCLPSL        ,&!PRECIPITATION AS RAIN ZFPLCL+ ZFPLSL
               & ZFPLCNPSN        ,&!PRECIPITATION AS SNOW ZFPLCN+ ZFPLSN
               & ZFPA1D           ,&!CLOUD FRACTION
               & ZFPL1D           ,&!CLOUD LIQUID WATER CONTENT
               & ZFPI1D           ,&!CLOUD ICE WATER CONTENT
               & PSURF%PSD_VD(:,YSD_VD%Y2T%MP) ,&!TEMPERATURE AT 2 METERS
               & PSURF%PQCFL            ,&!SPECIFIC HUMIDITY AT 2 METERS
               & PSURF%PSD_VD(:,YSD_VD%Y2D%MP) ,&!DEW POINT TEMPERATURE AT 2 METERS
               & ZDIAG%PUSTRG           ,&!GRAVITY WAVE DRAG SURFACE U-STRESS
               & ZDIAG%PVSTRG           ,&!GRAVITY WAVE DRAG SURFACE V-STRESS
               & ZRAIN_1D(:,ISTREAM1D,M_U10_FG) ,&!U-COMPONENT OF WIND AT 10 METERS
               & ZRAIN_1D(:,ISTREAM1D,M_V10_FG) ,&!V-COMPONENT OF WIND AT 10 METERS
               & FLUX%PDIFTS(:,DIMS%KLEV) ,&!SURFACE SENSIBLE HEAT FLUX
               & FLUX%PDIFTQ(:,DIMS%KLEV) ,&!SURFACE MOISTURE FLUX
               & PSURF%PSD_VF(:,YSD_VF%YCI%MP)     ,&!SEA-ICE MASK
               & PSURF%PSD_VF(:,YSD_VF%YLSM%MP)    ,&!LAND/SEA MASK
               & ZRAIN_1D(:,ISTREAM1D,M_P0) ,&!PRESSURE AT SURFACE
               & ZRAIN_1D(:,ISTREAM1D,M_T0) ,&!SKIN TEMPERATURE
               & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_OB)  ,&!OBSERVATIONS
               & PAUX%PGEMU            ,&!SINE OF LATITUDE
               & PAUX%PCLON            ,&!COSINE OF LONGITUDE
               & PAUX%PSLON            ,&!SINE OF LONGITUDE
               & IISATID(:,ISTREAM1D),&!SAT-ID
               & IIFOV(:,ISTREAM1D) ,&!FOV
               & ZEANG(:,ISTREAM1D) )   !ZENITH ANGLE
!ZENITH ANGLE
!ZENITH ANGLE
!ZENITH ANGLE
!ZENITH ANGLE
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDDO
  ENDIF 


!------------ Load Balancing End ---------------------
  DO ISTREAM1D=1,STREAM1D_NUM
  
    IF (STREAM1D_MODE(ISTREAM1D) == STREAM1D_ACTIVE) THEN  
      ! Active stream: load-balancing has dealt with the other profiles
      ISTLOCAL = ISTJ(1) 
      IENDLOCAL = IENDJ(1) 
    ELSE
      ! Passive stream: process all profiles locally
      ISTLOCAL = DIMS%KIDIA 
      IENDLOCAL = DIMS%KFDIA 
    ENDIF
    
    CALL ONEDVAR_RAINTB(&
       & YDGEOMETRY,ISTLOCAL,IENDLOCAL,&
       & STREAM1D_MODE(ISTREAM1D),&
       & ZRAIN_2DLEV(:,:,M_T_FG) ,&!TEMPERATURE
       & ZRAIN_2DLEV(:,:,M_Q_FG) ,&!HUMIDITY
       & ZDIAG%PZTENT            ,&!TENDENCY BEFORE CONVECTION
       & ZDIAG%PZTENQ            ,&!TENDENCY BEFORE CONVECTION
       & ZFPLCLPSL        ,&!PRECIPITATION AS RAIN ZFPLCL+ ZFPLSL
       & ZFPLCNPSN        ,&!PRECIPITATION AS SNOW ZFPLCN+ ZFPLSN
       & ZFPA1D           ,&!CLOUD FRACTION
       & ZFPL1D           ,&!CLOUD LIQUID WATER CONTENT
       & ZFPI1D           ,&!CLOUD ICE WATER CONTENT
       & PSURF%PSD_VD(:,YSD_VD%Y2T%MP) ,&!TEMPERATURE AT 2 METERS
       & PSURF%PQCFL            ,&!SPECIFIC HUMIDITY AT 2 METERS
       & PSURF%PSD_VD(:,YSD_VD%Y2D%MP) ,&!DEW POINT TEMPERATURE AT 2 METERS
       & ZDIAG%PUSTRG           ,&!GRAVITY WAVE DRAG SURFACE U-STRESS
       & ZDIAG%PVSTRG           ,&!GRAVITY WAVE DRAG SURFACE V-STRESS
       & ZRAIN_1D(:,ISTREAM1D,M_U10_FG) ,&!U-COMPONENT OF WIND AT 10 METERS
       & ZRAIN_1D(:,ISTREAM1D,M_V10_FG) ,&!V-COMPONENT OF WIND AT 10 METERS
       & FLUX%PDIFTS(:,DIMS%KLEV) ,&!SURFACE SENSIBLE HEAT FLUX
       & FLUX%PDIFTQ(:,DIMS%KLEV) ,&!SURFACE MOISTURE FLUX
       & PSURF%PSD_VF(:,YSD_VF%YCI%MP)     ,&!SEA-ICE MASK
       & PSURF%PSD_VF(:,YSD_VF%YLSM%MP)    ,&!LAND/SEA MASK
       & ZRAIN_1D(:,ISTREAM1D,M_P0) ,&!PRESSURE AT SURFACE
       & ZRAIN_1D(:,ISTREAM1D,M_T0) ,&!SKIN TEMPERATURE
       & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_OB)  ,&!OBSERVATIONS
       & PAUX%PGEMU            ,&!SINE OF LATITUDE
       & PAUX%PCLON            ,&!COSINE OF LONGITUDE
       & PAUX%PSLON            ,&!SINE OF LONGITUDE
       & IISATID(:,ISTREAM1D),&!SAT-ID
       & IIFOV(:,ISTREAM1D) ,&!FOV
       & ZEANG(:,ISTREAM1D) ,&!ZENITH ANGLE
       ! OUTPUTS
       & IID(:,ISTREAM1D)   ,&
       & IIT(:,ISTREAM1D)   ,&
       & IIS(:,ISTREAM1D)   ,&
       & ZEPSG(:,ISTREAM1D) ,&
       & IIM(:,ISTREAM1D)   ,&
       & ZRAIN_2DLEV(:,:,M_P_FG)   ,&
       & ZRAIN_2DLEV(:,:,M_T_AN)   ,&
       & ZRAIN_2DLEV(:,:,M_Q_AN)   ,&
       & ZRAIN_2DLEV(:,:,M_R_FG)   ,&
       & ZRAIN_2DLEV(:,:,M_S_FG)   ,&
       & ZRAIN_2DLEV(:,:,M_W_FG)   ,&
       & ZRAIN_2DLEV(:,:,M_I_FG)   ,&
       & ZRAIN_2DLEV(:,:,M_C_FG)   ,&
       & ZRAIN_2DLEV(:,:,M_R_AN)   ,&
       & ZRAIN_2DLEV(:,:,M_S_AN)   ,&
       & ZRAIN_2DLEV(:,:,M_W_AN)   ,&
       & ZRAIN_2DLEV(:,:,M_I_AN)   ,&
       & ZRAIN_2DLEV(:,:,M_C_AN)   ,&
       & ZRAIN_1D(:,ISTREAM1D,M_U10_AN)        ,&
       & ZRAIN_1D(:,ISTREAM1D,M_V10_AN)        ,&
       & ZRAIN_1D(:,ISTREAM1D,M_PS_FG)         ,&
       & ZRAIN_1D(:,ISTREAM1D,M_PC_FG)         ,&
       & ZRAIN_1D(:,ISTREAM1D,M_PS_AN)         ,&
       & ZRAIN_1D(:,ISTREAM1D,M_PC_AN)         ,&
       & ZRAIN_1D(:,ISTREAM1D,M_WV_FG)         ,&
       & ZRAIN_1D(:,ISTREAM1D,M_WV_AN)         ,&
       & ZRAIN_1D(:,ISTREAM1D,M_ER_FG)         ,&
       & ZRAIN_1D(:,ISTREAM1D,M_ER_AN)         ,&
       & ZRAIN_1D(:,ISTREAM1D,M_CO_AN)         ,&
       & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_FG)   ,&
       & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_AN)   ,&
       & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_ER)   ,&
       & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_BI)   ,&
       & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_3D)   ,&
       & ZRAIN_1DDIAG(:,ISTREAM1D,:) )

  ENDDO    
!------------ Load Balancing Start -------------------------
  IF(LDRAIN_LB .AND. CLPROC == 'M' .AND. KHLPRDY(1) > 0) THEN
    DO ISTREAM1D=1,STREAM1D_NUM
      IF (STREAM1D_MODE(ISTREAM1D) == STREAM1D_ACTIVE) THEN
        !-- MASTER: Get Part DIMS%KLON from Helper----
        JJ=1
        DO J=1,ICOPROCS(1)
          IF(KHLPRDY(J+1) > 0)THEN
            JJ=JJ+1
            IF(IENDJ(JJ) /= 0) THEN
              CALL ONEDVAR_RAINTB_RCV(YDGEOMETRY%YRDIM, ISTJ(JJ), IENDJ(JJ), ICOPROCS(J+1), KT,&
               & IID(:,ISTREAM1D)          ,&
               & IIT(:,ISTREAM1D)          ,&
               & IIS(:,ISTREAM1D)          ,&
               & ZEPSG(:,ISTREAM1D)        ,&
               & IIM(:,ISTREAM1D)          ,&
               & ZRAIN_1D(:,ISTREAM1D,M_U10_AN)        ,&
               & ZRAIN_1D(:,ISTREAM1D,M_V10_AN)        ,&
               & ZRAIN_1D(:,ISTREAM1D,M_PS_FG)         ,&
               & ZRAIN_1D(:,ISTREAM1D,M_PC_FG)         ,&
               & ZRAIN_1D(:,ISTREAM1D,M_PS_AN)         ,&
               & ZRAIN_1D(:,ISTREAM1D,M_PC_AN)         ,&
               & ZRAIN_1D(:,ISTREAM1D,M_WV_FG)         ,&
               & ZRAIN_1D(:,ISTREAM1D,M_WV_AN)         ,&
               & ZRAIN_1D(:,ISTREAM1D,M_ER_FG)         ,&
               & ZRAIN_1D(:,ISTREAM1D,M_ER_AN)         ,&
               & ZRAIN_1D(:,ISTREAM1D,M_CO_AN)         ,&
               & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_FG)   ,&
               & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_AN)   ,&
               & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_ER)   ,&
               & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_BI)   ,&
               & ZRAIN_2DCHAN(:,ISTREAM1D,:,M_TB_3D)   ,&
               & ZRAIN_1DDIAG(:,ISTREAM1D,:) )
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDDO
  ENDIF
!------------ Load Balancing End -----------------------

  ! STORE ONEDVAR OUTPUT
  DO JROF=DIMS%KSTGLO,MIN(DIMS%KSTGLO-1+DIMS%KLON,NGPTOT)

    JROF_ONED = JROF-DIMS%KSTGLO+1
    
    MIT_GP(JROF,1:STREAM1D_NUM) = IIT(JROF_ONED,1:STREAM1D_NUM)
    MIS_GP(JROF,1:STREAM1D_NUM) = IIS(JROF_ONED,1:STREAM1D_NUM)
    MID_GP(JROF,1:STREAM1D_NUM) = IID(JROF_ONED,1:STREAM1D_NUM)
    MEPSG_GP(JROF,1:STREAM1D_NUM) = ZEPSG(JROF_ONED,1:STREAM1D_NUM)
    MIM_GP(JROF,1:STREAM1D_NUM) = IIM(JROF_ONED,1:STREAM1D_NUM)    
  
    RAIN_1D_GP(JROF,1:STREAM1D_NUM,1:MFLDS_1D) =&
       & ZRAIN_1D(JROF_ONED,1:STREAM1D_NUM,1:MFLDS_1D)

    RAIN_1DDIAG_GP(JROF,1:STREAM1D_NUM,1:MFLDS_1DDIAG) =&
       & ZRAIN_1DDIAG(JROF_ONED,1:STREAM1D_NUM,1:MFLDS_1DDIAG)   
                      
    RAIN_2DCHAN_GP(JROF,1:STREAM1D_NUM,1:NMAX_CHANNELS,1:MFLDS_2DCHAN) =&
        & ZRAIN_2DCHAN(JROF_ONED,1:STREAM1D_NUM,1:NMAX_CHANNELS,1:MFLDS_2DCHAN) 
    
  ENDDO

ENDIF ! LERAIN_ACTIVE

!*       4.3.0 SAVE SOIL MOISTURE AND SCREENLEVEL PARAMETERS FOR SEKF

IF (LUSEKF_REF) THEN
  CALL STORE_SEKF_CV(YDGEOMETRY,DIMS%KIDIA,DIMS%KFDIA,DIMS%KLON,DIMS%KSTGLO,NSTEP,&
     & PSURF%PSP_SB(:,:,YSP_SB%YQ%MP1),&
     & PSURF%PSD_VD(:,YSD_VD%Y2T%MP),&
     & PSURF%PSD_VD(:,YSD_VD%Y2D%MP),&
     & PSMOS_TB_BUF,&
     & PSURF%ISOTY (:))
! &     PSMOS_TB_BUF,PSMOS_OBS_BUF,KSMOS_BUF) # for debugging use this line instead
ENDIF

!*       4.3  NEW T+1, ACC. OF TEND. FOR DIAGNOSTICS

! ky: for lrwsdlr=T, we do the approximation that we can re-use the "r/a"
!     previously computed in ZRSAH (even if it is not computed at the right
!     instant) to avoid tricky calculations.
CALL POSTPHY_LAYER(YDGEOMETRY,YDSURF,DIMS, LLFSTEP  ,LLMLPP, LLRS6, LLACCRS,&
 & ZRSAH,PUT9,PVT9 ,PTT9, PGFL,ZTENQD,&
 & PAUX, PRAD, PSURF, FLUX, ZDIAG, ZDDHS)

!*    4.3  Accumulation of coupled fields

IF (NFRCO /= 0) THEN
  CALL CUMCOE (DIMS%KLON ,DIMS%KIDIA ,DIMS%KFDIA ,DIMS%KSTGLO ,&
   & FLUX%PSTRTU(:,DIMS%KLEV), FLUX%PSTRTV(:,DIMS%KLEV),&
   & FLUX%PFRTH (:,DIMS%KLEV) ,FLUX%PFRSO (:,DIMS%KLEV),&
   & FLUX%PFTLHEV          ,FLUX%PFTLHSB,&
   & FLUX%PDIFTS(:,DIMS%KLEV) ,FLUX%PDIFTQ(:,DIMS%KLEV),&
   & FLUX%PFPLCL(:,DIMS%KLEV) ,FLUX%PFPLCN(:,DIMS%KLEV),&
   & FLUX%PFPLSL(:,DIMS%KLEV) ,FLUX%PFPLSN(:,DIMS%KLEV),&
   & FLUX%PFWRO1           ,FLUX%PFWROD)  
ENDIF

!*    5.7   SURFACE FIELDS TIMESTEPPING

! PREPARE AND GET THE FIELDS WHICH WILL BE PASSED TO THE WAVE MODEL:

IF (LWCOU) THEN

! STRUCTURE OF FIELDS TO WAVE MODEL IS AS FOLLOWS:
! SEE SU_SURF_FLDS and SURFACE_FIELDS_MIX.

!      YSD_WW%YU10N    10M NEUTRAL WIND U-COMPONENT
!      YSD_WW%YV10N    10M NEUTRAL WIND V-COMPONENT
!      YSD_WW%YRHO     AIR DENSITY AT SURFACE
!      YSD_WW%YZIL     ZI/L USED FOR GUSTINESS
!      YSD_WW%YCIF     SEA ICE FRACTION FOR THE SEA ICE BOUNDARY
!                       (ONLY ON SEA POINTS)

  ZCONS_PJ = RD*RETV
  ZKAPPA_PJ = 0.40_JPRB
  ZNLEV_PJ = 10._JPRB
  ZGZNLEV_PJ = ZNLEV_PJ*RG
  ZIPBL_PJ=1000._JPRB
  Z1D3_PJ=1._JPRB/3._JPRB

  DO JROF=DIMS%KIDIA,DIMS%KFDIA

!   COMPUTATION OF THE SURFACE AIR DENSITY
    ZRHO_A = PAUX%PAPRSF(JROF,DIMS%KLEV)/(RD*PTT9(JROF,DIMS%KLEV)*(&
         & 1.0_JPRB + RETV*PGFL(JROF,DIMS%KLEV,YQ%MP9)))
    ZRHO_A_M1 = 1.0_JPRB/ZRHO_A
                               
!   COMPUTATION OF THE COMPONENT OF MOMEMTUM FLUX THAT IS PASSED TO WAM
!   NOTE TOFD COMP. OF TURBULENT FLUX IS SUBTRACTED FROM THE TOTAL TURBULENT FLUX
    SELECT CASE (NATMFLX)
!   NATMFLX=1  ::  FRICTION VELOCITY 
    CASE(1)
      ZTAU_U = (FLUX%PSTRTU(JROF,DIMS%KLEV)-FLUX%PTOFDU(JROF))*ZRHO_A_M1
      ZTAU_V = (FLUX%PSTRTV(JROF,DIMS%KLEV)-FLUX%PTOFDV(JROF))*ZRHO_A_M1
      ZUST   = MAX(0.0001_JPRB,(ZTAU_U**2+ZTAU_V**2)**(0.25_JPRB))
      PSURF%PSD_WW(JROF,YSD_WW%YU10N%MP) = ZTAU_U/ZUST
      PSURF%PSD_WW(JROF,YSD_WW%YV10N%MP) = ZTAU_V/ZUST
!   NATMFLX=2  ::  SURFACE STRESS 
    CASE(2)
      ZTAU_U = FLUX%PSTRTU(JROF,DIMS%KLEV)-FLUX%PTOFDU(JROF)
      ZTAU_V = FLUX%PSTRTV(JROF,DIMS%KLEV)-FLUX%PTOFDV(JROF)
      ZUST   = MAX(0.0001_JPRB,(ZTAU_U**2+ZTAU_V**2)**(0.5_JPRB))
      PSURF%PSD_WW(JROF,YSD_WW%YU10N%MP) = ZTAU_U/ZUST
      PSURF%PSD_WW(JROF,YSD_WW%YV10N%MP) = ZTAU_V/ZUST
!   NATMFLX=3  ::  NEUTRAL 10m WIND
    CASE(3)
      ZTAU_U = (FLUX%PSTRTU(JROF,DIMS%KLEV)-FLUX%PTOFDU(JROF))*ZRHO_A_M1
      ZTAU_V = (FLUX%PSTRTV(JROF,DIMS%KLEV)-FLUX%PTOFDV(JROF))*ZRHO_A_M1
      ZLOG   = LOG(ZGZNLEV_PJ/PSURF%PSD_VD(JROF,YSD_VD%YZ0F%MP))/ZKAPPA_PJ
      ZUST   = MAX(0.0001_JPRB,(ZTAU_U**2+ZTAU_V**2)**(0.25_JPRB))
      PSURF%PSD_WW(JROF,YSD_WW%YU10N%MP) = ZTAU_U/ZUST*ZLOG
      PSURF%PSD_WW(JROF,YSD_WW%YV10N%MP) = ZTAU_V/ZUST*ZLOG
    END SELECT 

    ZROWQ=FLUX%PDIFTQ(JROF,DIMS%KLEV)
    ZROWT=FLUX%PDIFTS(JROF,DIMS%KLEV)/RCPD
    ZBUO =RG*(-RETV*ZROWQ-ZROWT/PTT9(JROF,DIMS%KLEV))*ZRHO_A_M1
    IF (ZBUO > 0._JPRB) THEN 
      ZWST=(ZIPBL_PJ*ZBUO)**Z1D3_PJ
    ELSE
      ZWST=0._JPRB
    ENDIF
     
    PSURF%PSD_WW(JROF,YSD_WW%YRHO%MP)  = ZRHO_A
    PSURF%PSD_WW(JROF,YSD_WW%YZIL%MP)  = ZWST

!   Sea Ice fraction is only defined for sea points
    IF(PSURF%PSD_VF(JROF,YSD_VF%YLSM%MP) <= 0.5_JPRB ) THEN
      PSURF%PSD_WW(JROF,YSD_WW%YCIF%MP) =  PSURF%PSD_VF(JROF,YSD_VF%YCI%MP)
    ELSE
      PSURF%PSD_WW(JROF,YSD_WW%YCIF%MP) = RMISSW
    ENDIF
!   Ocean currents were set to 0. over land
    IF(LWCUR) THEN
      PSURF%PSD_WW(JROF,YSD_WW%YUCURW%MP)= PSURF%PSD_VF(JROF,YSD_VF%YUCUR%MP)
      PSURF%PSD_WW(JROF,YSD_WW%YVCURW%MP)= PSURF%PSD_VF(JROF,YSD_VF%YVCUR%MP)
    ENDIF

  ENDDO

ENDIF

IF (LTWOTL) THEN
  CALL GPPOPER('SET0TO1',YDSURF,PSP_SB=PSURF%PSP_SB,PSP_SG=PSURF%PSP_SG,PSP_SL=PSURF%PSP_SL,PSP_RR=PSURF%PSP_RR,&
  & PSP_OM=PSURF%PSP_OM,PSP_EP=PSURF%PSP_EP,PSP_X2=PSURF%PSP_X2)   !KPP
!KPP
!KPP
!KPP
!KPP
!KPP
ELSE
  CALL GPPOPER('PHTFILT',YDSURF,PSP_SB=PSURF%PSP_SB,PSP_SG=PSURF%PSP_SG,PSP_SL=PSURF%PSP_SL,PSP_RR=PSURF%PSP_RR,&
  & PSP_OM=PSURF%PSP_OM,PSP_EP=PSURF%PSP_EP,PSP_X2=PSURF%PSP_X2)   !KPP
!KPP
!KPP
!KPP
!KPP
!KPP
ENDIF

!CALL GPRNORM2( 1, 1, ZINCSR0, 'INCSOL0' )
!CALL GPRNORM2( 1, 1, ZINCSR , 'INCSOL ' )

! Cleaning of local arrays to physics
CALL PHYS_ARRAYS_FIN(DIMS, PAUX, ZDDHS, ZDIAG, PSURF, PRAD, FLUX)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EC_PHYS',1,ZHOOK_HANDLE)
END SUBROUTINE EC_PHYS
