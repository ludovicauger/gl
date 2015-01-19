#ifdef RS6K        
@PROCESS NOCHECK
#endif
SUBROUTINE CALLPAR (KDIM,&
 !-----------------------------------------------------------------------
 & PAUX, PRAD, FLUX, PDIAG, PSURF, PDDHS, &
 ! - Model variables (t)
 & PU   ,   PV   ,  PT    , PGFL,&
 & PPERT, PPERT2, PSLPHY9, &
 ! - UPDATED TENDENCY
 & PTENGMV, PTENGFL,&
 ! Stored quantities
 & PSAVTEND, PGFLSLP &
 & )

!**** *CALLPAR * - CALL ECMWF PHYSICS

!     PURPOSE.
!     --------
!     - CALL THE SUBROUTINES OF THE E.C.M.W.F. PHYSICS PACKAGE.

!     ******************************************************************
!     ****** IDIOSYNCRASIES *** IDIOSYNCRASIES *** IDIOSYNCRASIES ******
!     ******************************************************************
!     ***  HEALTH WARNING:                                           ***
!     ***  ===============                                           ***
!     ***  NOTE THAT WITHIN THE E.C.M.W.F. PHYSICS HALF-LEVELS       ***
!     ***  ARE INDEXED FROM 1 TO NFLEVG+1 WHILE THEY ARE BETWEEN     ***
!     ***  0 AND NFLEVG IN THE REST OF THE MODEL. THE CHANGE IS TAKEN***
!     ***  CARE OF IN THE CALL TO THE VARIOUS SUBROUTINES OF THE     ***
!     ***  PHYSICS PACKAGE                                           ***
!     ***                                                            ***
!     ***    THIS IS SUPPOSED TO BE A "TEMPORARY" FEATURE TO BE      ***
!     ***    STRAIGHTENED OUT IN THE "NEAR" FUTURE                   ***
!     ******************************************************************
!     ******************************************************************
!     ***  NOTE THAT WITHIN THE E.C.M.W.F. PHYSICS PACKAGE, SNOW     ***
!     ***  AND MOISTURE CONTENT ARE IN METERS OF WATER, THUS THE     ***
!     ***  CONVERSION FACTOR (1.E-3) FOR THE FIRST LAYER             ***
!     ******************************************************************
!     ******************************************************************
!     ***  MOREOVER, WATER IN DEEPER LAYERS HAS TO BE NORMALIZED TO  ***
!     ***  THE FIRST LAYER DEPTH                                     ***
!     ***  THIS IS EQUIVALENT TO A CHANGE OF UNITS FROM INTEGRATED   ***
!     ***  WATER UNITS (KG/M**2, USED EVERYWEHRE ELSE IN THE CODE)   ***
!     ***  TO VOLUMETRIC WATER UNITS (M/0.07M, USED IN THE PHYSICS)  ***
!     ******************************************************************
!     ******************************************************************

!**   Interface.
!     ----------
!        *CALL* *CALLPAR*

!-----------------------------------------------------------------------

! -   ARGUMENTS.
!  --------------

! KDIM    : derived variable for dimensions
! PAUX    : derived variable for auxiliary quantity
! PRAD    : d.v. for quantities used in radiation scheme
! FLUX    : d.v. for fluxes
! PDIAG   : d.v. for diagnostics quantities
! PSURF   : d.v. for surface and other quantities (sharing the same structure)
! PDDHS   : d.v. for surface DDH (diagnostics) quantities

! PU      : X-COMPONENT OF WIND.
! PV      : Y-COMPONENT OF WIND.
! PT      : TEMPERATURE.
! PGFL    : GFL FIELDS 

! PPERT   : d.v. for incomming perturbations etc... 
! PPERT2  : d.v. for in/out perturbations etc... 
! PSLPHY9 : d.v. for contributions from previous timesteps interpolated to O point of SL traj.

! PTENGMV    : TENDENCY OF GMV FIELDS
! PTENGFL    : TENDENCY OF ALL GFL FIELDS 

! PSAVTEND   : ARRAY OF GMV TENDENCIES + AUX. SUPERSATURATION TO BE SAVED FOR NEXT TIME STEP
! PGFLSLP    : ARRAY OF GFL TENDENCIES TO BE SAVED FOR NEXT TIME STEP

!-----------------------------------------------------------------------

!     Externals.  to be updated...
!     ---------   

!     Method. See documentation.
!     -------

!     AUTHOR.
!     -------
!      ORIGINAL 93-10-04 M.HAMRUD/P.VITERBO (FROM APLPAR)

!     MODIFICATIONS.
!     --------------
!     Modified 01-11-27 S. ABDALLA: Filling wind arrays for wave coupling
!                       moved to Sub. CPGLAG ..&.. PZIDLWV (Zi/L) added.
!     Modified 2001-10-10 JJMorcrette CCNs
!     Modified 15-10-01 D.Salmond FULLIMP mods
!     Modified 15-05-02 D.Dent    Code for extra fields
!     Modified 20-11-02 M. Janiskova: Call for new linearized cloud sch.
!     Modified 02-09-30 JJMorcrette PAR, UV, CAPE
!     Modified 03-03-03 M.Ko"hler advection-diffusion PBL
!      Modified 03-12-15 P. Lopez: separate call to simplified convection scheme (CUCALLN2).
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hortal      01-Dec-2003 Intruduce extra-fields coming from the dynamics
!        Y.Tremolet    02-Mar-2004 Check for un-initialised arrays
!        A. Untch  03-2004  EXTRA GFL fields in physics
!        P.Bechtold    11-02-2004 Use simple predictor as SL Physics
!                        and additional first-guess call of cloud scheme,
!                        allow for tracer transport by convection
!        P. Viterbo  24-05-2004  Change surface units
!        M. Ko"hler   3-12-2004  Moist advection-diffusion PBL
!        P. Lopez    28-02-2005  Call VDFMAINS instead of VDFMAIN if LPHYLIN=.T.
!        A. Untch    11-03-2005  Aerosols as named GFL fields
!        K. Yessad and D. Salmond (Feb 2006)  Adapt to LPC_FULL
!        J. Flemming 11--4-2005  Aerosol replaced with GRG GEMS
!        JJ.Morcrette 2006-02-17 Prognostic aerosols (preliminary v2)
!        P. Bechtold 11-12-2005  Assure positive humidity and reorganize Tracers
!        T.Stockdale / A. Beljaars 31-03-2005  Ocean current b.c.'s
!        M.Janiskova 21-12-2005  Modified conditions for using cloud tendencies
!        D.Salmond   22-Nov-2005 Mods for coarser/finer physics
!        JJMorcrette 20060525    MODIS albedo
!        N. Wedi       06-05-01 phys-dyn coupling
!        M. Ko"hler  6-6-2006 Single Column Model option (LSCMEC) 
!        J. Berner   15-Aug-2006 Compute dissipation fields for stochastic physics 
!        JJMorcrette 20060721 PP of clear-sky PAR and TOA incident solar radiation
!        S. Serrar   7-9-2006 few tracers added for diagnostics
!        JJMorcrette 20060625 MODIS albedo
!        JJMorcrette 20060925 DU, BC, OM, SO2, SOA climatological fields
!        JJMorcrette 20061002 DDH for aerosol physics
!        G. Balsamo  20070115 Soil type
!        S.Serrar    20070322 physics tendencies for ERA40 are no long 
!                      post-processable as extra-fields but as proper GFL fields
!        S.Serrar    17-07-2007 methane introduced
!        A. Tompkins 20070523 Delete conv-cloud iteration on first timestep
!        M. Drusch   21-05-2007  Local arrays for the SEKF / surface analysis
!        A. Geer     25-04-2008  Rainy 4D-Var for multiple sensors
!        S. Serrar   02-05-2008  test on LERA40 removed
!        N. Wedi     08-01-2008  add idealized planet simulations
!        A. Beljaars 27-02-2009  PZIDLWV deleted
!        P. Bechtold 04-10-2008  add call to non-orographic GWD parametrisation
!        M. Leutbecher 09-10-2008  clipping of humidity at initial time (LECLIP*T0)
!        G. Balsamo  08-10-2008  add water holding capacity in the snow-pack 
!        A. Geer     01-Oct-2008 rainy 4D-Var now works with physics off; tidied 
!        P. Lopez     26-06-2009  Added diagnostic 100m wind components
!        M.Janiskova 12-Mar-2009 not calling SURFTSTP if LPHYLIN=.T.
!        M.Leutbecher 27-02-2009 revised stochastic physics (LSPSDT)
!        P. Lopez     22-10-2008  Ducting diagnostics
!        GMozdzynski/JJMorcrette 20090128 bugfix dynamical extra fields
!        JJMorcrette 20090217 PP of prognostic aerosol diagnsotics and UV processor output fields
!        Y. Takaya   01-Feb-2009 ocean mixed layer model
!        P. de Rosnay 13-02-2009 preliminary passive version of offline Jacobians in surface analysis SEKF
!        JJMorcrette 20091201 Total and clear-sky direct SW radiation flux at surface 
!        P. de Rosnay 15-12-2009 Offline Jacobians in surface analysis SEKF
!        J. Munoz Sabater Oct.09 Introduced SMOS data
!        P. Bechtold 07-Oct-2009 enable convective scavenging of tracers
!                                call to diagnostics of diurnal cycle
!        H. Hersbach  04-Dec-2009 10-m neutral wind and friction velocity
!        S. Boussetta/G.Balsamo  05-2009 Add variable LAI fields
!        P.Bechtold/JJMorcrette 11-02-2010 PP of CBASE, 0DEGL and VISIH
!        R. Forbes    07-Apr-2010 cloud / precip fraction for all-sky
!        L. Magnusson 15-feb 2010 Sea-ice (LIM)
!        A. Geer      21-Sep_2010 All-sky AMSU-A
!        P. Lopez     07-Oct-2010 Added obs operator for ground-based radar composites (GBRAD)
!        M. Steinheimer 09-Aug-2010 moved SPBS calculations to subroutine spbsgpupd
!        R. Forbes    01-Mar-2011 Removed code relating to LL3DPRECIPDIAG
!        P. Bechtold  11-Mar-2011 Code cleaning
!        G.Balsamo/S.Boussetta 17-Apr-2011 Added land carbon dioxide
!        J. Hague     21-Mar-2011 YGOM Derived type added
!        M. Ahlgrimm  31-Oct-2011 Add rain,snow and PEXTRA to DDH output
!        M. Ahlgrimm  31-Oct-2011 Clear-sky downward radiation at surface 
!        J. Flemming  20-Oct-2011 Call to lightning parameterisation culight
!        J. Flemming  21-Oct-2011 Call to chemical mechanism interface chem_main
!        L. Jones     26-Oct-2011 MACC fluxes no longer passed individually
!        A. Geer      11-Jan-2012 Removed all-sky operator (MWAVE) - it's in HOP now.
!        F. Vana      18-May-2012 Cleaning + few fixes.
!        JJMorcrette  20101125   diagnostic of visibility
!        F. Vana      25-Jul-2012 fix for NANS option
!        JJMorcrette  20120801    Visibility for OPE and MACC
!        N.Semane+P.Bechtold   replace 3600s by RHOUR for small planet
!        F. Vana      05-Dec-2012 rewritten to a bit shorter form
!        JJMorcrette  20130213 PP optical depths GEMS/MACC aerosols
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LTWOTL, LSCMEC, NSTART, LSLAG, LIFSMIN, LSLPHY, NUNDEFLD
USE YOMCT3   , ONLY : NSTEP
USE YOMPHY2  , ONLY : YRPHY2
USE YOEPHY   , ONLY : LECOND, LECUMF, LEDCLD, LEGWDG, LEGWWMS, &
 & LEQNGT, LERADI, LERADS, LESURF, LEVDIF, LEPCLD, LEO3CH, LBUD23, LBUDCYCLE, &
 & LEMETHOX, LERAIN, LECLIPQT0, LECLIPCLDT0, LDUCTDIA
USE YOEAERATM, ONLY : LAERDIAG1, LAERINIT
USE YOERAD   , ONLY : NRADFR, NTSW, RCCNLND, RCCNSEA, LECSRAD, NCSRADF, LAERVISI
USE YOE_UVRAD, ONLY : LUVPROC, NRADUV
USE YOERDI   , ONLY : REPCLC
USE YOMCST   , ONLY : RG, RLVTT, RLSTT, RTT, RCPD, REA, RHOUR
USE YOETHF   , ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5IES, R5ALVCP, R5ALSCP, &
 & RALVDCP, RALSDCP, RTWAT, RTICE, RTICECU, RTWAT_RTICE_R, RTWAT_RTICECU_R, RVTMP2  
USE YOEPHLI  , ONLY : LPHYLIN
USE STOPH_MIX, ONLY : LSTOPH, LFORCENL, NFORCESTART, NFORCEEND, & 
 & LSTOPH_CASBS, LSTOPH_SPBS, LEXTRAFIELDS, LVORTCON
USE YOE_CUCONVCA, ONLY : NLIVES, LCUCONV_CA
USE YOMSLPHY , ONLY : YRSLPHY
USE YOMGMV   , ONLY : YRGMV
USE YOM_YGFL , ONLY : YGFL
USE YOMDPHY  , ONLY : YRDPHY
USE YOMRIP   , ONLY : RDEASO
USE YOPHNC   , ONLY : LENCLD2
USE YOMNCL   , ONLY : LNCLIN
USE YOECUMF  , ONLY : NJKT3, NJKT4, LMFCUCA
USE YOMCUMFS , ONLY : LECUMFS
USE YOECLDP  , ONLY : NAERCLD, NCLDQL, NCLDQR, NCLDQI, NCLDQS
USE YOEGWWMS , ONLY : GTPHYGWWMS
USE YOMSEKF  , ONLY : N_SEKF_PT, LUSEKF_REF, LUSE_JATM, &
! For jatm approach (coupled perturbations), save trajectories:
 & FKF_SURF_SO, FKF_SURF_TH, FKF_SURF_CR, FKF_SURF_LR,&
 & FKF_TENT, FKF_TENQ, FKF_TENU, FKF_TENV
!USE YOMLUN   , ONLY : NULOUT,NULERR
USE YOMSPSDT , ONLY : LSPSDT
USE YOMCHEM  , ONLY : YRCHEM
USE SURFACE_FIELDS_MIX , ONLY : YRSURF
USE YOMMCC   , ONLY : LNEMOLIMPUT, LNEMOLIMTHK
USE YOMPHYDER, ONLY : STATE_TYPE, MASK_GFL_TYPE, DIMENSION_TYPE, AUX_TYPE, SURF_AND_MORE_TYPE, &
   & PERTURB_IN_TYPE, PERTURB_INOUT_TYPE, MODEL_STATE_TYPE, AUX_RAD_TYPE, FLUX_TYPE, AUX_DIAG_TYPE, &
   & DDH_SURF_TYPE, gems_local_type, perturb_local_type, surf_and_more_local_type, aux_diag_local_type, &
   & keys_local_type
USE YOMCTESSELDIM, ONLY: IKVTYPES, IKDHVBIOS, IKDHFBIOS, IKDHVCO2S, IKDHFCO2S, IKDHVVEGS, IKDHFVEGS
 
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE) ,INTENT(IN)        :: KDIM 
TYPE (AUX_TYPE)       ,INTENT(IN)        :: PAUX
TYPE (AUX_RAD_TYPE)   ,INTENT(INOUT)     :: PRAD
TYPE (FLUX_TYPE)      ,INTENT(INOUT)     :: FLUX
TYPE (AUX_DIAG_TYPE)  ,INTENT(INOUT)     :: PDIAG
TYPE (SURF_AND_MORE_TYPE), INTENT (INOUT) :: PSURF
TYPE (DDH_SURF_TYPE)  ,INTENT(OUT)       :: PDDHS
REAL(KIND=JPRB)   ,INTENT(IN), TARGET    :: PU(KDIM%KLON,KDIM%KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN), TARGET    :: PV(KDIM%KLON,KDIM%KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN), TARGET    :: PT(KDIM%KLON,KDIM%KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT), TARGET :: PGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM)
TYPE (PERTURB_IN_TYPE), INTENT (IN) :: PPERT
TYPE (PERTURB_INOUT_TYPE), INTENT (INOUT) :: PPERT2
TYPE (MODEL_STATE_TYPE), INTENT (IN) :: PSLPHY9
REAL(KIND=JPRB)   ,INTENT(INOUT), TARGET :: PTENGMV(KDIM%KLON,KDIM%KLEV,YRGMV%YT1%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT), TARGET :: PTENGFL(KDIM%KLON,KDIM%KLEV,YGFL%NDIM1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSAVTEND(KDIM%KLON,KDIM%KLEV,YRSLPHY%NVTEND) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLSLP(KDIM%KLON,KDIM%KLEV,YGFL%NDIMSLP) 
!     ------------------------------------------------------------------

LOGICAL :: LL_CLOUDITER, LLMAINCALL, LLSLPHY, LLRAIN1D 

INTEGER(KIND=JPIM) :: IFLAG, JK, JL, JSW, JEXT, ITRC

REAL(KIND=JPRB) :: ZRG, ZRCPD

REAL(KIND=JPRB)     :: ZSEASON  ! understanding the TOA incident solar radiation

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! --------------------------------------

TYPE (keys_local_type) :: LLKEYS

TYPE (aux_diag_local_type) :: AUXL

!     Local arrays for stochastic backscatter
TYPE (PERTURB_LOCAL_TYPE)  :: PERTL

TYPE (surf_and_more_local_type) :: SURFL

TYPE (GEMS_LOCAL_TYPE) :: GEMSL

! local arrays for the surface analysis (SEKF) 
INTEGER(KIND=JPIM)  :: IBLK
REAL(KIND=JPRB)     :: ZU_SAVE_KF(KDIM%KLON,KDIM%KLEV)  ! buffer to save u tendency before moist physics
REAL(KIND=JPRB)     :: ZV_SAVE_KF(KDIM%KLON,KDIM%KLEV)  ! buffer to save v tendency before moist physics
REAL(KIND=JPRB)     :: ZT_SAVE_KF(KDIM%KLON,KDIM%KLEV)  ! buffer to save T tendency before moist physics
REAL(KIND=JPRB)     :: ZQ_SAVE_KF(KDIM%KLON,KDIM%KLEV)  ! buffer to save q tendency before moist physics


TYPE (STATE_TYPE)  :: state_t0 , tendency_dyn, tendency_cml
TYPE (STATE_TYPE)  :: state_tmp, tendency_tmp, tendency_vdf, tendency_loc
REAL(KIND=JPRB), pointer :: ZSTATE_ARRG(:,:,:)
REAL(KIND=JPRB), pointer :: ZSTATE_ARRL(:,:,:)
REAL(KIND=JPRB), pointer :: ZSTATE_CLD(:,:,:,:)

TYPE (MASK_GFL_TYPE)   :: keymask
!-------------------------------------------------------------


#include "abor1.intfb.h"
#include "local_arrays_ini.intfb.h"
#include "local_arrays_fin.intfb.h"
#include "local_state_ini.intfb.h"
#include "aerini_layer.intfb.h"
#include "aer_phy3_layer.intfb.h"
#include "cldprg_layer.intfb.h"
#include "clddia_layer.intfb.h"
#include "cloud_s_layer.intfb.h"
#include "cloud_layer.intfb.h"
#include "nocloud.intfb.h"
#include "aer_cloud_layer.intfb.h"
#include "cond_layer.intfb.h"
#include "convection_layer.intfb.h"
#include "convection_s_layer.intfb.h"
#include "noconvection.intfb.h"
#include "noradiation.intfb.h"
#include "nogwdrag.intfb.h"
#include "noturbulence.intfb.h"
#include "surfbc_layer.intfb.h"
#include "surftstp_layer.intfb.h"
#include "nosurftstp.intfb.h"
#include "gems_tend.intfb.h"
#include "gwdrag_layer.intfb.h"
#include "gwdragwms_layer.intfb.h"
#include "gwdragwms_s_layer.intfb.h"
#include "methox.intfb.h"
#include "o3chem.intfb.h"
#include "qnegat.intfb.h"
#include "qsupersatclip.intfb.h"
#include "climaer_layer.intfb.h"
#include "radflux_layer.intfb.h"
#include "radiation_layer.intfb.h"
#include "radvis_layer.intfb.h"
#include "uvradi_layer.intfb.h"
#include "aerdiag_layer.intfb.h"
#include "satur.intfb.h"
#include "sltend_layer.intfb.h"
#include "stochpert_layer.intfb.h"
#include "surfrad_layer.intfb.h"
#include "turbulence_s_layer.intfb.h"
#include "turbulence_layer.intfb.h"
#include "cuancape2.intfb.h"
#include "grg_tend_layer.intfb.h"
#include "vdfvint.intfb.h"
#include "diag_clouds.intfb.h"
#include "diag_dcycle.intfb.h"
#include "ductdia_layer.intfb.h"
#include "convection_ca_layer.intfb.h"
#include "backscatter_layer.intfb.h"
#include "chem_main_layer.intfb.h"
#include "lightning_layer.intfb.h"
#include "update_fields.intfb.h"
!!! #include "liftemis.intfb.h"
#include "update_state.intfb.h"
#include "gpino3ch.intfb.h"
#include "accnemoflux_layer.intfb.h"
#include "icestatenemo.intfb.h"

!     ------------------------------------------------------------------

#include "fcttre.func.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CALLPAR',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY, &
 & YT1=>YRGMV%YT1, &
 & NVTEND=>YRSLPHY%NVTEND, MSAT_SAVTEND=>YRSLPHY%MSAT_SAVTEND, &
 & NVEXTR=>YRDPHY%NVEXTR, NVEXTRDYN=>YRDPHY%NVEXTRDYN, &
 & YI=>YGFL%YI, YTRAC=>YGFL%YTRAC, YAERO=>YGFL%YAERO, YL=>YGFL%YL, &
 & YEXT=>YGFL%YEXT, YGHG=>YGFL%YGHG, YA=>YGFL%YA, YQ=>YGFL%YQ, YS=>YGFL%YS, &
 & YR=>YGFL%YR, YGRG=>YGFL%YGRG, NGRG_CPLO4=>YGFL%NGRG_CPLO4, NGHG=>YGFL%NGHG, &
 & NCHEM_DV=>YGFL%NCHEM_DV, NGRG=>YGFL%NGRG, NGFL_EXT=>YGFL%NGFL_EXT, &
 & YNOGW=>YGFL%YNOGW, NAERO=>YGFL%NAERO, NACTAERO=>YGFL%NACTAERO, &
 & NCHEM=>YGFL%NCHEM, NGFL_PHYS=>YGFL%NGFL_PHYS, YPHYS=>YGFL%YPHYS, &
 & NDIMSLP=>YGFL%NDIMSLP, YO3=>YGFL%YO3, NTRAC=>YGFL%NTRAC, YUVP=>YGFL%YUVP, &
 & NGEMS=>YGFL%NGEMS, &
 & YSP_RR=>YRSURF%YSP_RR, YSP_SG=>YRSURF%YSP_SG, YSD_VF=>YRSURF%YSD_VF, &
 & YSD_VD=>YRSURF%YSD_VD, YSD_VN=>YRSURF%YSD_VN, &
 & LCHEM_LIGHT=>YRCHEM%LCHEM_LIGHT)

!     ------------------------------------------------------------------

!*         0.     INITIALIZATION 
!
!          0.1    Initialization of constants

! this should be moved to setup with some LCLOUDITER key in physics...
LL_CLOUDITER=.TRUE. .AND. (.NOT. LPHYLIN)

LLSLPHY = LSLPHY.AND.LSLAG
LLRAIN1D = .FALSE. ! key reserved for 1D var rain

! constants
ZRG=1.0_JPRB/RG
ZRCPD=1.0_JPRB/RCPD

! Some sort of security (I wonder why this is not in the setup)
IF (LEPCLD .AND. .NOT.(YA%LACTIVE.AND.YL%LACTIVE.AND.YI%LACTIVE)) THEN
  CALL ABOR1('CALLPAR: How did we get here?')
ENDIF


!          0.2.  Initialization of arrays

! Create the space for local structures, associate the pointers and initialize them
CALL LOCAL_ARRAYS_INI(KDIM, LLKEYS, AUXL, SURFL, PERTL, GEMSL,  &
 & PRAD,PAUX,PSURF,PGFL,PTENGFL)


! Create and associate keymask and the state and tendency variables
NULLIFY(ZSTATE_ARRG)
NULLIFY(ZSTATE_ARRL)
NULLIFY(ZSTATE_CLD)
CALL LOCAL_STATE_INI(KDIM, keymask, state_t0, state_tmp,  &
  & tendency_dyn, tendency_cml, tendency_tmp, tendency_vdf, tendency_loc, &
  & ZSTATE_ARRG,ZSTATE_ARRL, ZSTATE_CLD, &
  & PU, PV, PT ,PGFL, PTENGMV, PTENGFL)


! Initialize tendency_cml (as a copy of tendency_dyn)
CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK,PISTATE=tendency_dyn,POSTATE=tendency_cml)


!     ------------------------------------------------------------------

!*         1.     INITIAL COMPUTATIONS.
!                 ---------------------


!*       1.1   FIRST TIME-STEP
IF (NSTEP == NSTART) THEN
  !*        Clip specific humidity and cloud variables at initial time
  !            (this is specially important for radiation scheme)
  IF (LECLIPCLDT0) THEN
    DO JK=1,KDIM%KLEV
      DO JL=KDIM%KIDIA,KDIM%KFDIA
        state_t0%a(JL,JK)=MIN(MAX(state_t0%a(JL,JK),REPCLC),1.0_JPRB-REPCLC)
        state_t0%cld(JL,JK,NCLDQL)=MAX( state_t0%cld(JL,JK,NCLDQL), 0.0_JPRB )
        state_t0%cld(JL,JK,NCLDQI)=MAX( state_t0%cld(JL,JK,NCLDQI), 0.0_JPRB )
        state_t0%cld(JL,JK,NCLDQR)=MAX( state_t0%cld(JL,JK,NCLDQR), 0.0_JPRB )
        state_t0%cld(JL,JK,NCLDQS)=MAX( state_t0%cld(JL,JK,NCLDQS), 0.0_JPRB )
      ENDDO
    ENDDO
  ENDIF

  !   clip supersaturation and negative humidity
  IF (LECLIPQT0) THEN
    !   clip supersaturation
    CALL QSUPERSATCLIP(KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV, state_t0%T, state_t0%a, PAUX%PAPRSF, state_t0%q)
    !   clip negative humidity
    CALL QNEGAT &
       & ( KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV,&
       & TSPHY, state_t0%q , tendency_loc%q, PAUX%PRS1,&
       ! FLUX OUTPUTS, N.B. not used presently
       & FLUX%PFCQNG )

    CALL UPDATE_FIELDS(1,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV,&
       & PTA1=tendency_loc%q, PO1=state_t0%q)
  ENDIF

  ! set reasonable defaults for pseudohistoric variables
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    PSURF%PSD_VN(JL,YSD_VN%YTOP%MP)=1.0_JPRB
    PSURF%PSD_VN(JL,YSD_VN%YBAS%MP)=1.0_JPRB
    PSURF%PSD_VN(JL,YSD_VN%YACPR%MP)=0.0_JPRB
    PSURF%PSD_VN(JL,YSD_VN%YACCPR%MP)=0.0_JPRB
    PSURF%PSD_VD(JL,YSD_VD%YZ0F%MP)=PSURF%PSD_VF(JL,YSD_VF%YZ0F%MP)
    PSURF%PSD_VD(JL,YSD_VD%YLZ0H%MP)=PSURF%PSD_VF(JL,YSD_VF%YLZ0H%MP)
  ENDDO
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    PSURF%PSD_VN(JL,YSD_VN%YACPR%MP)=0.0_JPRB
    AUXL%IBASC(JL)=1
    AUXL%ITOPC(JL)=1
  ENDDO

  ! Quantity used in cloud scheme
  IF (LLSLPHY) THEN
    DO JK=1,KDIM%KLEV
      DO JL=KDIM%KIDIA,KDIM%KFDIA
        PSAVTEND(JL,JK,MSAT_SAVTEND)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

ENDIF

!   Various  initializations

!   Initialization of updated state state_tmp
IF (LPHYLIN) THEN
  ! Parallel physics - doing just coppy of state_t0 to state_tmp
  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK,PISTATE=state_t0,POSTATE=state_tmp)
ELSE
  ! Sequential physics, at the moment state_tmp updated by dynamics only. 
  CALL UPDATE_STATE(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
   &  PISTATE=state_t0,PTSTATE=tendency_cml,POSTATE=state_tmp)
ENDIF


! liquid water loading in environment neglected in convection
IF ((.NOT.LLSLPHY).AND.(YL%LACTIVE).AND.(YI%LACTIVE)) THEN
  AUXL%ZLISUM(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)=state_t0%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQL) &
    &                                           +state_t0%cld(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,NCLDQI)
ELSE
  AUXL%ZLISUM(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)=0.0_JPRB
ENDIF

!  Security for GEMS  
IF ((NGEMS > 0).AND.(NACTAERO > 0)) THEN
  DO JEXT=1,NACTAERO
    DO JK=1,KDIM%KLEV
      DO JL=KDIM%KIDIA,KDIM%KFDIA
        GEMSL%ZAEROP(JL,JK,JEXT) =MAX(0._JPRB, PGFL(JL,JK,YAERO(JEXT)%MP9_PH))
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF(( NVEXTRDYN>0 .AND. NUNDEFLD /=1 ).OR.( NVEXTRDYN>1 .AND. NUNDEFLD==1 )) THEN
  PSURF%PSD_XA(KDIM%KIDIA:KDIM%KFDIA,:,NVEXTR-NVEXTRDYN+1:NVEXTR)= &
                &        PSURF%PEXTRD(KDIM%KIDIA:KDIM%KFDIA,:,1:NVEXTRDYN)
ENDIF

!*       1.2   CHANGE UNITS/SCALINGS
DO JL=KDIM%KIDIA,KDIM%KFDIA
  GEMSL%ZAZ0M(JL)  = PSURF%PSD_VD(JL,YSD_VD%YZ0F%MP) /RG
  GEMSL%ZAZ0H(JL)  = EXP(PSURF%PSD_VD(JL,YSD_VD%YLZ0H%MP))
  SURFL%ZSNM1M(JL) = PSURF%PSP_SG(JL,YSP_SG%YF%MP9)
  SURFL%ZRSNM1M(JL)= PSURF%PSP_SG(JL,YSP_SG%YR%MP9)
  SURFL%ZWLM1M(JL) = PSURF%PSP_RR(JL,YSP_RR%YW%MP9)
  IF (PSURF%PSD_VF(JL,YSD_VF%YLSM%MP) > 0.5_JPRB) THEN
    PSURF%PHSTD (JL) = PSURF%PSD_VF(JL,YSD_VF%YGETRL%MP) /RG
    SURFL%ZHSDFOR(JL) = PSURF%PSD_VF(JL,YSD_VF%YSDFOR%MP)
  ELSE
    PSURF%PHSTD (JL) = 0._JPRB
    PSURF%PSD_VF(JL,YSD_VF%YSIG%MP) = 0._JPRB
    SURFL%ZHSDFOR(JL) = 0._JPRB 
  ENDIF
ENDDO

!*      1.3   AUXILLIARY VARIABLES FOR VDF, SRF AND SURFRAD
CALL SURFBC_LAYER(KDIM,PAUX,LLKEYS,PSURF,SURFL)

!*         1.7    RADIATION TRANSFER - INITIAL COMPUTATIONS
!                 -----------------------------------------

IF (NACTAERO /= 0) THEN
  IF (.NOT.LAERINIT) THEN
    !CALL SURFRAD_LAYER(KDIM, PAUX, state_t0, LLKEYS, AUXL, PSURF, SURFL) ! consistent with oper. radiation
    CALL SURFRAD_LAYER(KDIM, PAUX, state_tmp, LLKEYS, AUXL, PSURF, SURFL) 

    !*         1.8    PROGNOSTIC AEROSOLS - INITIAL COMPUTATIONS
    CALL AERINI_LAYER(KDIM, PAUX, state_tmp, PSURF, SURFL, GEMSL)
  ELSE
    GEMSL%ZCFLX(KDIM%KIDIA:KDIM%KFDIA, GEMSL%IAERO(1):GEMSL%IAERO(NACTAERO))=0._JPRB
    GEMSL%ZTENC(KDIM%KIDIA:KDIM%KFDIA, 1:KDIM%KLEV, GEMSL%IAERO(1):GEMSL%IAERO(NACTAERO))=0._JPRB     
  ENDIF
  IF (.NOT.LAERINIT) THEN
    CALL AERINI_LAYER(KDIM, PAUX, state_tmp, PSURF, SURFL, GEMSL)
!jjm  ELSE
!jjm    GEMSL%ZCFLX(KDIM%KIDIA:KDIM%KFDIA, GEMSL%IAERO(1):GEMSL%IAERO(NACTAERO))=0._JPRB
  ELSE
    GEMSL%ZCFLX(KDIM%KIDIA:KDIM%KFDIA, GEMSL%IAERO(1):GEMSL%IAERO(NACTAERO))=0._JPRB
    GEMSL%ZTENC(KDIM%KIDIA:KDIM%KFDIA, 1:KDIM%KLEV, GEMSL%IAERO(1):GEMSL%IAERO(NACTAERO))=0._JPRB     
  ENDIF

ENDIF

!       Full-Budget-Run: adiabatic tendencies

! Here tendency_cml = tendency_dyn but the former are secured also for YQ%LACTIVE=.F.
!write(NULOUT,fmt='(" before UF 2")')
IF (LBUD23) CALL UPDATE_FIELDS(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV, &
  & PTA1=tendency_cml%U, PO1=PSURF%PSD_XA(:,:,1),  &
  & PTA2=tendency_cml%V, PO2=PSURF%PSD_XA(:,:,2),  &
  & PTA3=tendency_cml%T, PO3=PSURF%PSD_XA(:,:,3),  &
  & PTA4=tendency_cml%Q, PO4=PSURF%PSD_XA(:,:,4) )


!*         2.     RADIATION TRANSFER
!                 ------------------

IF ( LERADI ) THEN

!*         2.1  FULL RADIATION COMPUTATIONS

!*         2.2 SURFACE BOUNDARY CONDITIONS
  IF (LERADS) THEN
    !CALL SURFRAD_LAYER(KDIM, PAUX, state_t0,LLKEYS, AUXL, PSURF, SURFL) ! this one is consistent with oper. radiation
    CALL SURFRAD_LAYER(KDIM, PAUX, state_tmp,LLKEYS, AUXL, PSURF, SURFL) 
  ELSE
    DO JSW=1,NTSW
      SURFL%ZALBD(KDIM%KIDIA:KDIM%KFDIA,JSW)=PSURF%PSD_VF(KDIM%KIDIA:KDIM%KFDIA,YSD_VF%YALBF%MP)
      SURFL%ZALBP(KDIM%KIDIA:KDIM%KFDIA,JSW)=PSURF%PSD_VF(KDIM%KIDIA:KDIM%KFDIA,YSD_VF%YALBF%MP)
    ENDDO
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      PSURF%PSD_VD(JL,YSD_VD%YALB%MP)=PSURF%PSD_VF(JL,YSD_VF%YALBF%MP)
      PSURF%PEMIS(JL)=PSURF%PSD_VF(1,YSD_VF%YEMISF%MP)
      SURFL%ZEMIR(JL)=PSURF%PSD_VF(1,YSD_VF%YEMISF%MP)
      SURFL%ZEMIW(JL)=PSURF%PSD_VF(1,YSD_VF%YEMISF%MP)
      AUXL%ZCCNL(JL)=RCCNLND
      AUXL%ZCCNO(JL)=RCCNSEA
    ENDDO
  ENDIF

  IFLAG=2
  CALL SATUR (KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KTDIA, KDIM%KLEV, &
   & PAUX%PAPRSF, state_t0%T, PDIAG%PQSAT, IFLAG)  

  IF ( (.NOT.LTWOTL.AND.(NSTEP == 1))&
     & .OR. MOD(NSTEP,NRADFR) == 0 .OR. LPHYLIN )    THEN  

!*         2.3 CLOUD

    ! Calculate cloud cover (total/high/medium/low) diagnostics
    ! and perform numerical security checks for radiation scheme
    IF (LEDCLD) THEN
      ! preliminar modification before prognostic scheme is again called
      ! during NL computation of 4D-Var
      !IF((LEPCLD) .OR. (LENCLD2)) THEN
      IF((LEPCLD) .OR. (LENCLD2 .AND. (LNCLIN .OR. (NSTEP /= NSTART)))) THEN
        CALL CLDPRG_LAYER(KDIM, PAUX, state_t0, PSURF,PRAD)
      ELSE
        CALL CLDDIA_LAYER(KDIM, PAUX, state_t0, AUXL, PDIAG, PSURF, PRAD)
      ENDIF
    ELSE
      DO JK=1,KDIM%KLEV
        DO JL=KDIM%KIDIA,KDIM%KFDIA
          PRAD%PNEB(JL,JK)=0.0_JPRB
          PRAD%PQLI(JL,JK)=0.0_JPRB
          PRAD%PQICE(JL,JK)=0.0_JPRB
        ENDDO
      ENDDO
    ENDIF

    !*        2.4 CALL RADIATION AT EVERY GRID POINT 
    IF (LPHYLIN .OR. LSCMEC) THEN
      CALL radiation_layer(KDIM,state_t0,PDIAG,PRAD,PAUX,AUXL,PSURF,SURFL)
    ENDIF

    ! Store the skin T seen by the full radiation timestep
    IF (.NOT. LPHYLIN .AND. .NOT. LSCMEC)  &
      &  PRAD%PEDRO(KDIM%KIDIA:KDIM%KFDIA)=PSURF%PSP_RR(KDIM%KIDIA:KDIM%KFDIA,YSP_RR%YT%MP9)

  ELSE
    DO JK=1,KDIM%KLEV
      DO JL=KDIM%KIDIA,KDIM%KFDIA
        PRAD%PNEB(JL,JK)=0.0_JPRB
        PRAD%PQLI(JL,JK)=0.0_JPRB
        PRAD%PQICE(JL,JK)=0.0_JPRB
      ENDDO
    ENDDO
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      FLUX%PFRSOC(JL,0)=0.0_JPRB
      FLUX%PFRTHC(JL,0)=0.0_JPRB
      FLUX%PFRSOC(JL,1)=0.0_JPRB
      FLUX%PFRTHC(JL,1)=0.0_JPRB
    ENDDO
  ENDIF

  ! Use the skin T from the last full radiation timestep
  IF (LPHYLIN .OR. LSCMEC) THEN
    AUXL%ZTSKRAD(KDIM%KIDIA:KDIM%KFDIA)=PSURF%PSP_RR(KDIM%KIDIA:KDIM%KFDIA,YSP_RR%YT%MP9)
  ELSE
    AUXL%ZTSKRAD(KDIM%KIDIA:KDIM%KFDIA)=PRAD%PEDRO(KDIM%KIDIA:KDIM%KFDIA)
  ENDIF

  !*         2.5  RADIATIVE FLUXES AT EVERY TIME-STEP
  CALL RADFLUX_LAYER(KDIM, PAUX, state_t0, PSURF, PRAD, AUXL, FLUX, tendency_loc)


  IF (LAERVISI) THEN
    CALL CLIMAER_LAYER(KDIM,PAUX,state_t0,PSURF,GEMSL) 
  ENDIF

  ! -- UV spectral fluxes at the surface at full radiation steps
  IF (MOD(NSTEP,NRADUV) == 0 .AND. LUVPROC) THEN
    CALL UVRADI_LAYER(KDIM, PAUX, AUXL, GEMSL, SURFL, state_t0, PDIAG, PSURF, PGFL)
  ENDIF

  !       Full-Budget-Run: radiation
  IF (LBUD23) CALL UPDATE_FIELDS(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV, &
    &   PTA1=tendency_loc%T,PO1=PSURF%PSD_XA(:,:,5))

  ! Update of tendency_cml after radiation
!write(NULOUT,fmt='(" before UF 4")')
  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK,POSTATE=tendency_cml, PA_T=tendency_loc%T)
ELSE
  ! By-passed radiation settings
  CALL NORADIATION(KDIM, PRAD, FLUX, AUXL, PSURF, SURFL)
ENDIF


! Extra diagnostics
IF (LECSRAD .AND. NCSRADF == 1) THEN
  CALL UPDATE_FIELDS(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,            &
   &               PTA1=PRAD%PHRSC,               PO1=PSURF%PSD_XA(:,:, 1),  &
   &               PTA2=PRAD%PHRLC,               PO2=PSURF%PSD_XA(:,:, 2),  &
   &               PTA3=PRAD%PHRSW,               PO3=PSURF%PSD_XA(:,:, 3),  &
   &               PTA4=PRAD%PHRLW,               PO4=PSURF%PSD_XA(:,:, 4),  &
   & LDV5=YA%LT1,  PTA5=state_t0%a,               PO5=PSURF%PSD_XA(:,:, 5),  &
   & LDV6=YI%LT1,  PTA6=state_t0%cld(:,:,NCLDQI), PO6=PSURF%PSD_XA(:,:, 6),  &
   & LDV7=YL%LT1,  PTA7=state_t0%cld(:,:,NCLDQL), PO7=PSURF%PSD_XA(:,:, 7),  &
   &               PTA8=state_t0%T,               PO8=PSURF%PSD_XA(:,:, 8),  &
   &               PTA9=state_t0%q,               PO9=PSURF%PSD_XA(:,:, 9),  &
   &               PTA10=state_t0%u,              PO10=PSURF%PSD_XA(:,:,10), &
   &               PTA11=state_t0%v,              PO11=PSURF%PSD_XA(:,:,11), &
   &               PTA12=PAUX%PVERVEL,            PO12=PSURF%PSD_XA(:,:,12), &
   & LDV13=LEO3CH, PTA13=state_t0%o3,             PO13=PSURF%PSD_XA(:,:,13))

  !==========================================
  !-- for debug, compute the annual incident solar radiation
  ZSEASON=REA*REA/(RDEASO*RDEASO)
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    PRAD%PINCSR0(JL)=PRAD%PINCSR(JL)/ZSEASON
  ENDDO
  !==========================================

  AUXL%IEXT3D=14
  ! 2D fields
   
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    PSURF%PSD_XA(JL, 1,14)=PSURF%PSD_XA(JL, 1,14)+PRAD%PINCSR(JL)    * TSPHY
    PSURF%PSD_XA(JL, 2,14)=PSURF%PSD_XA(JL, 2,14)+PSURF%PSD_VD(JL,YSD_VD%YTCC%MP)* TSPHY
    PSURF%PSD_XA(JL, 3,14)=PSURF%PSD_XA(JL, 3,14)+PSURF%PSP_RR(JL,YSP_RR%YT%MP9)* TSPHY
    PSURF%PSD_XA(JL, 4,14)=PSURF%PSD_XA(JL, 4,14)+PAUX%PAPRS(JL,KDIM%KLEV)* TSPHY
    PSURF%PSD_XA(JL, 5,14)=PSURF%PSD_XA(JL, 5,14)+FLUX%PFRSOD(JL)    * TSPHY
    PSURF%PSD_XA(JL, 6,14)=PSURF%PSD_XA(JL, 6,14)+FLUX%PFRTHD(JL)    * TSPHY
    PSURF%PSD_XA(JL, 7,14)=PSURF%PSD_XA(JL, 7,14)+FLUX%PFRSODC(JL)   * TSPHY
    PSURF%PSD_XA(JL, 8,14)=PSURF%PSD_XA(JL, 8,14)+FLUX%PFRTHDC(JL)   * TSPHY
  ENDDO
ELSE
  AUXL%IEXT3D=0
ENDIF


!-- additional aerosol diagnostics during MACC forecasts
IF (LAERDIAG1) THEN
  CALL AERDIAG_LAYER(KDIM, GEMSL, PAUX, state_t0, PDIAG, AUXL, PSURF)
ENDIF


!*         2.8 SAVE NET RADIATION AT THE SURFACE FOR THE SURFACE ANALYSIS (SEKF)

IF (LUSEKF_REF.AND.LUSE_JATM) THEN
! save net radiation at the surface from the unperturbed first sEKF model run
  IF (N_SEKF_PT==0) THEN
    IBLK=(KDIM%KSTGLO-1)/KDIM%KLON + 1
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      FKF_SURF_SO(JL,IBLK,NSTEP) = FLUX%PFRSO(JL,KDIM%KLEV)
      FKF_SURF_TH(JL,IBLK,NSTEP) = FLUX%PFRTH(JL,KDIM%KLEV)
    ENDDO
  ENDIF
! replace radiation with the unperturbed first sEKF values
  IF (N_SEKF_PT>0) THEN
    IBLK=(KDIM%KSTGLO-1)/KDIM%KLON + 1
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      FLUX%PFRSO(JL,KDIM%KLEV) = FKF_SURF_SO(JL,IBLK,NSTEP)
      FLUX%PFRTH(JL,KDIM%KLEV) = FKF_SURF_TH(JL,IBLK,NSTEP)
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*         3.     VERTICAL EXCHANGE OF U,V,T,Q BY TURBULENCE AND
!*                 ----------------------------------------------
!*                     GRAVITY WAVE DRAG PARAMETERISATION

IF ( LEGWDG ) THEN
  !*         3.1     CALL GWD TO EVALUATE TENDENCY COEFFICIENTS
  CALL GWDRAG_LAYER(KDIM, PAUX, state_t0, PSURF, AUXL)
ELSE
  CALL NOGWDRAG(KDIM, FLUX, PDIAG, AUXL)
ENDIF

!*         3.2 Evaluate GWD and VDF tendencies jointly
IF ( LEVDIF ) THEN

  IF (LNEMOLIMTHK) THEN
    CALL ICESTATENEMO(KDIM%KSTGLO,KDIM%KIDIA,KDIM%KFDIA, &
      & PTHKICE=SURFL%ZTHKICE(KDIM%KIDIA:KDIM%KFDIA),PSNTICE=SURFL%ZSNTICE(KDIM%KIDIA:KDIM%KFDIA))
  ENDIF

  IF (LPHYLIN) THEN
    ! Simplified scheme
    CALL TURBULENCE_S_LAYER(KDIM, PAUX, state_t0, tendency_cml, AUXL,  GEMSL, PSURF, SURFL, FLUX, PDIAG, tendency_loc)
  ELSE
    ! Full scheme
    CALL TURBULENCE_LAYER(KDIM, PAUX, state_t0, tendency_cml, PRAD, &
      &  AUXL, GEMSL, PSURF, SURFL, FLUX, PDIAG, PERTL, LLKEYS, PDDHS, tendency_loc)
  ENDIF

  ! Increment the tendency_cml by local tendencies from GWD+VDF
  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV, KEYMASK, &
   & POSTATE=tendency_cml, PA_T=tendency_loc%T, PA_q=tendency_loc%q, PA_ql=tendency_loc%cld(:,:,NCLDQL), &
   & PA_qi=tendency_loc%cld(:,:,NCLDQI), PA_a=tendency_loc%a, PA_u=tendency_loc%u, PA_v=tendency_loc%v)

  ! Add cloud contribution to T and q when there is no prognostic cloud quantity
  IF (.NOT. LEPCLD) THEN
    DO JK=1,KDIM%KLEV
      DO JL=KDIM%KIDIA,KDIM%KFDIA
        tendency_cml%q(JL,JK) = tendency_cml%q(JL,JK)   + tendency_loc%cld(JL,JK,NCLDQL) &
         &                                              + tendency_loc%cld(JL,JK,NCLDQI)
        tendency_cml%T(JL,JK) = tendency_cml%T(JL,JK)   -  &
         &  ( RLVTT*tendency_loc%cld(JL,JK,NCLDQL) + RLSTT*tendency_loc%cld(JL,JK,NCLDQI) ) &
         &   / ( RCPD * ( 1.0_JPRB + RVTMP2 * state_t0%q(JL,JK) ) )  
      ENDDO
    ENDDO
  ENDIF

  ! storing contribution of VDIF (used in diagnostics and SLPHY)
  CALL UPDATE_STATE (2,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, KEYMASK, &
   &  PISTATE=tendency_loc, POSTATE=tendency_vdf)

ELSE

!*         3.1     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED. 
!*                 note, computations if gwd by-passed are handled above
  CALL NOTURBULENCE(KDIM, PDIAG,FLUX,PSURF,SURFL,AUXL,PDDHS)

ENDIF

!       Full-Budget-Run: vertical diffusion + gravity wave drag

IF(LBUD23.AND.(LEVDIF.OR.LEGWDG)) THEN
!write(NULOUT,fmt='(" before UF 6")')
  CALL UPDATE_FIELDS(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,              &
   &              PTA1=tendency_loc%u, PO1=PSURF%PSD_XA(:,:,6),                &
   &              PTA2=tendency_loc%v, PO2=PSURF%PSD_XA(:,:,7),                &
   &              PTA3=tendency_loc%T, PO3=PSURF%PSD_XA(:,:,8),                &
   &              PTA4=tendency_loc%q, PO4=PSURF%PSD_XA(:,:,9),                &
   &              PTA5=AUXL%ZSOTEU, PO5=PSURF%PSD_XA(:,:,10),                  &
   &              PTA6=AUXL%ZSOTEV, PO6=PSURF%PSD_XA(:,:,11),                  &
   & LDV7=YL%LT1, PTA7=tendency_loc%cld(:,:,NCLDQL), PO7=PSURF%PSD_XA(:,:,21), &
   & LDV8=YI%LT1, PTA8=tendency_loc%cld(:,:,NCLDQI), PO8=PSURF%PSD_XA(:,:,22))
ENDIF

! Stored quantities for 1D var
!write(NULOUT,fmt='(" before UF 7")')
IF (LERAIN) CALL UPDATE_FIELDS(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV, &
 & PI1=tendency_cml%T,PO1=PDIAG%PZTENT, PI2=tendency_cml%q,PO2=PDIAG%PZTENQ)

! WRITE(NULERR,FMT='(''callpar after vdiff'')')

!     ------------------------------------------------------------------

IF ( LLSLPHY ) THEN
  IF (NGEMS > 0 .OR. NCHEM > 0) THEN
    DO ITRC=1,GEMSL%ITRAC
      DO JK=1,KDIM%KLEV
        DO JL=KDIM%KIDIA,KDIM%KFDIA
          GEMSL%ZCEN(JL,JK,ITRC)=GEMSL%ZCEN(JL,JK,ITRC)+GEMSL%ZTENC(JL,JK,ITRC) *TSPHY
        ENDDO
      ENDDO
    ENDDO
  ENDIF
ENDIF

!          4.4  SAVE TENDENCIES IF THE SDAS sEKF ANALYSIS IS PERFORMED

IF (LUSEKF_REF.AND.LUSE_JATM) CALL UPDATE_FIELDS(2,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, &
  & PI1=tendency_cml%T, PO1=ZT_SAVE_KF,   PI2=tendency_cml%q, PO2=ZQ_SAVE_KF, &
  & PI3=tendency_cml%u, PO3=ZU_SAVE_KF,   PI4=tendency_cml%v, PO4=ZV_SAVE_KF)

!     ------------------------------------------------------------------

!*         5a.     get the aerosols to pass down to the cloud schemes
!                  ------------------------------------------------------

IF (NAERCLD > 0) THEN
  CALL AER_CLOUD_LAYER(KDIM, PAUX, state_t0, PDIAG, GEMSL, AUXL)
ELSE
  ! routine is by-passed
  AUXL%ZLCRIT_AER(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)=0.0_JPRB
  AUXL%ZICRIT_AER(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)=0.0_JPRB
  AUXL%ZRE_LIQ(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)=0.0_JPRB
  AUXL%ZRE_ICE(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)=0.0_JPRB
  AUXL%ZCCN(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)=0.0_JPRB
  AUXL%ZNICE(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV)=0.0_JPRB
ENDIF

!     ------------------------------------------------------------------

!*         5a.     FIRST GUESS CALL OF CLOUD SCHEME 
!                  TO DETERMINE PRELIMINARY ENTRY PROFILES FOR CONVECTION
!                  ------------------------------------------------------

IF (LL_CLOUDITER) THEN 

  IF ( LECOND .AND. .NOT. LENCLD2) THEN
    
    !*         5a.1    CALL COND
    CALL COND_LAYER(KDIM, KEYMASK, PAUX, state_t0, tendency_cml, FLUX, tendency_loc)
    
  ELSEIF( LENCLD2 .AND. .NOT. LEPCLD ) THEN

    !*         5a.2    CALL CLOUDST
    CALL CLOUD_S_LAYER(KDIM, LLRAIN1D, KEYMASK, PAUX, state_t0, tendency_cml, &
      &  AUXL, FLUX, PDIAG, tendency_loc)

  ELSEIF( LEPCLD ) THEN

    ! First guess call to relevant parts of the cloud scheme, controlled by logical LLMAINCALL
    LLMAINCALL=.FALSE. ! This is not the main call to cloudsc

    !*           5a.3 CALL CLOUDSC
    CALL UPDATE_STATE(2, KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, KEYMASK, &
     & PISTATE=tendency_cml, POSTATE=tendency_tmp)
    CALL CLOUD_LAYER(KDIM,  LLSLPHY,  LLMAINCALL, PAUX, state_t0, tendency_cml, tendency_tmp, tendency_dyn, &
     & tendency_vdf, PRAD, PSAVTEND(1,1,MSAT_SAVTEND),PSURF, LLKEYS, AUXL, FLUX, PDIAG,  tendency_loc)

  ELSE 
    tendency_loc%T(:,:)=0._JPRB
    tendency_loc%q(:,:)=0._JPRB
  ENDIF

  !  Bit of cooking  for T and q
  DO JK=1,KDIM%KLEV
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      tendency_loc%T(JL,JK)=tendency_loc%T(JL,JK)*0.5_JPRB
      tendency_loc%q(JL,JK)=tendency_loc%q(JL,JK)*0.5_JPRB
    ENDDO
  ENDDO

ELSE

  DO JK=1,KDIM%KLEV
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      tendency_loc%T(JL,JK)=0._JPRB
      tendency_loc%q(JL,JK)=0._JPRB
    ENDDO
  ENDDO

ENDIF  ! LL_CLOUDITER


! Temporary tendency to be used in convection scheme
!  The first call of cloud gives only updates of T and q
CALL UPDATE_STATE(2, KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, KEYMASK, &
 & PISTATE=tendency_cml, POSTATE=tendency_tmp, PA_T=tendency_loc%T, PA_q=tendency_loc%q)

! Define state_tmp based on tendency_tmp (containing dyn, VDF+GWD, radiation
!    and first guess of cloud)
IF (.NOT. LPHYLIN) CALL UPDATE_STATE(1,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, KEYMASK, &
   & PISTATE=state_t0, PTSTATE=tendency_tmp, POSTATE=state_tmp)


!     ------------------------------------------------------------------
    
!*         5.     CONVECTION PARAMETRIZATION
!                 --------------------------

!       WRITE CUMULUS CONVECTION 

! WRITE(NULERR,FMT='(''callpar before convection'')')

IF (LECUMF) THEN
  
  IF (LCUCONV_CA.AND.LMFCUCA) THEN
    !Perturb T and Q input profile to convection scheme if CA is active
    CALL CONVECTION_CA_LAYER(KDIM,PAUX, state_tmp, tendency_tmp,PPERT2, PERTL)
  ENDIF
     
  !*    5.1    CALL CONVECTION SCHEME
  IF (.NOT.LECUMFS) THEN
    ! TIEDTKE'S MASS FLUX CONVECTION SCHEME
    CALL CONVECTION_LAYER(KDIM, LLSLPHY, state_t0, tendency_cml, tendency_tmp, PAUX, &
     &  LLKEYS, PDIAG, AUXL, PERTL, FLUX, PSURF, GEMSL, tendency_loc)
  ELSE
    ! SIMPLIFIED MASS FLUX CONVECTION SCHEME (P. Lopez)
    CALL CONVECTION_S_LAYER(KDIM, LLSLPHY, LLRAIN1D, state_t0, tendency_tmp, PAUX, &
     & LLKEYS, PDIAG, AUXL, FLUX, PSURF, GEMSL, tendency_loc)
  ENDIF

  ! CALCULATE TOTAL AND CLOUD-TO-GROUND LIGHTNING FREQUENCIES
  IF (LCHEM_LIGHT) THEN 
    CALL LIGHTNING_LAYER(KDIM, PAUX, LLKEYS, state_t0, AUXL, PDIAG, FLUX, PGFL(:,:,YEXT(2)%MP))
  ENDIF

  ! UPDATE BACKSCATTER RELATED FIELDS
  IF (LSTOPH_SPBS.or.LSTOPH_CASBS.or.LVORTCON) THEN
    ! NOTE: 1/ Input state_tmp not yet updated by convection
    !       2/ Output applies directly to tendency_loc which are then INOUT here
    CALL BACKSCATTER_LAYER(KDIM, PAUX, AUXL, state_t0, state_tmp, PPERT, PPERT2, PERTL, PDIAG, PSURF, &
      &  tendency_loc)
  ENDIF

  ! Add convective contribution to wind gusts (has to be between convection and CUANCAPE2 
  ! for time step consistency).
  ! Note also that state_tmp%u,v is not updated by convection (it only contains explicit 
  ! dynamics and VDF contributions). 
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    IF(PDIAG%PCAPE(JL)>50._JPRB.AND.AUXL%ITYPE(JL)==1) THEN
      PDIAG%PI10FG(JL)=PDIAG%PI10FG(JL)+0.6_JPRB* &
        &  MAX(0.0_JPRB,(SQRT(state_tmp%u(JL,NJKT4)**2+state_tmp%v(JL,NJKT4)**2) &
        &               -SQRT(state_tmp%u(JL,NJKT3)**2+state_tmp%v(JL,NJKT3)**2)))
     ENDIF
  ENDDO


  !   Recompute CAPE every hour for storage on MARS, erase PCAPE
  !   computed previously
  IF(MOD(NSTEP*TSPHY,RHOUR)==0.0_JPRB.OR.NSTEP==NSTART)  THEN
     CALL CUANCAPE2(KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV,&
        & PAUX%PRSF1, PAUX%PRS1,  state_t0%T, state_t0%q,  PDIAG%PCAPE, PDIAG%PCIN)
  ELSE
    ! In any case PCIN must be initialized - else Ops fail in DDH.
    PDIAG%PCIN(:) = 0.0_JPRB
  ENDIF


  !  Initialisations/seeding for convective Cellular Automaton and extra-field output
  IF (LCUCONV_CA.AND.LMFCUCA) THEN
    IF(MOD(NSTEP*TSPHY,3600._JPRB)==0.0_JPRB.OR.NSTEP==NSTART)  THEN
      !calculate number of lives for newborn cells if CA is active
      WHERE (PDIAG%PCIN(KDIM%KIDIA:KDIM%KFDIA)<400.0_JPRB)
        PPERT2%PCAPECONVCA(KDIM%KIDIA:KDIM%KFDIA)=REAL(NLIVES,JPRB)
      ELSEWHERE
        PPERT2%PCAPECONVCA(KDIM%KIDIA:KDIM%KFDIA)=0.0_JPRB
      ENDWHERE
    ENDIF
    IF (LEXTRAFIELDS)  PSURF%PSD_X2(KDIM%KIDIA:KDIM%KFDIA,1)=PPERT2%PCUCONVCA(KDIM%KIDIA:KDIM%KFDIA)
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      PPERT2%PNLCONVCA(JL)=PPERT2%PCAPECONVCA(JL)
      IF(AUXL%ITYPE(JL)==1 .AND. PPERT2%PNLCONVCA(JL) > 1 ) THEN
        PPERT2%PCUCONVCA(JL)=1 !nlives
      ELSE
        PPERT2%PCUCONVCA(JL)=0
      ENDIF
    ENDDO
  ENDIF

  !       Full-Budget-Run: cumulus convection
  IF (LBUD23) THEN
    CALL UPDATE_FIELDS(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,  &
      & PTA1=tendency_loc%u, PO1=PSURF%PSD_XA(:,:,13),               &
      & PTA2=tendency_loc%v, PO2=PSURF%PSD_XA(:,:,14),               &
      & PTA3=tendency_loc%T, PO3=PSURF%PSD_XA(:,:,15),               &
      & PTA4=tendency_loc%q, PO4=PSURF%PSD_XA(:,:,16),               &
      & PTA5=FLUX%PFPLCL(:,1:KDIM%KLEV), PO5=PSURF%PSD_XA(:,:,17), &
      & PTA6=FLUX%PFPLCN(:,1:KDIM%KLEV), PO6=PSURF%PSD_XA(:,:,18) )
    CALL UPDATE_FIELDS (2,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, 1,  &
      & PI1=REAL(AUXL%ICTOP,JPRB), PO1=PSURF%PSD_XA(:,1,25),     &
      & PI2=REAL(AUXL%ICBOT,JPRB), PO2=PSURF%PSD_XA(:,2,25),     &
      & PI3=REAL(AUXL%ITYPE,JPRB), PO3=PSURF%PSD_XA(:,3,25))
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      SELECT CASE (AUXL%ITYPE(JL))
      CASE (1)
        PSURF%PSD_XA(JL,4,25) = PSURF%PSD_XA(JL,4,25) + 1.0_JPRB
      CASE (2)
        PSURF%PSD_XA(JL,5,25) = PSURF%PSD_XA(JL,5,25) + 1.0_JPRB
      CASE (3)
        PSURF%PSD_XA(JL,6,25) = PSURF%PSD_XA(JL,6,25) + 1.0_JPRB
      END SELECT
    ENDDO
  ENDIF

  !*    5.2    SET CONVECTIVE CLOUD PARAMETERS FOR NEXT TIME-STEP
  DO JL=KDIM%KIDIA,KDIM%KFDIA
    PSURF%PSD_VN(JL,YSD_VN%YTOP%MP)=REAL ( AUXL%ITOPC(JL),JPRB)  + 0.01_JPRB
    PSURF%PSD_VN(JL,YSD_VN%YBAS%MP)=REAL ( AUXL%IBASC(JL),JPRB)  + 0.01_JPRB
  ENDDO

  !     ------------------------------------------------------------------

  ! Increment tendencies after convection
  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
    & POSTATE=tendency_cml, PA_T=tendency_loc%T, PA_q=tendency_loc%q, PA_u=tendency_loc%u, PA_v=tendency_loc%v)

  ! Increment temporary tendencies (used as input to cloud) after convection
  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
    & POSTATE=tendency_tmp, PA_T=tendency_loc%T, PA_q=tendency_loc%q, PA_u=tendency_loc%u, PA_v=tendency_loc%v)

ELSE    

  !*         5.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
  CALL NOCONVECTION(KDIM,FLUX,LLKEYS,PDIAG,AUXL)

ENDIF

! WRITE(NULERR,FMT='(''callpar after convection'')')

!     ------------------------------------------------------------------

!*         6.     LARGE SCALE WATER PHASE CHANGES
!                 -------------------------------

!       WRITE LARGE SCALE CONDENSATION INCREMENT 

IF ( LECOND .AND. .NOT. LENCLD2) THEN

  !*         6.1    CALL COND
  CALL COND_LAYER(KDIM, KEYMASK, PAUX, state_t0, tendency_tmp, FLUX, tendency_loc)

ELSEIF( LENCLD2 .AND. .NOT. LEPCLD ) THEN

  !*           6.2 CALL CLOUDST
  CALL CLOUD_S_LAYER(KDIM, LLRAIN1D, KEYMASK, PAUX, state_t0, tendency_tmp, &
    &  AUXL, FLUX, PDIAG, tendency_loc)

  ! A bit incompatible arrangement (state_t0 should not be overwritten here)
  ! but comes up with the fact, that in this case the GFL structure (of t0) is used by
  ! diagnostics cloudiness.
  CALL UPDATE_FIELDS(2,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, &
   & LDV1=YA%LACTIVE, PI1=AUXL%ZPATMP, PO1=state_t0%a,               &
   & LDV2=YL%LACTIVE, PI2=AUXL%ZPLTMP, PO2=state_t0%cld(:,:,NCLDQL), &
   & LDV3=YL%LACTIVE, PI3=AUXL%ZPLTMP, PO3=PGFL(:,:,YL%MP9_PH),      &
   & LDV4=YI%LACTIVE, PI4=AUXL%ZPLSMP, PO4=state_t0%cld(:,:,NCLDQI), &
   & LDV5=YI%LACTIVE, PI5=AUXL%ZPLSMP, PO5=PGFL(:,:,YI%MP9_PH) )


ELSEIF( LEPCLD ) THEN

  ! This is the main call to the cloud scheme
  LLMAINCALL = .TRUE.

  !*           6.2 CALL CLOUDSC
  CALL CLOUD_LAYER(KDIM,  LLSLPHY,  LLMAINCALL, PAUX, state_t0, tendency_cml, tendency_tmp, tendency_dyn, &
   & tendency_vdf, PRAD, PSAVTEND(1,1,MSAT_SAVTEND),PSURF, LLKEYS, AUXL, FLUX, PDIAG,  tendency_loc)

ELSE

  !*         6.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
  CALL NOCLOUD(KDIM, KEYMASK, FLUX, tendency_loc) 
 
ENDIF

! Increment cumulated tendencies after cloud scheme
CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
  & POSTATE=tendency_cml,PA_T=tendency_loc%T,PA_q=tendency_loc%q,PA_ql=tendency_loc%cld(:,:,NCLDQL), &
  & PA_qi=tendency_loc%cld(:,:,NCLDQI),PA_qr=tendency_loc%cld(:,:,NCLDQR),PA_qs=tendency_loc%cld(:,:,NCLDQS), &
  & PA_a=tendency_loc%a)

!      output for coupled CTM 
IF ( NGRG_CPLO4 > 0 .AND. NGFL_EXT == 4) THEN
  DO JK=1,KDIM%KLEV
    !     Convection
    WHERE (LLKEYS%LLCUM(KDIM%KIDIA:KDIM%KFDIA))
      PGFL(KDIM%KIDIA:KDIM%KFDIA,JK,YEXT(1)%MP)=PDIAG%PMFU(KDIM%KIDIA:KDIM%KFDIA,JK)
      PGFL(KDIM%KIDIA:KDIM%KFDIA,JK,YEXT(2)%MP)=PDIAG%PMFD(KDIM%KIDIA:KDIM%KFDIA,JK)
      PGFL(KDIM%KIDIA:KDIM%KFDIA,JK,YEXT(3)%MP)=PDIAG%PMFUDE_RATE(KDIM%KIDIA:KDIM%KFDIA,JK)
      PGFL(KDIM%KIDIA:KDIM%KFDIA,JK,YEXT(4)%MP)=PDIAG%PMFDDE_RATE(KDIM%KIDIA:KDIM%KFDIA,JK)
    ENDWHERE
  ENDDO
ENDIF

!       Full-Budget-Run: cloud

IF (LBUD23) CALL UPDATE_FIELDS(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,        &
 &              PTA1=tendency_loc%T,               PO1=PSURF%PSD_XA(:,:,19), &
 &              PTA2=tendency_loc%q,               PO2=PSURF%PSD_XA(:,:,20), &
 & LDV3=YL%LT1, PTA3=tendency_loc%cld(:,:,NCLDQL), PO3=PSURF%PSD_XA(:,:,21), &
 & LDV4=YI%LT1, PTA4=tendency_loc%cld(:,:,NCLDQI), PO4=PSURF%PSD_XA(:,:,22), &
 &              PTA5=FLUX%PFPLSL(:,1:KDIM%KLEV)  , PO5=PSURF%PSD_XA(:,:,23), &
 &              PTA6=FLUX%PFPLSN(:,1:KDIM%KLEV)  , PO6=PSURF%PSD_XA(:,:,24))

!      Cloud Diagnostics (Base, zero degree level, CIndices)

IF(MOD(NSTEP*TSPHY,RHOUR)==0.0_JPRB.OR.NSTEP==NSTART)  THEN

  CALL DIAG_CLOUDS &
   & ( KDIM%KIDIA,  KDIM%KFDIA,  KDIM%KLON,   KDIM%KLEV,  &
   &   LLKEYS%LLCUM,  AUXL%ICBOT,  PAUX%PRSF1,  PAUX%PGEOM1, PAUX%PGEOMH,&
   &   state_t0%T,     state_t0%q,     state_t0%cld(:,:,NCLDQL),     state_t0%cld(:,:,NCLDQI),    state_t0%a,&
   &   PDIAG%PCBASE, PDIAG%P0DEGL, PDIAG%PCONVIND )

ELSE
  ! Those fields must be initialized in any case - else Ops fail in DDH.
  PDIAG%PCBASE   =0.0_JPRB
  PDIAG%P0DEGL   =0.0_JPRB
  PDIAG%PCONVIND =0.0_JPRB
ENDIF

!      Diagnostics for diurnal cycle

IF(LBUDCYCLE) THEN
  CALL DIAG_DCYCLE &
   & ( KDIM%KIDIA,  KDIM%KFDIA,  KDIM%KLON,   KDIM%KLEV,  &
   &   KDIM%KLEVX,  KDIM%KFLDX,  TSPHY,&
   &   PAUX%PRS1,   FLUX%PFPLCL, FLUX%PFPLCN, FLUX%PFPLSL, FLUX%PFPLSN,&
   &   FLUX%PDIFTS, FLUX%PDIFTQ, FLUX%PFRTH,  FLUX%PFRTHC,&
   &   state_t0%cld(:,:,NCLDQL),     state_t0%cld(:,:,NCLDQI),     PSURF%PSP_RR(:,YSP_RR%YT%MP9), &
   &   PSURF%PSD_VD(:,YSD_VD%Y2T%MP),  PSURF%PQCFL,&
   &   PSURF%PSD_XA )
ENDIF

!     ------------------------------------------------------------------

!          7.0 WARNER-McINTYRE-SCINOCCA NON-OROGRAPHIC GRAVITY WAVE SCHEME

!  Note call could possibly already be placed after diffusion if coupling with 
!  with precip or CAPE not necessary, but calling at end of processes preferable

IF ( LEGWWMS ) THEN

  ! Computation acctivated upon an intermittency frequency
  IF(MOD(NSTEP*TSPHY,GTPHYGWWMS)==0.0_JPRB.OR.NSTEP==NSTART) THEN

    ! Update state 
    IF (.NOT. LPHYLIN) CALL UPDATE_STATE(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
      & PISTATE=state_t0, PTSTATE=tendency_cml, POSTATE=state_tmp)

    ! call the  Warner-McIntyrE-Scinocca non-orographic gravity wave scheme
    IF (LPHYLIN) THEN
      CALL GWDRAGWMS_S_LAYER(KDIM, state_tmp, PAUX, FLUX, PGFL)
    ELSE
      CALL GWDRAGWMS_LAYER  (KDIM, state_tmp, PAUX, FLUX, PGFL)
    ENDIF

  ENDIF

  ! Compute the process tendency, either from stored or from freshly updated quantities
  DO JK=1,KDIM%KLEV
     DO JL=KDIM%KIDIA,KDIM%KFDIA
        tendency_loc%T(JL,JK)=-( state_tmp%u(JL,JK)*PGFL(JL,JK,YNOGW(1)%MP)  &
             &                  +state_tmp%v(JL,JK)*PGFL(JL,JK,YNOGW(2)%MP) )*ZRCPD
        tendency_loc%u(JL,JK)=PGFL(JL,JK,YNOGW(1)%MP)
        tendency_loc%v(JL,JK)=PGFL(JL,JK,YNOGW(2)%MP)
     ENDDO
  ENDDO

  ! Increment tendency_cml by non orographic GW
  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
    & POSTATE=tendency_cml, PA_T=tendency_loc%T, PA_u=tendency_loc%u, PA_v=tendency_loc%v )

  ! add to Diff and oro GWD
  IF (LBUD23) CALL UPDATE_FIELDS(1, KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, &
   & PTA1=tendency_loc%u,  PO1=PSURF%PSD_XA(:,:,10), &
   & PTA2=tendency_loc%v,  PO2=PSURF%PSD_XA(:,:,11), &
   & PTA3=tendency_loc%T,  PO3=PSURF%PSD_XA(:,:,12))
  
ENDIF

!     ------------------------------------------------------------------

IF (LUSEKF_REF.AND.LUSE_JATM) THEN
! compute and save tendency increments from the unperturbed first sEKF model run
  IF (N_SEKF_PT==0) THEN
    IBLK=(KDIM%KSTGLO-1)/KDIM%KLON + 1
    CALL UPDATE_FIELDS(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,       &
     &  PI1=tendency_cml%T, PS1=ZT_SAVE_KF, PO1=FKF_TENT(:,:,IBLK,NSTEP), &
     &  PI2=tendency_cml%Q, PS2=ZQ_SAVE_KF, PO2=FKF_TENQ(:,:,IBLK,NSTEP), &
     &  PI3=tendency_cml%U, PS3=ZU_SAVE_KF, PO3=FKF_TENU(:,:,IBLK,NSTEP), &
     &  PI4=tendency_cml%V, PS4=ZV_SAVE_KF, PO4=FKF_TENV(:,:,IBLK,NSTEP))
  ENDIF
! replace tendency increments with the unperturbed first sEKF increments
  IF (N_SEKF_PT>0) THEN
    IBLK=(KDIM%KSTGLO-1)/KDIM%KLON + 1
    CALL UPDATE_FIELDS(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,       &
     &  PI1=FKF_TENT(:,:,IBLK,NSTEP), PA1=ZT_SAVE_KF, PO1=tendency_cml%T, &
     &  PI2=FKF_TENQ(:,:,IBLK,NSTEP), PA2=ZQ_SAVE_KF, PO2=tendency_cml%Q, &
     &  PI3=FKF_TENU(:,:,IBLK,NSTEP), PA3=ZU_SAVE_KF, PO3=tendency_cml%U, &
     &  PI4=FKF_TENV(:,:,IBLK,NSTEP), PA4=ZV_SAVE_KF, PO4=tendency_cml%V)
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*         6.5     DUCTING DIAGNOSTICS
!                 -------------------

IF (LDUCTDIA) THEN
  CALL DUCTDIA_LAYER(KDIM, PAUX, state_t0, PSURF)
ENDIF

!*         6.6     100M WIND DIAGNOSTICS
!                 ----------------------

CALL VDFVINT(KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,&
 & state_t0%u  ,state_t0%v  ,PAUX%PGEOM1, 100._JPRB,&
 ! OUTPUTS
 & PSURF%PSD_VD(:,YSD_VD%Y100U%MP), PSURF%PSD_VD(:,YSD_VD%Y100V%MP) )

!     ------------------------------------------------------------------

!*         8.     PROGNOSTIC AEROSOL SOURCES - END
!                 --------------------------------

! Update od prognostic vatiables used in the subsequent computation
! The actual state is consistent with tendencies, i.e. doesn't contain the information from the
!   first cloud pass...
IF (.NOT. LPHYLIN) CALL UPDATE_STATE(1,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, KEYMASK, &
 & PISTATE=state_t0, PTSTATE=tendency_cml, POSTATE=state_tmp )

DO JL=KDIM%KIDIA,KDIM%KFDIA
  GEMSL%ZPRAERS(JL)=0._JPRB
ENDDO

IF (NACTAERO /=0 ) THEN

  IF (.NOT.LAERINIT) THEN
    CALL AER_PHY3_LAYER(KDIM, PAUX, state_tmp, SURFL, AUXL, PGFL, PSURF, FLUX, GEMSL, PRAD)
  ELSE
    GEMSL%ZTENC(KDIM%KIDIA:KDIM%KFDIA, 1:KDIM%KLEV, GEMSL%IAERO(1):GEMSL%IAERO(NACTAERO))=0._JPRB     
  ENDIF

ENDIF

!*         8.1    DIAGNOSTIC OF VISIBILITY
!                 ------------------------

IF (LAERVISI) THEN
  CALL RADVIS_LAYER(KDIM,PAUX,state_tmp,GEMSL,PDIAG)
ENDIF

!     ------------------------------------------------------------------

!*         9.     METHANE OXIDATION AND PHOTOLYSIS AND MORE CHEMISTRY 
!                 --------------------------------

IF(LEMETHOX) THEN

  tendency_loc%q(:,:)= 0._JPRB

  CALL METHOX(KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, state_tmp%q, tendency_loc%q, PAUX%PRSF1 )

  ! Increment tendency
  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
   & POSTATE=tendency_cml, PA_q=tendency_loc%q)
  ! Update state
  IF (.NOT. LPHYLIN) CALL UPDATE_STATE(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
   & PISTATE=state_t0, PTSTATE=tendency_cml, POSTATE=state_tmp )

ENDIF

! since this point state_tmp is no longer updated  (if required, do the update at the
!    appropriate position)

!     ------------------------------------------------------------------

! Preparation for chemistry

IF ((NCHEM > 0) .OR. LEO3CH ) THEN
  CALL GPINO3CH(KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KGPLAT, GEMSL%ZKOZO)
ENDIF

!     ------------------------------------------------------------------

!*         9.1   Full Chemistry  
!                 --------------------------------
IF (NCHEM > 0 .AND. .NOT.LIFSMIN ) THEN

  ! This is not very consistent, having updated state but pressure only appropriate to t0
  CALL CHEM_MAIN_LAYER(KDIM, PAUX, state_tmp, PDIAG, SURFL, FLUX, PGFL, PTENGFL, GEMSL, PSURF)

  ! This would be then much more consistent alternative...
  !CALL CHEM_MAIN_LAYER(KDIM, PAUX, state_t0, PDIAG, SURFL, FLUX, PGFL, PTENGFL, GEMSL, PSURF)

ENDIF

!     ------------------------------------------------------------------
!*         9.i1     GRG Tendency application
!                 --------------------------------

IF (NGRG_CPLO4 > 0 ) THEN
  CALL GRG_TEND_LAYER(KDIM, PAUX, state_tmp, PSURF, GEMSL, PGFL, PTENGFL)
ENDIF

!*         10.     TRACER TRANSPORT TENDENCIES BACK INTO EXTRA FIELDS
!                 --------------------------------------------------

IF (NGEMS > 0 .OR. NCHEM > 0) THEN
  CALL GEMS_TEND(KDIM%KIDIA, KDIM%KFDIA, KDIM%KLEV, KDIM%KLON, PTENGFL, GEMSL%ZTENC)
ENDIF

!     ------------------------------------------------------------------

!*        11.0   Use preciptation from the refernce run (for the sEKF)

IF (LUSEKF_REF.AND.LUSE_JATM) THEN
! compute and save tendency increments from the unperturbed first sEKF model run
  IF (N_SEKF_PT==0) THEN
    IBLK=(KDIM%KSTGLO-1)/KDIM%KLON + 1
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      FKF_SURF_CR(JL,IBLK,NSTEP) = FLUX%PFPLCL(JL,KDIM%KLEV)
      FKF_SURF_LR(JL,IBLK,NSTEP) = FLUX%PFPLSL(JL,KDIM%KLEV)
    ENDDO
  ENDIF
  IF (N_SEKF_PT>0) THEN
    IBLK=(KDIM%KSTGLO-1)/KDIM%KLON + 1
    DO JL=KDIM%KIDIA,KDIM%KFDIA
      FLUX%PFPLCL(JL,KDIM%KLEV) = FKF_SURF_CR(JL,IBLK,NSTEP)
      FLUX%PFPLSL(JL,KDIM%KLEV) = FKF_SURF_LR(JL,IBLK,NSTEP)
    ENDDO
  ENDIF
ENDIF


!*         12.      COMPUTATION OF NEW SURFACE VALUES
IF ( LESURF .AND. .NOT.LPHYLIN) THEN
  !Coupled surface
  CALL SURFTSTP_LAYER(KDIM, state_t0, PAUX, PSURF, SURFL, LLKEYS, FLUX, PDDHS)
ELSE
  CALL NOSURFTSTP(KDIM,FLUX,PDDHS)
ENDIF

!     ------------------------------------------------------------------

!     13a.  ADD STOCHATIC PERTURBATION TO PHYSICS TENDENCY IF REQUIRED

!          ----------------------------------------------------------
!          (FOR EPS, if LSTOPH=.T., with LSTOPH defined in surand1.f,
!           and if it is a model integration after time step 0)

IF ((LSTOPH.OR.LSPSDT).AND.NSTEP >= 0) THEN
  ! This is bit exception from the rules: while every process provides only
  !  output tendencies for its own, here the existing tendencies are modified 
  CALL STOCHPERT_LAYER(KDIM, PAUX, state_tmp, tendency_dyn, PPERT,tendency_cml)
ENDIF

!     ------------------------------------------------------------------

!*         14.      OZONE CHEMISTRY
!                   ---------------

IF (LEO3CH) THEN 

  CALL O3CHEM ( KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, 1, KDIM%KLEV, KDIM%KVCLIS, PAUX%PGEMU, PAUX%PMU0, &
   & PAUX%PRS1, PAUX%PRSF1, GEMSL%ZKOZO, PAUX%PDELP, state_tmp%T, state_tmp%o3, tendency_loc%o3)  

  ! Increment tendency
  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
   & POSTATE=tendency_cml, PA_o3=tendency_loc%o3)

ENDIF

!     ------------------------------------------------------------------

!*         15. Add non-linear stochastic forcing terms  
!*               
!*               

IF(LFORCENL.AND.(NSTEP*(TSPHY/RHOUR)>=NFORCESTART).AND.&
   & (NSTEP*(TSPHY/RHOUR)<=NFORCEEND)) THEN  

  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK, &
   & POSTATE=tendency_cml,PA_u=PPERT%PFORCEU,PA_v=PPERT%PFORCEV,PA_T=PPERT%PFORCET,PA_q=PPERT%PFORCEQ)
ENDIF

!     ------------------------------------------------------------------

!*              XX.    COMPUTE AND ACCUMULATE FLUXES FOR COUPLING TO OPA/LIM
!                      -----------------------------------------------------

IF (LNEMOLIMPUT) CALL ACCNEMOFLUX_LAYER(KDIM, SURFL, PSURF, FLUX)


!     ------------------------------------------------------------------
  
!*         16.   SLPHY,    build final profiles,  
!*                         create tendencies to save for the next time-step 
!*                         remove supersaturation if anything there

IF( LLSLPHY ) THEN

  CALL SLTEND_LAYER(KDIM, PAUX, state_t0, tendency_dyn, tendency_vdf, tendency_cml, &
   &   PSLPHY9, PSAVTEND, PGFLSLP, tendency_loc)

  CALL UPDATE_STATE(2,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV,KEYMASK,  &
   & POSTATE=tendency_cml, PA_u=tendency_loc%u, PA_v=tendency_loc%v,  &
   & PA_T=tendency_loc%T, PA_q=tendency_loc%q, PA_a=tendency_loc%a, PA_o3=tendency_loc%o3)
  
  !       Full-Budget-Run:
  !       ADD SATURATION ADJUSTMENT INCREMENTS TO CLOUD BUDGETS
  IF (LBUD23) CALL UPDATE_FIELDS(1,KDIM%KIDIA,KDIM%KFDIA,KDIM%KLON,KDIM%KLEV, &
   & PTA1=tendency_loc%T, PO1=PSURF%PSD_XA(:,:,19), &
   & PTA2=tendency_loc%q, PO2=PSURF%PSD_XA(:,:,20) )

ENDIF

!*        17.     ELIMINATION OF NEGATIVE SPECIFIC HUMIDITIES
!                 -------------------------------------------

IF( LEQNGT ) THEN

  !*         17.1   CALL QNEGAT
  CALL QNEGAT &
   & ( KDIM%KIDIA , KDIM%KFDIA , KDIM%KLON , KDIM%KLEV,&
   & TSPHY, state_t0%q , tendency_loc%q, PAUX%PRS1,&
   ! FLUX OUTPUTS
   & FLUX%PFCQNG, PITEND=tendency_cml%q )

  IF (LBUD23) CALL UPDATE_FIELDS(1,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, &
   & PTA1=tendency_loc%q, PO1=PSURF%PSD_XA(:,:,20))

  CALL UPDATE_STATE(2,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV, KEYMASK,&
   & POSTATE=tendency_cml, PA_q=tendency_loc%q)

ELSE
  !*        17.2     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
  FLUX%PFCQNG(KDIM%KIDIA:KDIM%KFDIA,0:KDIM%KLEV)=0.0_JPRB
ENDIF

! Zeroing cloud scheme tendencies when cloud scheme is off
IF (.NOT.LEPCLD .AND. LENCLD2) THEN
  IF (YA%LACTIVE) PTENGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YA%MP1)=0.0_JPRB
  IF (YL%LACTIVE) PTENGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YL%MP1)=0.0_JPRB
  IF (YI%LACTIVE) PTENGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YI%MP1)=0.0_JPRB
  IF (YR%LACTIVE) PTENGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YR%MP1)=0.0_JPRB
  IF (YS%LACTIVE) PTENGFL(KDIM%KIDIA:KDIM%KFDIA,1:KDIM%KLEV,YS%MP1)=0.0_JPRB
ENDIF

!     ------------------------------------------------------------------

!*              18.     END OF E.C.M.W.F. PHYSICS
!                      -------------------------

!*              18.1    UNIT CHANGES/SCALINGS
DO JL=KDIM%KIDIA,KDIM%KFDIA
  PSURF%PSD_VD(JL,YSD_VD%YZ0F%MP) =GEMSL%ZAZ0M(JL)*RG
  PSURF%PSD_VD(JL,YSD_VD%YLZ0H%MP)=LOG(GEMSL%ZAZ0H(JL))
ENDDO


!*      19. DIAGNOSTIC FIELDS USED BY OBSERVATION OPERATOR FOR MW-RADIANCE ASSIMILATION
IF(NGFL_PHYS > 0) THEN 
  DO JK=1,KDIM%KLEV
   DO JL = KDIM%KIDIA, KDIM%KFDIA
      PGFL(JL,JK,YPHYS(1)%MP)=state_t0%cld(JL,JK,NCLDQL)
      PGFL(JL,JK,YPHYS(2)%MP)=state_t0%cld(JL,JK,NCLDQI)
      PGFL(JL,JK,YPHYS(3)%MP)=state_t0%a (JL,JK)
      PGFL(JL,JK,YPHYS(4)%MP)=0.5_JPRB * (FLUX%PFPLSL (JL,JK) + FLUX%PFPLSL (JL,JK-1))
      PGFL(JL,JK,YPHYS(5)%MP)=0.5_JPRB * (FLUX%PFPLSN (JL,JK) + FLUX%PFPLSN (JL,JK-1))
      PGFL(JL,JK,YPHYS(6)%MP)=0.5_JPRB * (FLUX%PFPLCL (JL,JK) + FLUX%PFPLCL (JL,JK-1))
      PGFL(JL,JK,YPHYS(7)%MP)=0.5_JPRB * (FLUX%PFPLCN (JL,JK) + FLUX%PFPLCN (JL,JK-1))
      PGFL(JL,JK,YPHYS(8)%MP)=PDIAG%PCOVPTOT(JL,JK)
    ENDDO
  ENDDO
ENDIF
    
! ---------------------------------------------------------------------------------------

!     -----------------------------------------------------
!      Copy the updated tendencies back into global arrays
!     -----------------------------------------------------

! Note: this couln't be just tendency_cml to tendency_dyn copy.  
!  The cloud (tendency) is not a pointer to the appropriate GFL structure.
CALL UPDATE_FIELDS(2,KDIM%KIDIA, KDIM%KFDIA, KDIM%KLON, KDIM%KLEV,              &
 &                   PI1=tendency_cml%U,               PO1=tendency_dyn%u,      &
 &                   PI2=tendency_cml%V,               PO2=tendency_dyn%v,      &
 &                   PI3=tendency_cml%T,               PO3=tendency_dyn%T,      &
 &                   PI4=tendency_cml%Q,               PO4=tendency_dyn%q,      &
 & LDV5=YA%LACTIVE,  PI5=tendency_cml%A,               PO5=tendency_dyn%a,      &
 & LDV6=YO3%LACTIVE, PI6=tendency_cml%O3,              PO6=tendency_dyn%o3,     &
 & LDV7=YL%LACTIVE,  PI7=tendency_cml%cld(:,:,NCLDQL), PO7=PTENGFL(:,:,YL%MP1), &
 & LDV8=YI%LACTIVE,  PI8=tendency_cml%cld(:,:,NCLDQI), PO8=PTENGFL(:,:,YI%MP1), &
 & LDV9=YR%LACTIVE,  PI9=tendency_cml%cld(:,:,NCLDQR), PO9=PTENGFL(:,:,YR%MP1), &
 & LDV10=YS%LACTIVE, PI10=tendency_cml%cld(:,:,NCLDQS),PO10=PTENGFL(:,:,YS%MP1) )


!  ---------------------------------
!  Releasing the allocated space for local structures
IF (ASSOCIATED(ZSTATE_ARRL)) THEN 
  DEALLOCATE (ZSTATE_ARRL)
  NULLIFY(ZSTATE_ARRL)
ENDIF
IF (ASSOCIATED(ZSTATE_ARRL)) THEN
  DEALLOCATE (ZSTATE_ARRL)
  NULLIFY(ZSTATE_ARRL)
ENDIF
IF (ASSOCIATED(ZSTATE_CLD)) THEN
  DEALLOCATE (ZSTATE_CLD)
  NULLIFY(ZSTATE_CLD)
ENDIF

! Deallocate local gems fields
DEALLOCATE(GEMSL%ZCEN,GEMSL%ZTENC,GEMSL%ZTENC_SKF,GEMSL%ZCFLX,GEMSL%ZSCAV)
IF (NGEMS > 0 .OR. NCHEM > 0) THEN
  IF (NGRG_CPLO4 > 0 ) THEN
    DEALLOCATE(GEMSL%ZGRGTEND)
  ENDIF
  IF (NCHEM_DV > 0 ) THEN
    DEALLOCATE(GEMSL%ZCHEMDV)
  ENDIF
ENDIF

IF (NACTAERO > 0) THEN
  DEALLOCATE( GEMSL%ZCAERO  )
  DEALLOCATE( GEMSL%ZAEROP  )
!-diagnostic fluxes
  DEALLOCATE( GEMSL%ZAERSRC )
  DEALLOCATE( GEMSL%ZAERDDP )
  DEALLOCATE( GEMSL%ZAERSDM )
  DEALLOCATE( GEMSL%ZAERFLX )
  DEALLOCATE( GEMSL%ZAERLIF )
  DEALLOCATE( GEMSL%ZTAUAER  ) 
  DEALLOCATE( GEMSL%ZAERLISI )
ELSE
  DEALLOCATE( GEMSL%ZAEROP  )
ENDIF

CALL LOCAL_ARRAYS_FIN(LLKEYS,AUXL,SURFL,PERTL,GEMSL)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CALLPAR',1,ZHOOK_HANDLE)
END SUBROUTINE CALLPAR
