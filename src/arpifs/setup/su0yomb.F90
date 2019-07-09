SUBROUTINE SU0YOMB

!**** *SU0YOMB*  - INITIALIZE LEVEL 0 COMMONS AND SOME HIGHER (PART 2)

!     PURPOSE.
!     --------
!           INITIALIZE LEVEL 0 COMMONS (CONSTANT ALONG ALL THE JOB)
!        AND SOME HIGHER LEVEL COMMONS. CALLS ROUTINES THAT PERFORM
!        ALL THE PREPARATIONS NEEDED TO EXECUTE MODEL. THE TASK OF
!        INITIALIZING THE COMMONS IS DIVIDED BETWEEN TWO ROUTINES
!        (SU0YOMA AND SU0YOMB) TO AVOID PROBLEMS WITH USING POINTER
!        ARRAYS WHOSE DIMENSIONS ARE NOT DEFINED UNTIL AFTER CALLING SUDIM.

!        ky: some constraints to be known for future code reorganisation (this list is not comprehensive):
!         - SUVV1 must be called before SUFPG.
!         - SUPPVI does not depend on geometry and could be called earlier in the set-up (somewhere in SU0YOMA)
!         - SUPP must be called after SUGFL and partly uses horizontal geometry.
!         - SUIOS does not depend on geometry and could be called earlier in the set-up (somewhere in SU0YOMA)
!         - SUTRANS must be called after SUGEM_NAML and before SUGEM1A. Horizontal geometry dependent.
!         - SUFPG must be called after SUGEM_NAML and before SUTRANS.
!         - SULFI must be called after SUGEM_NAML.
!         - SULEGA must be called after SUTRANS.
!         - SUPTRTC does not depend on geometry; its call could be moved in SU0YOMA close to SUGFL and SU_SURF_FLDS.
!         - SU(E)LAP depends on horizontal geometry, but not on vertical geometry.
!         - SUINTDYN does not depend on geometry; its call could be moved in SU0YOMA close to SUGFL and SU_SURF_FLDS.
!           It must be called before calling SUSTA and any routine calling GPHPRE.
!         - SUVERT, SUSTA, SUSTADLR, SUVERTDLR must go together; SUVERTDLR recalls SUVERT
!         - SU(E)GEM1B must be called after SU(E)GEM1A and SUMP.
!         - SUDFI could probably be called earlier; ideally, it would be better to know TSTEP before calling SUDFI.
!         - SURCOFTC must be called after SUMP, and as close as possible to SU(E)TRANS.
!         - SUSPGEOM must be called before SU(E)GEM2.
!         - SUDYN must be called after sequence SUVERT-SUSTA-SUSTADLR-SUVERTDLR and after SU(E)GEM2
!         - SUSPNG could be called inside SUDYN, like calls to SU(E)HDF and SURAYFRIC (diffusive processes).
!         - SUVAREPS must be called before SUGRIB.
!         - SETUP_GMV (called under SUSC2C) could be moved in SU0YOMA (close to SU_SURF_FLDS and SUGFL) provided
!           some YOMDYN/SUDYN quantities will be moved in YOMDYNA/SUDYNA (for ex. LSLINL.. quantities).


!     INTERFACE.
!     ----------
!        *CALL* *SU0YOMB*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      see below

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*
!        ORIGINAL      : 87-10-15

!     MODIFICATIONS.
!     --------------
!        F. Taillefer  : 02-03-30  SUSCAL not called if conf 7*
!        Y. Tremolet   : 02-08-14 Moved SUALCTV here.
!        C. Fischer    : 03-09-30 Remove call to suellr
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        E .Holm       : 03-12-08  Include humidity change of variable
!                                  coefficient setup (SUJBCHVAR)
!        M.Fisher      17-03-2004  Added calls to SUJBWAVET0 and SUJBWAVTRANS
!        M.Leutbecher  07-05-2004  Added calls to SU_SUBSPACE
!        C. Fischer    : 04-02-27  Merge Aladin into Arpege/IFS su0yomb:
!                        - moved up call to susc2a (susc2 split for LAM)
!                        - all sue* routines now in the IFS setup
!                        - historical header of the file aladinized
!        V.Guidard     : 04-04-01  Add Jk computation for ALADIN
!        K. Yessad     : 04-07-06  Merge Aladin SUEIOS into Arpege/IFS SUIOS.
!        P. Termonia   : 04-08-31  - add call to SUMCUF
!        R. Buizza     : 09-03-05 Add call to SUVAREPS to initialize VAREPS
!        C. Temperton  : 06-02-07  SUALCTV avoided for shallow water model
!        S. Malardel   : 06-06-06 Add call to SULSFORC
!        R. El Khatib  : 31-Aug-2007 Initialise uninitialised variable
!        B. Strajnar   : 06-02-08 Allow call to SUINFCE for LSPFCE=.F.
!        B. Chapnik    : 15-06-08 Add setup of Jk modulation wrt/ level and parameter
!        R. El Khatib  : 24-Oct-2008 Merge sueoph and suoph
!        K. Yessad     : 09-09-08 No recalc of Gaussian lat and weights in SUDIL
!        K. Yessad     : 15-09-08 Prune conf 951.
!        A. Deckmyn    : 01-10-08 LAM wavelets
!        P. Termonia   : 22-12-08 move the call to SUDFI here (from SUINI)
!        A. Dethof     : 17-11-08 LOG NOX JB
!        K. Yessad (Aug 2009): add call to SUPPVI.
!        K. Yessad (Aug 2009): prune conf 912, externalise conf 911.
!        K.Yessad (Feb 2010): use YM_RADTC and RFORADTC
!        R. El Khatib 13-Jul-2010 Move surfex allocations below suphmse
!        R. El Khatib 13-Jul-2010 Move surfex allocations below suphmse
!        K. Yessad (Sep 2010): organigramme simplification.
!        K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!        P. Marguinaud 01-Jan-2011 IO server setup (send parameters with MPI)
!        G. Kerdraon   : Feb 2011 Call SU_GRIB_API if NOT LELAM
!        K. Yessad (jul 2011): reorder calculations in order to use new structures in LAM models.
!        T.Wilhelmsson (Aug 2011) SUSC2B => SUSC2B + SUSC2C
!        M. Fisher   7-March-2012 Move Jb setup here (from SU0YOMA)
!        K. Yessad (dec 2011): various contributions.
!        R. El Khatib 09-Mar-2012 : Unconditional call to sualdyn_ddh
!        R. El Khatib 23-Mar-2012 : Fix bounds checking issue
!        B. Bochenek (Apr 2012): call to SUNDDH moved from SU0YOMA
!        R. El Khatib 26-Jul-2012 : SUVV1 (previously part of SUVERT)
!                                 + SUFPG (previously part of SUBFPOS)
!        M.Fisher 15-Feb-2013 Introduce CVA_STRUCT, SCALP_STRUCT, CVA_DATA
!        D. Degrauwe, 2013-11 : Setup of flexible interface (INTFLEX).
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NDGLG, NSMAX, NCMAX, &
 & NDLSUR, NDGSAG, NDGENG, NPROMA, NGPBLKS
USE YOMDIMV  , ONLY : NFLEVG, NIOLEVG
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMLUN   , ONLY : NULOUT, NULBDESH
USE YOMCT0   , ONLY : LR2D ,NCONF, LBACKG, LSPBSBAL, LFPART2, LELAM,&
 & LRETCFOU, LWRTCFOU, LOBS, LOBSC1, LSCREEN, LIFSTRAJ, LIFSMIN, NFPOS
USE YOMGEM   , ONLY : RSTRET, NGPTOT
USE YOMLDDH  , ONLY : LSDDH
USE YOMVAR   , ONLY : LMODERR , LVARBC, LJCDFI, LMONITOR_OBSTATFC, &
  & LCVALPHA
USE YOMJG    , ONLY : JB_STRUCT
USE YOMJQ    , ONLY : LSTATMERR
USE YOMSIMPHL, ONLY : LRAYSP
USE YOMLCZ   , ONLY : L_SUBSPACE_SVS, LFORCEWR
USE VARBC_SETUP,ONLY: VARBC_SETUP_MIN
USE VARBC_PRED,ONLY : VARBC_PRED_SETUP
USE YOMCVA   , ONLY : CVA_STRUCT, SCALP_STRUCT, CVA_DATA
USE TRAJECTORY_MOD, ONLY : LTRAJRESET, LTRAJHR, ALLOCATE_TRAJECTORY,&
 & READ_TRAJECTORY, GET_TRAJ_GRID, LREADGPTRAJ, LTRAJHR_ALTI
USE IOSTREAM_MIX , ONLY : INI_IOSTREAM
USE YEMVARGP, ONLY : LPERTRELAX
USE YOMGFL5  , ONLY : GFL5
USE YOM_YGFL , ONLY : YGFL, YGFLC, NGRG, NCHEM_ASSIM
USE YOMGMV5  , ONLY : YT5
USE YEMJK    , ONLY : LEJK
USE YOMCOAPHY, ONLY : NPHYINT
USE YOMINI   , ONLY : LDFI
USE STOPH_MIX, ONLY : LSTOPH
USE YOMSPSDT,  ONLY : LSPSDT
USE YOE_CUCONVCA, ONLY : INI_CUCONVCA
USE MODULE_RADTC_MIX, ONLY : YM_RADTC ,SUPTRTC
USE YOMRCOEF , ONLY : LRCOEF
USE YOMDYNA   ,ONLY : LRWSDLR
USE YOMDYNCORE,ONLY : LDYNCORE
USE ELBC0B_MOD,ONLY : SUELBC0B
USE YOMIO_SERV,ONLY : IO_SERV_C001
USE YOM_GRIB_CODES, ONLY : NGRBNOXLOG
USE SPGEOM_MOD,ONLY : SUSPGEOM
USE SPNG_MOD  ,ONLY : SUSPNG
USE YEMENSHYB, ONLY : SETUP_HYBENS, ALLOCATE_ENS
USE INTDYN_MOD, ONLY : SUINTDYN
USE CONTROL_VECTORS
USE SPP_MOD  , ONLY : YSPP_CONFIG, YSPP

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZGM   (0:NDLSUR,NDGSAG:NDGENG)
REAL(KIND=JPRB) :: ZGNORX(0:NDLSUR,NDGSAG:NDGENG)
REAL(KIND=JPRB) :: ZGNORY(0:NDLSUR,NDGSAG:NDGENG)
REAL(KIND=JPRB) :: ZGELAM(0:NDLSUR,NDGSAG:NDGENG)
REAL(KIND=JPRB) :: ZGELAT(0:NDLSUR,NDGSAG:NDGENG)

CHARACTER (LEN = 35) ::  CLINE
CHARACTER (LEN = 5)  ::  CLMODE

INTEGER(KIND=JPIM) :: ICONF, IFACTD, INIMES
INTEGER(KIND=JPIM) :: INBFPRESOL ! number of spectral transforms resolutions needed by Fullpos
INTEGER(KIND=JPIM) :: IMDLRESOL ! resolution indicator of the model

LOGICAL :: LLIMST, LLDIMO, LL_ALLOC_RLANBUF

INTEGER(KIND=JPIM) :: JGFL, ISTEP, JSTGLO, ICEND, IBL, ISIZEG
LOGICAL :: LLASTRAJ
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5S(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFL5(:,:,:,:)

TYPE(CONTROL_VECTOR) :: YLTEMP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "get_spp_conf.intfb.h"
#include "ini_spp.intfb.h"
#include "inifger.intfb.h"
#include "sualcan.intfb.h"
#include "sualcos.intfb.h"
#include "sualctv.intfb.h"
#include "sualdyn_ddh.intfb.h"
#include "sualfoutc.intfb.h"
#include "sualges.intfb.h"
#include "suallr.intfb.h"
#include "suallt.intfb.h"
#include "sualmdh.intfb.h"
#include "sualnud.intfb.h"
#include "sualspa.intfb.h"
#include "sualspa1.intfb.h"
#include "sualspajb.intfb.h"
#include "suanebuf.intfb.h"
#include "sualtdh.intfb.h"
#include "sufpg.intfb.h"
#include "subfpos.intfb.h"
#include "sucfu.intfb.h"
#include "sudfi.intfb.h"
#include "sudyn.intfb.h"
#include "suecges.intfb.h"
#include "suegem_naml.intfb.h"
#include "suegem1a.intfb.h"
#include "suegem1b.intfb.h"
#include "suegem2.intfb.h"
#include "suejbbal.intfb.h"
#include "suejbcov.intfb.h"
#include "suejk.intfb.h"
#include "suejknorm.intfb.h"
#include "suelap.intfb.h"
#include "suelges.intfb.h"
#include "suelljk.intfb.h"
#include "suemodjk.intfb.h"
#include "suemp.intfb.h"
#include "suescal.intfb.h"
#include "suetrans.intfb.h"
#include "suevargp.intfb.h"
#include "sugem_naml.intfb.h"
#include "sugem1a.intfb.h"
#include "sugem1b.intfb.h"
#include "sugem2.intfb.h"
#include "sugrib.intfb.h"
#include "su_grib_api.intfb.h"
#include "suinfce.intfb.h"
#include "sufw.intfb.h"
#include "suios.intfb.h"
#include "sujb.intfb.h"
#include "sujbbal.intfb.h"
#include "sujbcov.intfb.h"
#include "sujbtest.intfb.h"
#include "sujbwavelet.intfb.h"
#include "sujbwavelet0.intfb.h"
#include "sujbwavtrans.intfb.h"
#include "sujq.intfb.h"
#include "sujbchvar.intfb.h"
#include "sulap.intfb.h"
#include "sulcz.intfb.h"
#include "sulfi.intfb.h"
#include "sulsforc.intfb.h"
#include "sumcc.intfb.h"
#include "sumcclag.intfb.h"
#include "sumddh.intfb.h"
#include "sumoderr.intfb.h"
#include "sump.intfb.h"
#include "sunddh.intfb.h"
#include "suoph.intfb.h"
#include "suphy.intfb.h"
#include "supp.intfb.h"
#include "suppvi.intfb.h"
#include "surand1.intfb.h"
#include "surcoftc.intfb.h"
#include "sures.intfb.h"
#include "surinc.intfb.h"
#include "surlx.intfb.h"
#include "susc2b.intfb.h"
#include "susc2c.intfb.h"
#include "suscal.intfb.h"
#include "susimpr.intfb.h"
#include "suspsdt.intfb.h"
#include "susta.intfb.h"
#include "sustadlr.intfb.h"
#include "sutrans.intfb.h"
#include "suvareps.intfb.h"
#include "suvv1.intfb.h"
#include "suvert.intfb.h"
#include "suvert2.intfb.h"
#include "suvertdlr.intfb.h"
#include "suxfu.intfb.h"
#include "su_subspace.intfb.h"
#include "sumcuf.intfb.h"
#include "sucoaphy.intfb.h"
#include "sudimo.intfb.h"
#include "suoaf.intfb.h"
#include "sualobs.intfb.h"
#include "sulega.intfb.h"
#include "suelega.intfb.h"
#include "suejbwavelet.intfb.h"
#include "suejbwavelet_bmatrix.intfb.h"
#include "io_serv_suiosctmpl.intfb.h"
#include "sumpextra.intfb.h"
#include "suintflex.intfb.h"
#include "sujacos.intfb.h"
#include "suja.intfb.h"
#include "sualpfld.intfb.h"
#include "get_hybrid_ens.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU0YOMB',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
CLMODE='SETUP'
CALL GSTATS(39,0)
CLINE='----------------------------------'

ICONF=NCONF/100

!*    Initialize vertical coordinate
WRITE(NULOUT,*) '---- Set up vertical coordinate -------',CLINE
CALL SUVV1

!*    Initialize vertical interpolator
WRITE(NULOUT,*) '---- Set up vertical interpolator ---',CLINE
CALL SUPPVI

!*    Initialize post-processing
WRITE(NULOUT,*) '---- Set up post-processing ---------',CLINE
CALL SUPP(' ')

!*    Initialize I/O-scheme
WRITE(NULOUT,*) '---- Set up I/O scheme --------------',CLINE
CALL SUIOS

!*    Initialize geometry (namelist variables); read NAMGEM and NEMGEO
IF (LELAM) THEN
  WRITE(NULOUT,*) '---- Set up geometry (namelist variables) for LAM model -----',CLINE
  CALL SUEGEM_NAML(ZGM,ZGNORX,ZGNORY,ZGELAM,ZGELAT)
ELSE
  WRITE(NULOUT,*) '---- Set up geometry, (namelist variables) for global model -----',CLINE
  CALL SUGEM_NAML
ENDIF

!*    Full Post-processing (horizontal part) after model geometry and before spectral transforms
IF (NFPOS /= 0) THEN
  WRITE(NULOUT,*) '- Set up F-post processing, Horizontal geometry -',CLINE
  CALL SUFPG(INBFPRESOL)
ELSE
  INBFPRESOL=0
ENDIF

!*    Initialize transform package
WRITE(NULOUT,*) '------ Initialize transform package --',CLINE
IF (LELAM) THEN
  CALL SUETRANS(CLMODE,KNBXRESOL=INBFPRESOL,KMDLRESOL=IMDLRESOL)
ELSE
  CALL SUTRANS(CLMODE,KNBXRESOL=INBFPRESOL,KMDLRESOL=IMDLRESOL)
ENDIF

!*    Initialize geometry (very first part)
IF (LELAM) THEN
  WRITE(NULOUT,*) '---- Set up geometry, part 1a for LAM model -----',CLINE
  CALL SUEGEM1A
ELSE
  WRITE(NULOUT,*) '---- Set up geometry, part 1a for global model -----',CLINE
  CALL SUGEM1A
ENDIF

!*    Initialize LFI files parameters
WRITE(NULOUT,*) '---- Set up lfi files ----',CLINE
CALL SULFI(NULOUT,NSMAX,NCMAX,RSTRET,LLIMST,INIMES,IFACTD)

!*    Initialize Aladin Jk handling
IF (LELAM.AND.(ICONF == 1)) THEN
  WRITE(NULOUT,*) '---- Set up Aladin Jk handling -',CLINE
  CALL SUEJK
ELSE
  LEJK=.FALSE.
ENDIF

!     Initialize distributed memory partitioning parameters
WRITE(NULOUT,*) '-- Set up distributed mem partition -',CLINE
IF (LELAM) THEN
  CALL SUEMP
ELSE
  CALL SUMP
ENDIF

!*    Initialize DDH (Horizontal domains diagnostics)
WRITE(NULOUT,*) '------ Set up DDH diagnostics --------',CLINE
CALL SUNDDH

IF (LELAM) THEN
  !*    Initialize YRCSGLEG (YOMLEG) for LAM models
  WRITE(NULOUT,*) '---- Set up YRCSGLEG for LAM models ----',CLINE
  CALL SUELEGA
ELSE
  !*    Initialize Legendre polynomials and YRCSGLEG (YOMLEG) for spherical geometry
  WRITE(NULOUT,*) '---- Set up Legendre polynomials and YRCSGLEG ----',CLINE
  CALL SULEGA
ENDIF

IF (LBACKG .OR. LOBSC1 .OR. NCONF == 401 .OR. NCONF == 501 .OR. NCONF == 601 .OR. NCONF == 801 .OR. NCONF == 701) THEN
  IF (NCONF /= 201) THEN
    WRITE(NULOUT,*) '------ Set up Jb parameters ------------',CLINE
    ALLOCATE(JB_STRUCT)
    ALLOCATE(CVA_DATA)
    CALL SUJB (JB_STRUCT, CVA_DATA)
  ENDIF
ENDIF

WRITE(NULOUT,*) ' LIFSMIN = ', LIFSMIN
IF(ASSOCIATED(JB_STRUCT)) THEN
  LLDIMO=.NOT. JB_STRUCT%WJBCONF%LJBWSTATS .OR. .NOT. LIFSMIN
  WRITE(NULOUT,*) ' JB_STRUCT%WJBCONF%LJBWAVSTATS = ', JB_STRUCT%WJBCONF%LJBWSTATS
ELSE
  LLDIMO=.NOT. LIFSMIN
ENDIF

IF (LLDIMO) THEN ! OBSERVATION SETUP CAN BE SKIPPED WHEN COMPUTING JB
  WRITE(NULOUT,*) '---- Initialize dimensions for obs. processing...'

  !     Initialize dimensions for obs. processing, Jo and Jg related arrays
  CALL SUDIMO(NULOUT)

  !     Setup observation array format
  IF (LOBS) THEN
    WRITE(NULOUT,*) '------ Set up observation format ---',CLINE
    CALL SUOAF
    CALL SUALOBS ! was originally in ./ifs/setup/suallo.F90
  ENDIF

  !     Set up for variational bias correction. For now, do not allow
  !     any other parameters to be part of the control vector.
  IF(ASSOCIATED(CVA_DATA)) CVA_DATA%NVAPARAM=0
  IF (LOBS .AND. LVARBC) THEN
    CALL VARBC_PRED_SETUP
    IF (IABS(NCONF/100)==1) THEN
      IF (.NOT.ASSOCIATED(CVA_DATA)) CALL ABOR1('CVA_DATA has not been set up')
      CALL VARBC_SETUP_MIN (CVA_DATA%NVAPARAM)
      IF (CVA_DATA%NVAPARAM==0) LVARBC = .false.
    ENDIF
  ENDIF
ENDIF

 IF (ASSOCIATED(CVA_DATA)) CVA_DATA%NALPHA=0
 IF (LCVALPHA) THEN
  IF (IABS(NCONF/100)==1) THEN 
   IF (.NOT.ASSOCIATED(CVA_DATA)) CALL ABOR1('CVA_DATA has not been set up')
   CALL SUJA(CVA_DATA)
   IF (CVA_DATA%NALPHA==0) LCVALPHA=.FALSE.
  ENDIF 
 ENDIF

!*     Allocate spectral arrays
WRITE(NULOUT,*) '-- Set up spectral arrays allocation-',CLINE
IF(NCONF /= 901.AND.NCONF /= 923) THEN
  CALL SUALSPA
ENDIF
CALL SUALSPA1

!*    Allocate nudging arrays
WRITE(NULOUT,*) '-- Set up nudging arrays allocation-',CLINE
CALL SUALNUD

IF ( NCONF == 701 ) THEN
  CALL SUALCOS
  CALL SUALGES
  IF (LELAM) CALL SUELGES
ENDIF

!*    Initialize Jb

SETUP_JB: IF (LBACKG .OR. LOBSC1 .OR. NCONF == 401 .OR. NCONF == 501 .OR. NCONF == 601 .OR. NCONF == 801) THEN

!     Setup cost function arrays
  WRITE(NULOUT,*) '------ Set up cost functions -----------',CLINE
  CALL SUALCOS

!    Allocate Jb spectral arrays

  WRITE(NULOUT,*) '------ Allocate Jb spectral arrays -----',CLINE
  CALL SUALLR
  CALL SUALSPAJB(JB_STRUCT%JB_DATA%SPJB)

!     Setup dimensioning for wavelet Jb
  WRITE(NULOUT,*) '------ Setup Wavelet Jb dimensioning ---',CLINE
  IF (JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    IF (LELAM) THEN
      WRITE(NULOUT,*) '-- Setup Aladin wavelet Jb: preliminaries'
      WRITE(NULOUT,*) '(I have to do this before getting to the Control Vector setup!)'
      CALL SUEJBWAVELET
      JB_STRUCT%WJBCONF%N_WAVELET_SCALES=0 ! We don't use it, so for safety, set it to 0
    ELSE
      WRITE(NULOUT,*) '-- Setup spectral filters for wavelet Jb'
      CALL SUJBWAVELET0
      WRITE(NULOUT,*) '-- Define multiple-resolution transforms for wavelet Jb'
      CALL SUJBWAVTRANS
    ENDIF
  ELSE
    JB_STRUCT%WJBCONF%N_WAVELET_SCALES=0
  ENDIF

  WRITE(NULOUT,*) '------- Allocate Jb arrays ----------',CLINE
  CALL SUALGES
  IF (LELAM) CALL SUELGES

!*    Initialize gridpoint buffers for analysis errors
  IF (NCONF /= 901) THEN
    WRITE(NULOUT,*) '---- Set up gridpoint buffers for analysis errors ---',CLINE
    CALL SUANEBUF
  ENDIF
ENDIF SETUP_JB

!     Define pointers for transmission coefficients (simp. radiation).
WRITE(NULOUT,*) '-- Set up pointers for transmission coefficients-',CLINE
IF (LRCOEF.OR.LRETCFOU.OR.LWRTCFOU) THEN
  CALL SUPTRTC(.TRUE.,YM_RADTC)
ELSE
  CALL SUPTRTC(.FALSE.,YM_RADTC)
ENDIF

!     Allocate Fourier arrays containing transmission coefficients.
IF (LRETCFOU.OR.LWRTCFOU) THEN
  WRITE(NULOUT,*) '-- Set up Fourier arrays allocation-',CLINE
  CALL SUALFOUTC
ENDIF

!*    Initialize geometry parameters for gridpoint
!     error standard deviations in Aladin C+I zone (YEMVARGP)
IF (LELAM) THEN
  WRITE(NULOUT,*) '---- Set up Aladin geometry: YEMVARGP -',CLINE
  IF (ICONF == 1) CALL SUEVARGP
ENDIF

!     Initialize Laplace space constants commons
WRITE(NULOUT,*) '---- Set up Laplace space constants -',CLINE
CALL SULAP
IF (LELAM) CALL SUELAP

!*    Initialize some structures used in the adiabatic model or some GP.. routines
!     Must be called before calling SUSTA and any routine calling GPHPRE.
WRITE(NULOUT,*) '---- Set up some structures used in the adiabatic model -------',CLINE
CALL SUINTDYN

! ======= ky: SUVERT, SUSTA, SUSTADLR, SUVERTDLR must go together =======
! =======     SUVERTDLR recalls SUVERT                            =======

!*    Initialize vertical geometry
WRITE(NULOUT,*) '---- Set up vertical geometry -------',CLINE
IF (NIOLEVG == 1 .AND. NFLEVG == 1) THEN
  ! for example: 2D models (LR2D=T), conf 923,931,932.
  CALL SUVERT2
ELSE
  CALL SUVERT(.TRUE.)
ENDIF

!*    Initialize standard atmosphere
WRITE(NULOUT,*) '---- Set up standard atmosphere -----',CLINE
CALL SUSTA
IF(LRWSDLR) CALL SUSTADLR

!*    Reset vertical geometry for NH deep-layer model and small planet
IF (LRWSDLR.AND.LDYNCORE) THEN
  WRITE(NULOUT,*) '---- Reset vertical geometry (NH deep-layer) -------',CLINE
  IF (LRWSDLR.AND.LDYNCORE) CALL SUVERTDLR
ENDIF

! =======================================================================

!*    Initialize horizontal geometry (part 1b) and Legendre polynomials
IF (LELAM) THEN
  WRITE(NULOUT,*) '---- Set up geometry, part 1b for LAM model -----',CLINE
  CALL SUEGEM1B
ELSE
  WRITE(NULOUT,*) '---- Set up geometry, part 1b for global model -------',CLINE
  WRITE(NULOUT,*) '---- Set up Legendre polynomials ----',CLINE
  CALL SUGEM1B
  CALL INI_IOSTREAM(PLATIG=YRCSGLEG%RLATIG(1:NDGLG))
ENDIF

!*    Set up DFI (we need geometry for SSDFI)
IF (LDFI) THEN
  WRITE(NULOUT,*) '---- Set up DFI: SUDFI -----',CLINE
  CALL SUDFI
ENDIF

!*    Allocate OI CANARI grid points arrays
IF(ICONF == 7) THEN
  WRITE(NULOUT,*) '------- Allocate CANARI arrays ----',CLINE
  CALL SUALCAN
ENDIF

!*    Initialize basis of Fourier coefficients for 'TC' coefficients.
IF (LRETCFOU.OR.LWRTCFOU) THEN
  WRITE(NULOUT,*) '---- Set up basis of Fourier for TC -',CLINE
  CALL SURCOFTC
ENDIF

!*    Initialize spectral geometry (GMR,(E)SCGMAP)
WRITE(NULOUT,*) '---- Set up spectral geometry (GMR,(E)SCGMAP) ----',CLINE
CALL SUSPGEOM

!*    Initialize geometry (second part)
!     in particuliar, allocate and fill YRGSGEOM and YRCSGEOM
IF (LELAM) THEN
  WRITE(NULOUT,*) '---- Set up geometry, part 2 for LAM (+ set up biper. fit of gm) ----',CLINE
  CALL SUEGEM2(ZGM,ZGNORX,ZGNORY,ZGELAM,ZGELAT)
ELSE
  WRITE(NULOUT,*) '---- Set up geometry, part 2 for global model --------',CLINE
  CALL SUGEM2
ENDIF


!     Initialize model:

!*    Initialize Dynamics
WRITE(NULOUT,*) '---- Set up model dynamics ----------',CLINE
CALL SUDYN(NULOUT)

!*    Initialize Relaxation
WRITE(NULOUT,*) '------ Set up Relaxation ',CLINE
CALL SURLX(NULOUT)

!*    Initialize new sponge
WRITE(NULOUT,*) '---- Set up new sponge ----------',CLINE
CALL SUSPNG

!*    Initialize control of DFI: SUFW
IF (LDFI .OR. LJCDFI ) THEN
  WRITE(NULOUT,*) '---- Set up DFI initialization: SUFW ',CLINE
  CALL SUFW
ENDIF

!*    Initialize Large Scale Forcings
WRITE(NULOUT,*) '---- Set up large scale forcings ----------',CLINE
CALL SULSFORC(NULOUT)

IF(NPHYINT > 0)CALL SUCOAPHY


IF (.NOT.LR2D) THEN
  !*    Initialize special keys for the climate version
  WRITE(NULOUT,*) '---- Set up MCC climate model keys --',CLINE
  CALL SUMCC(NULOUT)
  !*    Initialize Physics
  WRITE(NULOUT,*) '---- Set up model physics -----------',CLINE
  CALL SUPHY(NULOUT)
  !*    Initialize special keys for the climate version 2nd part
  WRITE(NULOUT,*) '---- Set up MCC climate model keys (lagged part) --',CLINE
  CALL SUMCCLAG(NULOUT)
ENDIF

!*    Initialize cumulated fluxes requests
WRITE(NULOUT,*) '------ Set up cumulated fluxes diags ---',CLINE
CALL SUCFU(NULOUT)

!*    Initialize instantaneous fluxes requests
WRITE(NULOUT,*) '------ Set up instantaneous fluxes diags ',CLINE
CALL SUXFU(NULOUT)

!*    Initialize variables for VAREPS (NB: must be called before SUGRIB)
WRITE(NULOUT,*) '- Set up VAREPS configuration',CLINE
CALL SUVAREPS

!*    Initialize filter for monitoring the coupling updates
WRITE(NULOUT,*) '------ Set up monitoring coupling-updates',CLINE
CALL SUMCUF

!*    Initialise restart mechanism
WRITE(NULOUT,*) '---- Set up restart mechanism ------',CLINE
CALL SURES(NULOUT)

!*    Initialize buffers for gridpoint scanning, part B
IF (NCONF /= 901) THEN
  WRITE(NULOUT,*) '---- Set up gridpoint scanning, part B ----',CLINE
  CALL SUSC2B
ENDIF

!*    Initialize buffers for gridpoint scanning, part C
IF (NCONF /= 901) THEN
  WRITE(NULOUT,*) '---- Set up gridpoint scanning, part C ----',CLINE
  CALL SUSC2C
ENDIF

!*    Initialize forcing by coarser model: part B
IF (LELAM) THEN
  WRITE(NULOUT,*) '--- Set up forcing by coarser model part B ---------',CLINE
  CALL SUELBC0B
ENDIF

!*    Initialize domains and masks for DDH

CALL SUALMDH

IF ( LSDDH ) THEN
  WRITE(NULOUT,*) '---- Set up DDH diagnostic domains ',CLINE
  CALL SUMDDH
ENDIF

IF (.NOT.LSDDH.AND.LRAYSP) THEN
  WRITE(NULOUT,*) '---- Set up for simp.rad.if not ddh',CLINE
  CALL SUSIMPR
ENDIF

!*    Initialize GRIB coding parameters
WRITE(NULOUT,*) '---- Set up files : GRIB parameters -',CLINE
CALL SUGRIB

!*    Initialize file handling
WRITE(NULOUT,*) '---- Set up files : names, FA, FDB --',CLINE
CALL SUOPH

!*    Full Post-processing (2nd part)
IF (NFPOS /= 0) THEN
  WRITE(NULOUT,*) '- Set up F-post processing, bundled part',CLINE
  CALL SUBFPOS(KMDLRESOL=IMDLRESOL)
ENDIF

!*    GRIB API
IF (LELAM) THEN
  WRITE(NULOUT,*) 'Call to SU_GRIB_API switched off if LELAM',CLINE
ELSE
  WRITE(NULOUT,*) '- Set up GRIB API usage',CLINE
  CALL SU_GRIB_API
ENDIF

!*    Memory allocation for cumulated DDH arrays (horizontal domains diags)
WRITE(NULOUT,*) '---- Set up DDH diags allocation --',CLINE
CALL SUALTDH

!*    Memory allocation for dynamical DDH tendencies arrays
WRITE(NULOUT,*) '---- Set up dynamical DDH arrays allocation --',CLINE
CALL SUALDYN_DDH

!     Setup model error arrays
IF (LMODERR.OR.LSTATMERR) THEN
  WRITE(NULOUT,*) '-- Setup model error arrays-',CLINE
  CALL SUMODERR
ENDIF

!     Allocate space for control variable
IF (NCONF/100 /= 9 .AND. NCONF /= 1 .AND. NCONF /= 302 .AND. NCONF /= 201 .AND. NCONF /= 701) THEN
  IF(ASSOCIATED(JB_STRUCT)) THEN
    WRITE(NULOUT,*) '-- Allocate control variable-',CLINE
    ALLOCATE(CTLVEC_STRUCT)
    IF (.NOT.ASSOCIATED(CVA_DATA)) CALL ABOR1('Call SUALCTV, but CVA_DATA is not set up')
    CALL SUALCTV(CTLVEC_STRUCT, CVA_DATA)
  ELSE
    CALL ABOR1(' SU0YOMB: case where JB_STRUCT is used, but is not yet set up')
  ENDIF
ENDIF

!*    Initialize incremental 3D/4D-var
IF(.NOT.(ICONF == 7.OR.ICONF == 9)) THEN
  WRITE(NULOUT,*) '--- Set up incremental assimilation',CLINE
  CALL SURINC
ENDIF

!*    Initialize control of the Lanczos algorithm
LFORCEWR=.FALSE.
IF(.NOT.(ICONF == 0.OR.ICONF == 2.OR.NCONF == 302)) THEN
  WRITE(NULOUT,*) '---- Set up Lanczos algorithm -------',CLINE
  LL_ALLOC_RLANBUF=(NCONF/100 == 6)
  IF(LL_ALLOC_RLANBUF) THEN
    CALL ALLOCATE_CTLVEC(YLTEMP)   
    ISIZEG=YLTEMP%NSIZEG
    CALL DEALLOCATE_CTLVEC(YLTEMP)   
  ELSE
    ISIZEG=0
  ENDIF
  CALL SULCZ(LL_ALLOC_RLANBUF,ISIZEG)
ENDIF

!*    Allocate the trajectory
IF(NCONF/100 == 1.OR.NCONF == 801.OR.NCONF == 601) THEN
  WRITE(NULOUT,*) '---- Allocate trajectory: SUALLT -------',CLINE
  CALL SUALLT
  LTRAJRESET=.true.
ENDIF

IF (LTRAJHR .AND. LIFSTRAJ) THEN
  WRITE(NULOUT,*) '---- Allocate trajectory: ALLOCATE_TRAJECTORY -------',CLINE
  CALL allocate_trajectory
ENDIF

!*    Get trajectory values for NOX LOG variable
IF((NGRG > 0 .or. NCHEM_ASSIM>0) .AND. NGRBNOXLOG> 0) THEN
  WRITE(NULOUT,*) '---- Get trajectory values for NOX LOG variable -------',CLINE
  IF (LIFSMIN.AND.(LTRAJHR.AND.LTRAJHR_ALTI) ) THEN

    ISTEP    = 0
    LLASTRAJ = .FALSE.
    CALL READ_TRAJECTORY(ISTEP,LLASTRAJ,LREADGPTRAJ)

    IF (LREADGPTRAJ) THEN

      ALLOCATE (ZGMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
      ALLOCATE (ZGMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
      ALLOCATE (ZGFL5(NPROMA,NFLEVG,YGFL%NDIM5,NGPBLKS))

      ZGMV5=0._JPRB
      ZGMV5S=0._JPRB
      ZGFL5=0._JPRB

      CALL GET_TRAJ_GRID(ZGMV5,ZGMV5S,ZGFL5,KSTEP=0)

      DO JGFL=1,YGFL%NDIM5
        IF (YGFLC(JGFL)%LTRAJIO) THEN
          GFL5(:,:,YGFLC(JGFL)%MP,:)=ZGFL5(:,:,YGFLC(JGFL)%MP,:)
          DO JSTGLO=1,NGPTOT,NPROMA
            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            IBL=(JSTGLO-1)/NPROMA+1
            GFL5(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)=ZGFL5(1:ICEND,1:NFLEVG,YGFLC(JGFL)%MP,IBL)
            GFL5(ICEND+1:NPROMA,1:NFLEVG,YGFLC(JGFL)%MP,IBL)=0.0_JPRB
          ENDDO
        ENDIF
      ENDDO

      DEALLOCATE(ZGFL5)
      DEALLOCATE(ZGMV5)
      DEALLOCATE(ZGMV5S)

    ENDIF

  ENDIF
ENDIF

!*    Initialize Jb error covariance model
!*    Set up coefficients for humidity change of variable
IF (LBACKG .OR. LOBSC1) THEN
  WRITE(NULOUT,*) '---- Set up coefficients for humidity change of variable --',CLINE
  CALL SUJBCHVAR
ENDIF

IF (LBACKG.OR.LSPBSBAL) THEN
  IF (LSPBSBAL.OR..NOT.JB_STRUCT%CONFIG%LJBENER) THEN
    WRITE(NULOUT,*) '---- Set up Jb balance operators --',CLINE
    IF(LELAM) THEN
      CALL SUEJBBAL('STABAL96  ')
    ELSE
      CALL SUJBBAL('STABAL96  ')
    ENDIF
  ENDIF
ENDIF

IF (LBACKG) THEN
  WRITE(NULOUT,*) '---- Set up Jb error covariances --',CLINE
  IF(LELAM) THEN
    IF (JB_STRUCT%WJBCONF%LJBWAVELET) THEN
      WRITE(NULOUT,*) 'Wavelet Jb in Aladin: good luck!'
      CALL SUEJBWAVELET_BMATRIX
    ELSE
      CALL SUEJBCOV
    ENDIF
  ELSE
    IF (JB_STRUCT%WJBCONF%LJBWAVELET) THEN
      CALL SUJBWAVELET
    ELSE
      CALL SUJBCOV
      !     Test the correctness of Jb code (activate by hand)
      IF (JB_STRUCT%CONFIG%LJBTEST) THEN
        IF(.NOT.ASSOCIATED(CVA_STRUCT)) CALL ABOR1(' SU0YOMB: case where CVA_STRUCT is used, but is not yet set up')
        CALL SUJBTEST(JB_STRUCT%CONFIG%NJBVERB,CVA_STRUCT%YVAZX)
      ENDIF
    ENDIF
  ENDIF
  
  IF (LELAM) THEN
    IF (LEJK) THEN
      WRITE(NULOUT,*) '---- Set up Jk error covariances --',CLINE
      CALL SUELLJK(NULOUT)
      CALL SUEJKNORM
      WRITE(NULOUT,*) '---- Set up Jk modulation wrt level and param --',CLINE
      CALL SUEMODJK
    ENDIF
  ENDIF

  IF(.NOT.(ICONF == 8) .AND..NOT.(ICONF == 6)) THEN
    WRITE(NULOUT,*) '---- Set up Background fields --',CLINE
    CALL SUECGES

     IF(.NOT.LELAM .OR. .NOT.JB_STRUCT%CONFIG%LSPFCE) THEN
       WRITE(NULOUT,*) '---- Set up Jb gridpoint background error stdev --',CLINE
       CALL SUINFCE
     ENDIF
  ENDIF

!*    Initialize Jq error covariances
  IF (LMODERR) THEN
    WRITE(NULOUT,*) '---- Set up Jq error covariances --',CLINE
    CALL SUJQ
  ENDIF
  IF (LCVALPHA) THEN
    WRITE(NULOUT,*) '---- Set up Jalpha error covariances --',CLINE
    CALL SETUP_HYBENS(NULBDESH,1,CVA_DATA)
    CALL SUJACOS(CVA_DATA)
    CALL SUALPFLD(CVA_DATA)
    CALL ALLOCATE_ENS(JB_STRUCT)
    CALL FLUSH(NULOUT) 
    IF (CVA_DATA%NALPHA>0) CALL GET_HYBRID_ENS(JB_STRUCT)
  ENDIF 
ENDIF

!*    Initialize scalar product
IF(.NOT.(NCONF == 1.OR.NCONF == 302.OR.ICONF == 2.OR.ICONF == 9.OR.ICONF == 7 )) THEN
  WRITE(NULOUT,*) '---- Set up scalar product --------',CLINE
  IF (LELAM) THEN
    ALLOCATE (SCALP_STRUCT)
    CALL SUESCAL (SCALP_STRUCT)
  ELSE
    ALLOCATE (SCALP_STRUCT)
    CALL SUSCAL (SCALP_STRUCT)
  ENDIF
ENDIF

!*    Initialize subspace
IF(.NOT.(ICONF == 0.OR.ICONF == 2.OR.NCONF == 302).AND.L_SUBSPACE_SVS) THEN
  WRITE(NULOUT,*) '---- Set up subspace for SV computation -------',CLINE
  CALL SU_SUBSPACE
ENDIF

!     Read in forecast errors
IF (LSCREEN .AND. .NOT. LMONITOR_OBSTATFC) THEN
  WRITE(NULOUT,*) '---- Read in forecast errors ---',CLINE
  CALL INIFGER
ENDIF

!     Set up Stochastic Physics
IF (.NOT.LFPART2) THEN
  WRITE(NULOUT,'(A72)') '--- Set up stochastic physics, SPBS, CABS '//CLINE
  CALL INI_CUCONVCA
  CALL SURAND1
ENDIF
!     Set up spectral stochastic diabatic tendencies
IF (.NOT.LFPART2) THEN
  WRITE(NULOUT,'(A72)') '--- Set up stochastically perturbed parametrization tendencies '//CLINE
  WRITE(NULOUT,*)       '      SPPT a.k.a. stochastic physics with spectral pattern'
  CALL SUSPSDT
ENDIF
IF (LSPSDT.AND.LSTOPH) THEN
  CALL ABOR1('LSPSDT.AND.LSTOPH==T is not allowed!')
ENDIF

!     Set up stochastically perturbed parameterisation scheme

WRITE(NULOUT,*) '--- Set up stochastically perturbed parametrization scheme (SPP)  ',CLINE
CALL GET_SPP_CONF(YSPP_CONFIG)
CALL INI_SPP(YSPP_CONFIG, YSPP)

!*    Create io server file templates
WRITE(NULOUT,*) '---- Create io server file templates --',CLINE
CALL IO_SERV_SUIOSCTMPL (IO_SERV_C001)

CALL SUMPEXTRA

WRITE(NULOUT,*) '-------------------------------------',CLINE
WRITE(NULOUT,*) '------ END OF SETUPS at level 0 -----',CLINE
WRITE(NULOUT,*) '-------------------------------------',CLINE
WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' '
CALL FLUSH(NULOUT)
CALL GSTATS(39,1)

!    Set up flexible physics-dynamics interface
CALL SUINTFLEX

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU0YOMB',1,ZHOOK_HANDLE)
END SUBROUTINE SU0YOMB
