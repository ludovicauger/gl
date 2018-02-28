SUBROUTINE SU0YOMA(YDGEOMETRY,YDSURF,YDMODEL)

!**** *SU0YOMA*  - INITIALIZE LEVEL 0 COMMONS AND SOME HIGHER (PART 1)

!     PURPOSE.
!     --------
!           INITIALIZE LEVEL 0 COMMONS (CONSTANT ALONG ALL THE JOB)
!        AND SOME HIGHER LEVEL COMMONS. CALLS ROUTINES THAT PERFORM
!        ALL THE PREPARATIONS NEEDED TO EXECUTE MODEL. THE TASK OF
!        INITIALIZING THE COMMONS IS DIVIDED BETWEEN TWO ROUTINES
!        (SU0YOMA AND SU0YOMB) TO AVOID PROBLEMS WITH USING POINTER
!        ARRAYS WHOSE DIMENSIONS ARE NOT DEFINED UNTIL AFTER CALLING SUDIM.

!**   INTERFACE.
!     ----------
!        *CALL* *SU0YOMA*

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
!      MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*
!      ORIGINAL      :87-10-15

!     MODIFICATIONS.
!     --------------
!      R. El Khatib  : 01-01-26 SUCDDH moved inside SUNDDH
!      R. El Khatib  : 01-02-01 SUCFU/XFU moved to su0yomb after call susta
!      Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!       semi-lag advection of vertical divergence in the NH model.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C. Fischer    : 04-02-25 Merge Aladin into Arpege/IFS su0yoma
!      T.Kovacic     :04-03-01 Diagnostics on physical tendencies setup
!      R. El Khatib  : 04-08-05 suedim moved inside sudim2
!      15-Mar-2005 R. El Khatib SUJFH
!      C. Temperton  : 06-09-05 avoid calling SUJB if NCONF=201
!      A. Fouilloux  : do not set up arrays for observations
!      R. El Khatib  24-Jul-2009 Setup satellite sensors if .not.LOBS
!      K. Yessad (Aug 2009): prune conf 912, externalise conf 911.
!      R. El Khatib  29-Mar-2010 suclmicst moved in the setup.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      M. Fisher   7-March-2012 Move Jb setup into SU0YOMB
!      K. Yessad (Nov 2011): call to SUSAVTEND moved from SUDYN to SU0YOMA.
!      B. Bochenek (Apr 2012): call to SUNDDH moved to SU0YOMB
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      W. Deconinck (Feb 2015): Introduce Atlas framework
!      R. El Khatib : 01-Dec-2014 move up sutim
!      K. Yessad (Oct 2015): move SU0PHY+SUTRAJP+SUNUD just after SUGEOMETRY.
!      M. Janiskova 11-Apr-2016: Call TL/AD diagnostic setup
!      R. El Khatib 17-Aug-2016 move suoph up from su0yomb to su0yoma and move down sufa
!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMLUN             , ONLY : NULOUT, NULNAM
USE YOMRIP0            , ONLY : NINDAT, NSSSSS
USE YOMCT0             , ONLY : LMINIM, LELAM, LOBS, LR2D, NCONF
USE ENKF_MIX           , ONLY : SETUP_ENKF
USE YOMMP0             , ONLY : NPRINTLEV, MYPROC, LOUTPUT
USE SATS_MIX           , ONLY : SUSATS
USE YOMCLMICST         , ONLY : SETUP_CLMICST
USE MPL_MODULE         , ONLY : MPL_COMM
USE YEMLBC_INIT         , ONLY : SUELBC_INIT
USE INTDYN_MOD         , ONLY : SUINTDYN
#ifdef WITH_FCKIT
USE FCKIT_MODULE       , ONLY : FCKIT_LOG
#endif
#ifdef WITH_ATLAS
USE ATLAS_MODULE       , ONLY : ATLAS_LIBRARY
#endif

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF)   , INTENT(INOUT) :: YDSURF
TYPE(MODEL)   , INTENT(INOUT) :: YDMODEL
CHARACTER (LEN = 35) ::  CLINE
INTEGER(KIND=JPIM) :: IGFLCONF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "su0phy.intfb.h"
#include "suallo.intfb.h"
#include "suarg.intfb.h"
#include "suchet.intfb.h"
#include "sucst.intfb.h"
#include "suct0.intfb.h"
#include "sudimf1.intfb.h"
#include "sudimf2.intfb.h"
#include "sudim_traj.intfb.h"
#include "suacv.intfb.h"
#include "sudyna.intfb.h"
#include "suechk.intfb.h"
#include "suect0.intfb.h"
#include "suini.intfb.h"
#include "sufa.intfb.h"
#include "sufp_ctl.intfb.h"
#include "sugeometry.intfb.h"
#include "sugfl.intfb.h"
#include "suiomi.intfb.h"
#include "sulun.intfb.h"
#include "sumcc.intfb.h"
#include "sump0.intfb.h"
#include "sumpini.intfb.h"
#include "sumpini_prt.intfb.h"
#include "sumsc.intfb.h"
#include "sunud.intfb.h"
#include "surip0.intfb.h"
#include "surip.intfb.h"
#include "susavtend.intfb.h"
#include "sutim.intfb.h"
#include "sutrajp.intfb.h"
#include "suetrans0.intfb.h"
#include "sutrans0.intfb.h"
#include "suvar.intfb.h"
#include "suvwrk.intfb.h"
#include "sujfh.intfb.h"
#include "su_surf_flds.intfb.h"
#include "sucst_ifsaux.h"
#include "suoph.intfb.h"
#include "suetldiag.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU0YOMA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CLINE='----------------------------------'

!     ------------------------------------------------------------------
!*       2. ""INIT" PART SET-UP.
!           --------------------

!*    Determine if message passing or shared memory version is used
CALL SUMPINI

!*    Initialize YOMLUN and FCKIT_LOG
CALL SULUN
#ifdef WITH_FCKIT
IF(LOUTPUT) THEN
  CALL FCKIT_LOG%SET_FORTRAN_UNIT(UNIT=NULOUT,STYLE=FCKIT_LOG%PREFIX)
  IF(MYPROC == 1) CALL FCKIT_LOG%ADD_STDOUT(STYLE=FCKIT_LOG%PREFIX)
ELSE
  CALL FCKIT_LOG%RESET()
ENDIF
CALL FCKIT_LOG%INFO("fcKit logging setup",FLUSH=.TRUE.)
#endif
WRITE(NULOUT,*) '--- End of logical units setup ------',CLINE

!*    Initialize computer time
WRITE(NULOUT,*) '------ Set up computer time ---------',CLINE
CALL SUTIM(NULOUT)

!*     Initialize Atlas
#ifdef WITH_ATLAS
CALL ATLAS_LIBRARY%INITIALISE( COMM=MPL_COMM )
#endif

!*    Prints quantities computed in SUMPINI (printings must be done after calling SULUN).
CALL SUMPINI_PRT

!*    Initialize machine-specific constants
WRITE(NULOUT,*) '--- Set up machine-specific constants',CLINE
CALL SUMSC(NULOUT)

!*   (Start) Initialize Universal constants
CALL SUCST_IFSAUX

!*    Initialize control of different TL/AD diagnostics
CALL SUETLDIAG

!*    Get command line arguments
WRITE(NULOUT,*) '--- Set up command line arguments ---',CLINE
CALL SUARG

CALL GSTATS(1934,0)

!*    Initialize level 0 control common
WRITE(NULOUT,*) '--- Set up control common 0 ---------',CLINE
CALL SUCT0(NULOUT)
IF (LELAM)  CALL SUECT0(NULOUT)

!*    Initialize Ensemble Kalman Filter options
WRITE(NULOUT,*) '--- Set up ENKF options ---------',CLINE
CALL SETUP_ENKF

!*    Initialize Augmented control variable options
WRITE(NULOUT,*) '--- Set up ENKF options ---------',CLINE
CALL SUACV(NULOUT)

!     Initialize MASS VF Option
WRITE(NULOUT,*) '--- Set up MASS VF Option ---------',CLINE
CALL SUJFH

!*    Initialize dynamics: part A
WRITE(NULOUT,*) '--- Set up dynamics part A ---------',CLINE
CALL SUDYNA(NULOUT)

!*    Initialize forcing by coarser model: part A
WRITE(NULOUT,*) '--- Set up forcing by coarser model part A ---------',CLINE
CALL SUELBC_INIT

!*    Initialize message passing interface
WRITE(NULOUT,*) '--- Set up message passing interface ',CLINE
CALL SUMP0(NULOUT,NULNAM)

!*    Initialize control of variational assimilation
WRITE(NULOUT,*) '---- Set up variational assimilation ',CLINE
CALL SUVAR(NULOUT)

!*    Initialize model time (YOMRIP0)
WRITE(NULOUT,*) '------ Set up model time (YOMRIP0) --',CLINE
CALL SURIP0(NULOUT)

!*    Initialize control of DFI
WRITE(NULOUT,*) '------ Set up DFI initialization ',CLINE
CALL SUINI

!*    Initialize constants
WRITE(NULOUT,*) '------ Set up constants -------------',CLINE
CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)

!*    Initialize rwrk path names
WRITE(NULOUT,*) '------ Set up rwrk path names -------',CLINE
CALL SUVWRK(NULOUT)

!*    Initialize transform package
WRITE(NULOUT,*) '------ Initialize transform package --',CLINE
IF (LELAM) THEN
  CALL SUETRANS0('SETUP')
ELSE
  CALL SUTRANS0('SETUP')
ENDIF

!*    Initialize some structures used in the adiabatic model or some GP.. routines
!     Must be called before calling SUSTA and any routine calling GPHPRE.
WRITE(NULOUT,*) '---- Set up some structures used in the adiabatic model -------',CLINE
CALL SUINTDYN

!     ------------------------------------------------------------------
!*       3. GEOMETRY SET-UP.
!           ----------------

!*    Setup model geometry
WRITE(NULOUT,*) '------ Set up model geometry  ------',CLINE
CALL SUGEOMETRY(YDGEOMETRY)

!     ------------------------------------------------------------------
!*       4. "MODEL" PART SET-UP.
!           --------------------

!*    Initialize control of physical parameterizations
WRITE(NULOUT,*) '-- Set up physical parameterizations ',CLINE
CALL SU0PHY(YDMODEL,NULOUT)

!*    Initialize control of the adjoint physics
WRITE(NULOUT,*) '------ Set up adjoint physics -------',CLINE
CALL SUTRAJP(YDMODEL%YRML_PHY_SLIN%YRPHNC,YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRSIMPHL)

!*    Initialize nudging
WRITE(NULOUT,*) '------ Set up nudging ',CLINE
CALL SUNUD(YDMODEL%YRML_PHY_MF%YRARPHY,NULOUT)

!*    Initialize special keys for the climate version
IF (.NOT.LR2D) THEN
  WRITE(NULOUT,*) '---- Set up MCC climate model keys --',CLINE
  CALL SUMCC(YDMODEL%YRML_AOC%YRMCC,YDMODEL%YRML_PHY_EC%YREPHY,NULOUT)
ENDIF

!*    Initialize some dimensions for trajectory and background.
WRITE(NULOUT,*) '------ Set up some dimensions for trajectory and background ------',CLINE
CALL SUDIM_TRAJ(YDGEOMETRY%YRDIM)

!*    Initialize YOMRIP variables
WRITE(NULOUT,*) '------ Set up YOMRIP variables ',CLINE
CALL SURIP(YDGEOMETRY%YRDIM,YDMODEL%YRML_GCONF%YRRIP)

!* TEMPORARY HACK OLIVIER
!*    Initialize remainder of suarg 
!!call suarg_datestuff(ydmodel%yrml_gconf%yrrip)

!*    Initialize file handling
WRITE(NULOUT,*) '---- Set up files handling, FA --',CLINE
CALL SUOPH(YDGEOMETRY)

!*    Initialize Arpege field names and GRIB packing options
WRITE(NULOUT,*) '--- Set up GRIB packing options ---',CLINE
CALL SUFA

!*    Initialize full post processing module
WRITE(NULOUT,*) '------ Set up F-post processing module ',CLINE
CALL SUFP_CTL

!*    Initialize number of fields dimensions (part 1)
WRITE(NULOUT,*) '------ Set up number of fields dimensions, part 1  ------',CLINE
CALL SUDIMF1(YDMODEL)

!*    Initialize pointers to save ECMWF physical tendencies
WRITE(NULOUT,*) '------ Set up pointers to save ECMWF physical tendencies ------',CLINE
CALL SUSAVTEND(YDMODEL%YRML_PHY_EC%YREPHY%LSLPHY,YDMODEL%YRML_PHY_G%YRSLPHY)

!*    Set up unified_treatment grid-point fields
WRITE(NULOUT,*) '---- Set up unified_treatment grid-point fields -',CLINE
IF (ANY(SPREAD(NCONF,1,5) == (/1,302,601,801,903/))) THEN
  IGFLCONF=1
ELSE
  IGFLCONF=NCONF
ENDIF
CALL SUGFL(YDGEOMETRY%YRDIMV,YDMODEL,IGFLCONF)

!*    Set up for surface grid-point fields
WRITE(NULOUT,*) '---- Set up for surface grid-point fields ----',CLINE
CALL SU_SURF_FLDS(YDGEOMETRY%YRDIMV,YDSURF,YDMODEL)

!*    Initialize number of fields dimensions (part 2)
WRITE(NULOUT,*) '------ Set up number of fields dimensions, part 2  ------',CLINE
CALL SUDIMF2(YDMODEL%YRML_GCONF)

!*    Initialize minimisation I/O scheme if necessary
IF (LMINIM) THEN
  WRITE(NULOUT,*) '------ Set up minimization I/O -------',CLINE
  CALL SUIOMI(NULOUT)
ENDIF

!*    Initialize gridpoint evolution diagnostics
WRITE(NULOUT,*) '------ Set up gridpoint diagnostics ----',CLINE
CALL SUECHK(YDGEOMETRY,YDMODEL%YRML_GCONF%YRDIMF)

!*    Initialize Satellites sensors
IF (.NOT.LOBS) THEN
  WRITE(NULOUT,*) '------ Set up satellites sensors -------',CLINE
  CALL SUSATS 
! For now, if (LOBS) SUSATS is still called in GETSATID
ENDIF

!*    Initialize diagnostics on physical tendencies
WRITE(NULOUT,*) '------ Set up diagnostics on phys. tendencies -',CLINE
CALL SUCHET(YDGEOMETRY%YRDIMV)

!*    Initialise constants of microphysics scheme ICE3
WRITE(NULOUT,*) '------ Set up  constants of microphysics scheme ICE3 -',CLINE
CALL SETUP_CLMICST

!*    Allocate grid point and spectral arrays
WRITE(NULOUT,*) '------ Set up : array allocations ------',CLINE
CALL SUALLO(YDGEOMETRY,YDMODEL)

CALL GSTATS(1934,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU0YOMA',1,ZHOOK_HANDLE)
END SUBROUTINE SU0YOMA

