SUBROUTINE SU0YOMA(YDGEOMETRY,YDSURF)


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
!      R. El Khatib 17-Aug-2016 move suoph up from su0yomb to su0yoma and move down sufa
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR, NULNAM
USE YOMRIP0  , ONLY : NINDAT, NSSSSS
USE YOMCT0   , ONLY : LMINIM, LELAM, LOBS, LR2D
USE ENKF_MIX , ONLY : SETUP_ENKF
USE YOMMP0   , ONLY : NPRINTLEV
USE SATS_MIX , ONLY : SUSATS
USE YOMCLMICST,ONLY : SETUP_CLMICST
USE MPL_MODULE,ONLY : MPL_COMM
USE ELBC0A_MOD,ONLY : SUELBC0A
USE INTDYN_MOD,ONLY : SUINTDYN
#ifdef WITH_ATLAS
USE ATLAS_MODULE, ONLY : ATLAS_INIT, ATLAS_MPI_SET_COMM, ATLAS_LOG,&
                       & ATLAS_VERSION, ATLAS_GIT_SHA1_ABBREV,&
                       & ECKIT_VERSION, ECKIT_GIT_SHA1_ABBREV
#endif

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
CHARACTER (LEN = 35) ::  CLINE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "su0phy.intfb.h"
#include "suafn.intfb.h"
#include "suallo.intfb.h"
#include "suarg.intfb.h"
#include "suchet.intfb.h"
#include "sucst.intfb.h"
#include "suct0.intfb.h"
#include "sudimf1.intfb.h"
#include "sudimf2.intfb.h"
#include "sudim_traj.intfb.h"
#include "sudyna.intfb.h"
#include "suechk.intfb.h"
#include "suect0.intfb.h"
#include "suini.intfb.h"
#include "sufa.intfb.h"
#include "sufpc.intfb.h"
#include "sufp_ctl.intfb.h"
#include "sufpd.intfb.h"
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

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU0YOMA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CLINE='----------------------------------'

!     ------------------------------------------------------------------
!*       2. ""INIT" PART SET-UP.
!           --------------------

!*    Determine if message passing or shared memory version is used
CALL SUMPINI

!*    Initialize YOMLUN
CALL SULUN
WRITE(NULOUT,*) '--- End of logical units setup ------',CLINE

!*    Initialize computer time
WRITE(NULOUT,*) '------ Set up computer time ---------',CLINE
CALL SUTIM(NULOUT)

#ifdef WITH_ATLAS

WRITE(NULOUT,*) ! blank line

!*     Initialize Atlas
CALL ATLAS_INIT()

!*     Set Atlas MPI communicator to the current MPL communicator
CALL ATLAS_MPI_SET_COMM( MPL_COMM )

!*     Configure Atlas logging

!*          - Disable std::cout and std::err
CALL ATLAS_LOG%DISCONNECT_STDOUT()
CALL ATLAS_LOG%DISCONNECT_STDERR()

!*          - Instead use fortran logical unites
CALL ATLAS_LOG%CONNECT_FORTRAN_UNIT( NULOUT )
CALL ATLAS_LOG%CHANNEL_ERROR%CONNECT_FORTRAN_UNIT( NULERR )

!*          - Set Atlas logger prefix for logchannels

! Error channel for printing errors
CALL ATLAS_LOG%CHANNEL_ERROR%  SET_PREFIX_FORTRAN_UNIT( NULERR, "[%P] (%Y-%m-%d T %H:%M:%S) (E) -- " )
CALL ATLAS_LOG%CHANNEL_ERROR%  SET_PREFIX_FORTRAN_UNIT( NULOUT, "[%P] (%Y-%m-%d T %H:%M:%S) (E) -- " )

! Warning channel for printing warnings
CALL ATLAS_LOG%CHANNEL_WARNING%SET_PREFIX_FORTRAN_UNIT( NULOUT, "[%P] (%Y-%m-%d T %H:%M:%S) (W) -- " )

! Info channel for printing regular information
CALL ATLAS_LOG%CHANNEL_INFO%   SET_PREFIX_FORTRAN_UNIT( NULOUT, "[%P] (%Y-%m-%d T %H:%M:%S) (I) -- " )

! Debug channel for printing debug information. Its log-level can be configured
CALL ATLAS_LOG%CHANNEL_DEBUG%  SET_PREFIX_FORTRAN_UNIT( NULOUT, "[%P] (%Y-%m-%d T %H:%M:%S) (D) -- " )

! Stats channel for printing values to compare between runs. This stream can be grepped easily,
! and will not show the time-stamp.
CALL ATLAS_LOG%CHANNEL_STATS%  SET_PREFIX_FORTRAN_UNIT( NULOUT, "[%P] (S) -- " ) 

!*     Write Atlas Version information
CALL ATLAS_LOG%INFO("Atlas initialized")
CALL ATLAS_LOG%INFO("    atlas version ("//TRIM(ATLAS_VERSION())//") "//&
    & "git-sha1 "//TRIM(ATLAS_GIT_SHA1_ABBREV(13)))
CALL ATLAS_LOG%INFO("    eckit version ("//TRIM(ECKIT_VERSION())//") "//&
    & "git-sha1 "//TRIM(ECKIT_GIT_SHA1_ABBREV(13)))

#endif

!*    Prints quantities computed in SUMPINI (printings must be done after calling SULUN).
CALL SUMPINI_PRT

!*    Initialize machine-specific constants
WRITE(NULOUT,*) '--- Set up machine-specific constants',CLINE
CALL SUMSC(NULOUT)

!*   (Start) Initialize Universal constants
CALL SUCST_IFSAUX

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

!     Initialize MASS VF Option
WRITE(NULOUT,*) '--- Set up MASS VF Option ---------',CLINE
CALL SUJFH

!*    Initialize dynamics: part A
WRITE(NULOUT,*) '--- Set up dynamics part A ---------',CLINE
CALL SUDYNA(NULOUT)

!*    Initialize forcing by coarser model: part A
WRITE(NULOUT,*) '--- Set up forcing by coarser model part A ---------',CLINE
CALL SUELBC0A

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
CALL SU0PHY(NULOUT)

!*    Initialize control of the adjoint physics
WRITE(NULOUT,*) '------ Set up adjoint physics -------',CLINE
CALL SUTRAJP

!*    Initialize nudging
WRITE(NULOUT,*) '------ Set up nudging ',CLINE
CALL SUNUD(NULOUT)

!*    Initialize special keys for the climate version
IF (.NOT.LR2D) THEN
  WRITE(NULOUT,*) '---- Set up MCC climate model keys --',CLINE
  CALL SUMCC(NULOUT)
ENDIF

!*    Initialize some dimensions for trajectory and background.
WRITE(NULOUT,*) '------ Set up some dimensions for trajectory and background ------',CLINE
CALL SUDIM_TRAJ(YDGEOMETRY%YRDIM)

!*    Initialize YOMRIP variables
WRITE(NULOUT,*) '------ Set up YOMRIP variables ',CLINE
CALL SURIP(YDGEOMETRY%YRDIM)

!*    Initialize file handling
WRITE(NULOUT,*) '---- Set up files handling, FA --',CLINE
CALL SUOPH(YDGEOMETRY)

!*    Initialize Arpege field names and GRIB packing options
WRITE(NULOUT,*) '--- Set up GRIB packing options ---',CLINE
CALL SUFA

!*    Initialize full post processing (scientif. and techn. options)
WRITE(NULOUT,*) '------ Set up F-post processing options ',CLINE
CALL SUFPC(YDGEOMETRY,' ')

!*    Initialize number of fields dimensions (part 1)
WRITE(NULOUT,*) '------ Set up number of fields dimensions, part 1  ------',CLINE
CALL SUDIMF1

!*    Initialize pointers to save ECMWF physical tendencies
WRITE(NULOUT,*) '------ Set up pointers to save ECMWF physical tendencies ------',CLINE
CALL SUSAVTEND

!*    Set up unified_treatment grid-point fields
WRITE(NULOUT,*) '---- Set up unified_treatment grid-point fields -',CLINE
CALL SUGFL(YDGEOMETRY%YRDIMV)

!*    Set up for surface grid-point fields
WRITE(NULOUT,*) '---- Set up for surface grid-point fields ----',CLINE
CALL SU_SURF_FLDS(YDGEOMETRY%YRDIMV,YDSURF)

!*    Initialize Fullpos field names and descriptors
WRITE(NULOUT,*) '--- Set up Arpege file descriptors ',CLINE
CALL SUAFN(YDGEOMETRY%YRDIMV)

!*    Control full post processing request with respect to the model setup
WRITE(NULOUT,*) '------ Control F-post processing options ',CLINE
CALL SUFP_CTL(YDGEOMETRY%YRDIMV)

!*    Initialize number of fields dimensions (part 2)
WRITE(NULOUT,*) '------ Set up number of fields dimensions, part 2  ------',CLINE
CALL SUDIMF2

!*    Initialize full post processing (horizontal domains)
WRITE(NULOUT,*) '------ Set up F-post processing domains ',CLINE
CALL SUFPD(YDGEOMETRY%YRDIM,YDGEOMETRY%YREGEO)

!*    Initialize minimisation I/O scheme if necessary
IF (LMINIM) THEN
  WRITE(NULOUT,*) '------ Set up minimization I/O -------',CLINE
  CALL SUIOMI(NULOUT)
ENDIF

!*    Initialize gridpoint evolution diagnostics
WRITE(NULOUT,*) '------ Set up gridpoint diagnostics ----',CLINE
CALL SUECHK(YDGEOMETRY)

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
CALL SUALLO(YDGEOMETRY)

CALL GSTATS(1934,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU0YOMA',1,ZHOOK_HANDLE)
END SUBROUTINE SU0YOMA

