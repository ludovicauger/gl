      SUBROUTINE SU0YOMA


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT0   , ONLY : LFPART2  ,NPRINTLEV,LMLTTH   ,LOBS     ,
     &                      LMINIM   ,LELAM    ,NPROC

#ifdef DOC

!**** *SU0YOMA*  - INITIALIZE LEVEL 0 COMMONS AND SOME HIGHER (PART 1)

!     PURPOSE.
!     --------
!           INITIALIZE LEVEL 0 COMMONS (CONSTANT ALONG ALL THE JOB)
!        AND SOME HIGHER LEVEL COMMONS. CALLS ROUTINES THAT PERFORM
!        ALL THE PREPARATIONS NEEDED TO EXECUTE MODEL. THE TASK OF
!        INITIALIZING THE COMMONS IS DIVIDED BETWEEN TWO ROUTINES
!        (SU0YOMA AND SU0YOMB) TO AVOID PROBLEMS WITH USING POINTER
!        ARRAYS WHOSE DIMENSIONS ARE NOT DEFINED UNTIL AFTER CALLING
!        SUDIM.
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
!      SUMPINI- DETERMINE IF SHARED MEMORY OR DISTRIBUTED MEMORY IS USED
!      SULUN  - INITIALIZE LOGICAL UNITS
!      SUARG  - Get command line argument
!      SUMP0  - INITIALIZE MESSAGE PASSING INTERFACE
!      SURIP  - INITIALIZE MODEL TIME
!      SUCT0  - INITIALIZE CONTROL COMMON BLOCK OF LEVEL 0
!      SUVAR  - INITIALIZE CONTROL OF VARIATIONAL ASS.
!      SUMTTH - Enable multitasking trace history.
!      SUAFN  - INITIALIZE ARPEGE FIELD NAMES AND DESCRIPTORS
!      SUNMI  - INITIALIZE COMMON YOMNMI FOR NORMAL MODE INITIALIZATION
!      SUEINI - INITIALIZE COMMON YEMINI FOR FOR DIG. FIL. INI. AND ALADIN-NMI
!      SUCST  - INITIALIZE CONSTANTS
!      SUTRAJP- INITIALIZE CONTROL OF THE ADJOINT PHYSICS
!      SUNDDH - LECTURE NAMELIST DIAGNOSTICS DDH
!      SUTIM  - INITIALIZE COMPUTER TIME
!      SUVWRK - INITIALIZE SSD handling
!      SUFPC  - INITIALIZE FULL POST PROCESSING (scientif. and techn. options)
!      SUDIM  - INITIALIZE DIMENSIONS
!      SUFPD  - INITIALIZE FULL POST PROCESSING (horizontal domains)
!      SUIOMI - INITIALIZE IO for minimization
!      SUZDI  - INITIALIZE ZONAL DIAGNOSTICS
!      SUECHK - INITIALIZE GRIDPOINT EVOLUTION DIAGNOSTICS
!      SUYOCOS- INITIALIZE YOMCOS
!      SUJB   - INITIALIZE Jb parameters
!      SU0PHY - INITIALIZE Physics switches
!      SUCFU  - INITIALIZE Cumulated diagnostics switches
!      SUXFU  - INITIALIZE Instantaneous diagnostics switches
!      SUGPPRP- INITIALIZE Relative pointers
!      SUALLO - ALLOCATE SPACE FOR ARRAYS
!      SUECT0   INITIALIZE CONTROL COMMON BLOCK OF LEVEL 0 FOR ALADIN
!      SUEDIM - INITIALIZE DIMENSIONS FOR ALADIN
!      SUELLO - ALLOCATE SPACE FOR ARRAYS FOR ALADIN

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :87-10-15
!        BILL HECKLEY  :88-12-07  INTRODUCTION OF OPTION OF COMPUTING
!                                NORMAL MODES LCONMO
!        ALAIN JOLY    :90-08-10 INTRODUCTION INITIALISATION DDH
!        D. VASILJEVIC :90-11-20 CHANGE TO YOMCOS SET-UP
!        BILL HECKLEY  :91-06-06 First guess control - SUJG0
!        J.J. MORCRETTE:91-11-12 Switches for Physics SU0PHY
!        M. DEQUE      :92-09-20 Switches for climate version SUMCC
!        R. El Khatib  :93-04-02 Initialize model time after leel 0
!                                control common
!        G. RADNOTI:92-12-24 Digital filter and gridpoint diagnostics setup
!        R. El Khatib  :93-05-06 Set-up through command line
!        R. El Khatib  :94-03-02 Full-POS set-up
!        J.M. Piriou   :94-04-12 DDH set-up after dimensions set-up
!        M.Hamrud      :95-01-10 Remove calls to Cray RNL.. routines
!        MPPGroup ECMWF:95-10-01 Support for distributed memory
!        F. Bouttier   :96-02-06 Replace sujg0 by sujb, Improve listing look
!        M. Deque      :96-07-01 Call to nudging set-up
!        P. LeMoigne   :98-06-09 Phasing with CY19 of Arpege/Ifs
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      CHARACTER*35 CLINE
!     ------------------------------------------------------------------
      CLINE='----------------------------------'


!*    Determine if message passing or shared memory version is used
      IF( .NOT.LFPART2 ) THEN
        CALL SUMPINI(NULNAM)
      ELSE
        IF( NPROC.GT.1 )THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR.NE.0 )THEN
            CALL ABOR1(' SU0YOMA: ERROR IN MPE_BARRIER')
          ENDIF
        ENDIF
      ENDIF

!*    Initialize YOMLUN
      CALL SULUN(NULOUT)
      WRITE(NULOUT,*) '--- End of logical units setup ------',CLINE

!*    Initialize machine-specific constants
      WRITE(NULOUT,*) '--- Set up machine-specific constants',CLINE
      CALL SUMSC(NULOUT)

!*    Get command line arguments
      WRITE(NULOUT,*) '--- Set up command line arguments ---',CLINE
      CALL SUARG

!*    Initialize level 0 control common
      WRITE(NULOUT,*) '--- Set up control common 0 ---------',CLINE
      CALL SUCT0(NULOUT)
      IF (LELAM)  CALL SUECT0(NULOUT)

!*    Initialize message passing interface
      WRITE(NULOUT,*) '--- Set up message passing interface ',CLINE
      CALL SUMP0(NULOUT,NULNAM)

!*    Initialize control of variational assimilation
      WRITE(NULOUT,*) '---- Set up variational assimilation ',CLINE
      CALL SUVAR(NULOUT)

!*    Enable multitasking trace history
      IF(LMLTTH)THEN
        WRITE(NULOUT,*) '------ Set up multitasking trace --',CLINE
        CALL SUMTTH
      ENDIF

!*    Initialize Arpege field names and descriptors
      WRITE(NULOUT,*) '--- Set up Arpege file descriptors ',CLINE
      CALL SUAFN

!*    Initialize model time
      WRITE(NULOUT,*) '------ Set up model time ------------',CLINE
      CALL SURIP(NULOUT)

!*    Initialize control of NMI and DFI
      WRITE(NULOUT,*) '------ Set up NMI/DFI initialization ',CLINE
      CALL SUEINI
      CALL SUNMI

!*    Initialize constants
      WRITE(NULOUT,*) '------ Set up constants -------------',CLINE
      CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)

!*    Initialize control of physical parameterizations
      WRITE(NULOUT,*) '-- Set up physical parameterizations ',CLINE
      CALL SU0PHY(NULOUT)

!*    Initialize control of the adjoint physics
      WRITE(NULOUT,*) '------ Set up adjoint physics -------',CLINE
      CALL SUTRAJP

!*    Initialize computer time
      WRITE(NULOUT,*) '------ Set up computer time ---------',CLINE
      CALL SUTIM(NULOUT)

!*    Initialize rwrk path names
      WRITE(NULOUT,*) '------ Set up rwrk path names -------',CLINE
      CALL SUVWRK(NULOUT)

!*    Initialize full post processing (scientif. and techn. options)
      WRITE(NULOUT,*) '------ Set up F-post processing options ',CLINE
      CALL SUFPC

!*    Initialize Nudging
      WRITE(NULOUT,*) '------ Set up Nudging ',CLINE
      CALL SUNUD(NULOUT)

!*    Initialize dimensions
      WRITE(NULOUT,*) '------ Set up array dimensions  ------',CLINE
      CALL SUDIM
      IF(LELAM) CALL SUEDIM

!*    Setup observation array format
      IF (LOBS) THEN
        WRITE(NULOUT,*) '------ Set up observation format ---',CLINE
        CALL SUOAF
      ENDIF

!*    Initialize DDH (Horizontal domains diagnostics)
      WRITE(NULOUT,*) '------ Set up DDH diagnostics --------',CLINE
      CALL SUNDDH

!*    Initialize full post processing (horizontal domains)
      WRITE(NULOUT,*) '------ Set up F-post processing domains ',CLINE
      CALL SUFPD

!*    Initialize minimisation I/O scheme if necessary
      IF (LMINIM) THEN
        WRITE(NULOUT,*) '------ Set up minimization I/O -------',CLINE
        CALL SUIOMI(NULOUT)
      ENDIF

!*    Initialize zonal-mean diagnostics
      WRITE(NULOUT,*) '------ Set up zonal-mean diagnostics ---',CLINE
      CALL SUZDI

!*    Initialize gridpoint evolution diagnostics
      WRITE(NULOUT,*) '------ Set up gridpoint diagnostics ----',CLINE
      CALL SUECHK

!*    Initialize cost-function
      WRITE(NULOUT,*) '------ Set up cost function ------------',CLINE
      CALL SUYOCOS

!*    Initialize Jb parameters
      WRITE(NULOUT,*) '------ Set up Jb parameters ------------',CLINE
      CALL SUJB

!*    Initialize switches for cumulated fluxes
      WRITE(NULOUT,*) '------ Set up cumulated fluxes diags ---',CLINE
      CALL SUCFU(NULOUT)

!*    Initialize switches for instantaneous fluxes
      WRITE(NULOUT,*) '------ Set up instantaneous fluxes diags ',CLINE
      CALL SUXFU(NULOUT)

!*    Initialize relative pointers for physics arrays
      WRITE(NULOUT,*) '------ Set up physics array pointers ---',CLINE
      CALL SUGPPRP

!*    Initialize horizontal post-processing (1st part)
      WRITE(NULOUT,*) '------ Set up F-post processing part I -',CLINE
      CALL SUAFPOS

!*    Allocate grid point and spectral arrays
      WRITE(NULOUT,*) '------ Set up : array allocations ------',CLINE
      CALL SUALLO
      IF(LELAM) CALL SUELLO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SU0YOMA
