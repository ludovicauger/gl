MODULE VARBC_SETUP
!-----------------------------------------------------------------------
!   VARBC_setup - Module for variational bias correction

!   Purpose. 
!   --------
!   Set up data structures and controls for variational bias correction

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!   Dingmin Li  2008/12/04  Fix O-B histogram calc.
!   Dee         2009/01/14  Introduce obsclass
!   G. Mozdzynski  03-Jun-2009 VarBC reproducibility rework
!   Alan Geer      07-Sep-2009 Predictor covariances calculated by obgroup
!   Guidard     2010/02/03  Enable optional filename and add copy method
!   T. Wilhelmsson 08-Mar-2010 More VarBC reproducibility rework
!   Alan Geer      26-Jul-2010 Allow histogram computation after screening (mode-based)
!   P. Lopez     27-Sep-2010 Added case of ground-based precipitation obs.
!   Poli        2011/03/03  Added class for surface observations, and, for all classes: 
!                           option to coldstart and specification of QC parameters
!   R. El Khatib 08-Mar-2012 Memory savings (avoid static arrays, please)
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   LF Meunier  2014/09/01  Add llincr (incremental solution for VarBC params)
!--------------------------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMDIMO , ONLY : NOBTOT
USE YOMCT0  , ONLY : LSCREEN, LIFSTRAJ, CNMEXP
USE YOMANA  , ONLY : NANDAT, NANTIM
USE YOMANCS , ONLY : RMDI 
USE YOMLUN  , ONLY : NULOUT, NULERR, NULNAM, RESERVE_LUN, FREE_LUN
USE YOMVAR  , ONLY : LREPRO4DVAR
USE YOMMP0  , ONLY : MYPROC
USE OML_MOD , ONLY : OML_MY_THREAD, OML_MAX_THREADS
USE YOMDB

USE VARBC_PRED, ONLY: VARBC_PRED_STATS, JPMXNPRED, MPREDXCNT, &
                    & APREDMEAN, APREDXCOV, &
                    & NMIXBUF_LEN,  NMIXBUF_CNT, NAPREDBUF_LEN, NAPREDBUF_CNT, &
                    & MIXBUF, APREDBUF
USE VARBC_RAD, ONLY : LBC_RAD, LCOLDSTART_RAD, &
                    & VARBC_RAD_CONFIG, VARBC_RAD_GROUPS,  &
                    & VARBC_RAD_PRED,   VARBC_RAD_VARBCIX, &
                    & VARBC_RAD_MIN,    VARBC_RAD_GROUPDESCR
USE VARBC_ALLSKY, ONLY :   &
                    & LBC_ALLSKY, LCOLDSTART_ALLSKY, &
                    & VARBC_ALLSKY_CONFIG, VARBC_ALLSKY_GROUPS,  &
                    & VARBC_ALLSKY_PRED,   VARBC_ALLSKY_VARBCIX, &
                    & VARBC_ALLSKY_MIN,    VARBC_ALLSKY_GROUPDESCR
USE VARBC_TO3, ONLY : LBC_TO3, LCOLDSTART_TO3, &
                    & VARBC_TO3_CONFIG, VARBC_TO3_GROUPS,  &
                    & VARBC_TO3_PRED,   VARBC_TO3_VARBCIX, &
                    & VARBC_TO3_MIN,    VARBC_TO3_GROUPDESCR
USE VARBC_TCWV, ONLY : LBC_TCWV, LCOLDSTART_TCWV, &
                    & VARBC_TCWV_CONFIG, VARBC_TCWV_GROUPS,  &
                    & VARBC_TCWV_PRED,   VARBC_TCWV_VARBCIX, &
                    & VARBC_TCWV_MIN,    VARBC_TCWV_GROUPDESCR
USE VARBC_AIREP, ONLY: LBC_AIREP, LCOLDSTART_AIREP, &
                    & VARBC_AIREP_CONFIG, VARBC_AIREP_GROUPS,  &
                    & VARBC_AIREP_PRED,   VARBC_AIREP_VARBCIX, &
                    & VARBC_AIREP_MIN,    VARBC_AIREP_GROUPDESCR
USE VARBC_GBRAD, ONLY :   &
                    & LBC_GBRAD, LCOLDSTART_GBRAD, &
                    & VARBC_GBRAD_CONFIG, VARBC_GBRAD_GROUPS,  &
                    & VARBC_GBRAD_PRED,   VARBC_GBRAD_VARBCIX, &
                    & VARBC_GBRAD_MIN,    VARBC_GBRAD_GROUPDESCR
USE VARBC_SFCOBS, ONLY : LBC_SFCOBS, LCOLDSTART_SFCOBS, &
                    & VARBC_SFCOBS_CONFIG,   VARBC_SFCOBS_GROUPS,    &
                    & VARBC_SFCOBS_PRED,     VARBC_SFCOBS_VARBCIX,   &
                    & VARBC_SFCOBS_MIN,      VARBC_SFCOBS_GROUPDESCR

USE VARBC_TABLE, ONLY : NOBGROUP, JPMXNGROUP, JPMXNQCPARMS, &
  & CSTART_ZERO, CSTART_PRESCRIBED, CSTART_MODE

USE MPL_MODULE, ONLY : MPL_ALLREDUCE
USE ORDER_INDEPENDENT_SUMMATION_MOD , ONLY : ORDER_INDEP_GLOBAL_SUM2

USE MPL_BROADCAST_MOD, ONLY : MPL_BROADCAST

!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC VARBC_SETUP_TRAJ, VARBC_SETUP_MIN
PUBLIC VARBC_SAVE, VARBC_PRINT, VARBC_STATS, VARBC_MODE_HISTOGRAM
PUBLIC VARBC_COPY_TABLE

PUBLIC YVARBC, NOBGROUP, NOBPARAM, JPMXNPARAM, AFJPCOST 
PUBLIC IMASKRS, NHSTFGDEP_COMP, NHSTBINS, L_NOCYCLINGRUN
PUBLIC TYPE_VARBC

INTERFACE VARBC_SETUP_TRAJ
  MODULE PROCEDURE SETUP_TRAJ
END INTERFACE VARBC_SETUP_TRAJ

INTERFACE VARBC_SETUP_MIN
  MODULE PROCEDURE SETUP_MIN
END INTERFACE VARBC_SETUP_MIN

INTERFACE VARBC_SAVE
  MODULE PROCEDURE DUMP_TABLE
END INTERFACE VARBC_SAVE

INTERFACE VARBC_PRINT
  MODULE PROCEDURE PRINT_TABLE
END INTERFACE VARBC_PRINT

INTERFACE VARBC_STATS
  MODULE PROCEDURE COMPILE_STATISTICS
END INTERFACE VARBC_STATS

INTERFACE VARBC_MODE_HISTOGRAM
  MODULE PROCEDURE MODE_HISTOGRAM
END INTERFACE VARBC_MODE_HISTOGRAM


CHARACTER(LEN=*),   PARAMETER :: MODNAME    = 'VarBC_setup'

INTEGER(KIND=JPIM), PARAMETER :: JPVERSION  = 5    ! VarBC version number
INTEGER(KIND=JPIM), PARAMETER :: NHSTBINS   = 100  ! number of histogram bins
                    !  (must change VarBC version number when changing nhstbins)  

! Table for administration of bias groups
! ---------------------------------------
TYPE TYPE_VARBC
  INTEGER(KIND=JPIM)          :: NPARAM       ! number of bias parameters
  INTEGER(KIND=JPIM)          :: NCOUNT       ! data count
  CHARACTER(LEN=8)            :: OBSCLASS     ! observation class
  CHARACTER(LEN=80)           :: GROUPKEY     ! class-dependent group description
  INTEGER(KIND=JPIM), POINTER :: NPREDCS(:)   ! list of predictors
  REAL(KIND=JPRB), POINTER    :: APARAMS(:)   ! bias parameters - latest estimate
  REAL(KIND=JPRB), POINTER    :: ZPARAMS(:)   ! bias parameters - prescribed values
  INTEGER(KIND=JPIM)          :: NCSTART      ! coldstart option
  LOGICAL                     :: LLBKGCON     ! flag for background constraint
  LOGICAL                     :: LLMASKRS     ! flag for radiosonde masking
  LOGICAL                     :: LLMASKCLD    ! flag for cloud-cover masking
  LOGICAL                     :: LLMODE       ! flag for mode correction
  LOGICAL                     :: LLINCR       ! flag for incremental solution
  LOGICAL, POINTER            :: LLCONST(:)   ! flag for constant parameters
  REAL(KIND=JPRB)             :: OBSERR       ! rms obs error
  REAL(KIND=JPRB), POINTER    :: BKGERR(:)    ! background error std dev
  REAL(KIND=JPRB), POINTER    :: APARAM0(:)   ! background parameter values
  REAL(KIND=JPRB), POINTER    :: APARAM5(:)   ! trajectory parameter valuess
  REAL(KIND=JPRB), POINTER    :: ACHGVAR(:,:) ! change-of-variable operator
  REAL(KIND=JPRB), POINTER    :: ACVARIN(:,:) ! inverse change-of-variable
  REAL(KIND=JPRB), POINTER    :: AGRAD(:)     ! gradient w/r to bias parameters
  REAL(KIND=JPRB), POINTER    :: AGRAD0(:)    ! initial gradient w/r to bias parameters
  INTEGER(KIND=JPIM), POINTER :: NHSTFGDEP(:) ! histogram of background departures
  REAL(KIND=JPRB)             :: DFGDEP       ! histogram range
  REAL(KIND=JPRB)             :: QCPARMS(JPMXNQCPARMS)   ! QC parameters
END TYPE TYPE_VARBC

TYPE(TYPE_VARBC), ALLOCATABLE :: YVARBC(:)

CHARACTER(LEN=*),   PARAMETER :: CDFNAME = 'VARBC.cycle'  ! file name for cycling
 
INTEGER(KIND=JPIM), PARAMETER :: JPMXNPARAM = JPMXNPRED+1 ! max number of parameters per group

CHARACTER(LEN=80), ALLOCATABLE :: CKEYS(:)

INTEGER(KIND=JPIM) :: NOBPARAM   ! total number of bias parameters

REAL(KIND=JPRB)    :: AFJPCOST = 0.0_JPRB  ! initial contribution to cost function

INTEGER(KIND=JPIM) :: IMASKRS(360,181) ! Radio-sonde Mask (0/1)

! Arrays for parallel summation
! -----------------------------
INTEGER(KIND=JPIM), ALLOCATABLE :: NHSTFGDEP_COMP(:,:,:) ! nhstfgdep partial sum

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
LOGICAL            :: LCOLDSTART   ! Coldstart on all groups
LOGICAL            :: LBGCONSTR    ! Use background constraint for bias parameters
INTEGER(KIND=JPIM) :: NBGSTDV      ! Bkg error std dev in terms of eqv no of obs
LOGICAL            :: LCONSTANT    ! Constant VarBC switch 
LOGICAL            :: LMASKRS      ! Radio-sonde mask switch
LOGICAL            :: LMODE        ! Mode (not mean) correction switch
LOGICAL            :: LINCR        ! Incremental solution for VarBC parameters
                                   ! (i.e in 2nd and later minimisation we start
                                   ! from the latest estimates of the bias
                                   ! parameters). If false, we start from the
                                   ! background bias parameters.
LOGICAL            :: LCLEANTABLE  ! Remove groups during screening if zero data 
LOGICAL            :: L_NOCYCLINGRUN ! .T. rejects data instead of monitoring them

NAMELIST /NAMVARBC/ LCOLDSTART, &
                  & LBGCONSTR, NBGSTDV, &
                  & LCONSTANT, LMASKRS, LMODE, LINCR, &
                  & LCLEANTABLE, L_NOCYCLINGRUN
!-----------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE SETUP_TRAJ(CDFILENAME,KDATEINFO)
!-----------------------------------------------------------------------
!   setup_traj - Set up variational bias correction of observations

!   Purpose. 
!   --------
!   Definition of bias groups and bias models; cycling of bias parameters
!   and group definitions.

!   Interface.
!   ----------
!   CALL setup_traj ()

!   Optional: cdfilename  - Name of VarBC file to be read
!   Optional: kdateinfo   - Date and Time from VarBC file

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup
!        M Szyndel:  23-03-05 Add MSG, MTSAT and FY-2
!        T.Auligne:  09-12-05 Included scan bias correction (3 predictors)
!        T.Auligne:  09-12-05 Added Radiosonde mask option
!        D. Dee   :  19-12-05 Allow choice of predictors to change on the fly
!        N Bormann:  20-02-06 Add SSMIS, AMSRE, TMI
!        A Collard:  06-11-06 Add IASI   
!        D. Dee   :  2008/10/01 Generalise to support different types of observations
!        V Guidard:  08-10-15 dd optional argument kdateinfo for merge_varbc
!------------------------------------------------------------------------------------
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILENAME
INTEGER(KIND=JPIM), OPTIONAL, INTENT(OUT) :: KDATEINFO(2)
INTEGER(KIND=JPIM) :: JG, IOS
CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (setup_traj)'

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBC_setup:setup_traj',0,ZHOOK_HANDLE)

IF (PRESENT(KDATEINFO) .AND. .NOT.PRESENT(CDFILENAME)) THEN
  CALL ABOR1("setup_traj with optional arg kdateinfo but without optional arg cdfilename")
ENDIF

CALL GSTATS(1978,0)

WRITE(NULOUT,'(/,a)') MYNAME//': Setting up variational bias correction (VarBC)'

ALLOCATE(MPREDXCNT(0:JPMXNPRED,0:JPMXNPRED,1:JPMXNGROUP))
ALLOCATE(APREDMEAN(0:JPMXNPRED,1:JPMXNGROUP))
ALLOCATE(APREDXCOV(0:JPMXNPRED,0:JPMXNPRED,1:JPMXNGROUP))

IF (PRESENT(CDFILENAME)) THEN
  IF (PRESENT(KDATEINFO)) THEN
    CALL LOAD_TABLE(CDFILENAME,KDATEINFO)
  ELSE
    CALL LOAD_TABLE(CDFILENAME)
  ENDIF
ELSE
  ! Configure class modules
  ! ----------------------- 
  CALL VARBC_RAD_CONFIG
  IF (.NOT. LBC_RAD) &
    & WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class rad'

  CALL VARBC_ALLSKY_CONFIG
  IF (.NOT. LBC_ALLSKY) &
    & WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class allsky'

  CALL VARBC_TO3_CONFIG
  IF (.NOT. LBC_TO3) &
    & WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class to3'

  CALL VARBC_TCWV_CONFIG
  IF (.NOT. LBC_TCWV) &
    & WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class tcwv'

  CALL VARBC_AIREP_CONFIG
  IF (.NOT. LBC_AIREP) &
    & WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class airep'

  CALL VARBC_GBRAD_CONFIG
  IF (.NOT. LBC_GBRAD) &
    & WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class gbrad'

  CALL VARBC_SFCOBS_CONFIG
  IF (.NOT. LBC_SFCOBS) &
    & WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class sfcobs'

  ! Load table with cycled group definitions and parameter info
  ! -----------------------------------------------------------
  CALL LOAD_TABLE

  ! Set up VarBC groups and predictors
  ! ----------------------------------
  CALL SETUP_GROUPS
ENDIF



IF (LSCREEN) THEN

! Set group index in ODB
! ----------------------
  CALL SET_VARBCIX

! Cold start where needed
! ----------------------
  CALL COLDSTART

! Set background parameters
! -------------------------
  DO JG = 1, NOBGROUP
    YVARBC(JG)%APARAM0 = YVARBC(JG)%APARAMS
  ENDDO

ENDIF

IF (NOBGROUP==0) THEN
  WRITE(NULOUT,'(/,a)') MYNAME//': Nothing else to do.'
  CALL GSTATS(1978,1)
  IF (LHOOK) CALL DR_HOOK('VarBC_setup:setup_traj',1,ZHOOK_HANDLE)
  RETURN
ENDIF

! Get data counts and other group statistics from ODB
! ---------------------------------------------------
IF (.NOT.PRESENT(CDFILENAME)) CALL DATA_STATS

! Trajectory = latest estimate
! ----------------------------
DO JG = 1, NOBGROUP
  ALLOCATE(YVARBC(JG)%APARAM5(YVARBC(JG)%NPARAM))
  YVARBC(JG)%APARAM5 = YVARBC(JG)%APARAMS
ENDDO

! Reset fg-departure histograms
! -----------------------------
IF (LSCREEN) THEN
  DO JG = 1, NOBGROUP
    YVARBC(JG)%NHSTFGDEP(1:NHSTBINS) = 0
  ENDDO 
ENDIF

! Reset predictor statistics 
! --------------------------
IF (LIFSTRAJ) THEN
  MPREDXCNT(0:JPMXNPRED,0:JPMXNPRED,1:NOBGROUP) = 0
  APREDMEAN(0:JPMXNPRED,1:NOBGROUP)             = 0.0_JPRB
  APREDXCOV(0:JPMXNPRED,0:JPMXNPRED,1:NOBGROUP) = 0.0_JPRB
ENDIF

! Allocate buffers for computing reprocible statistics
! ----------------------------------------------------
IF (LIFSTRAJ .AND. LREPRO4DVAR) THEN
  !
  ! 300 = estimated average of body entries per observation 
  !
  NMIXBUF_LEN = NOBTOT*(2+300)
  NAPREDBUF_LEN = NOBTOT*JPMXNPARAM
  ALLOCATE(MIXBUF(NMIXBUF_LEN))
  ALLOCATE(APREDBUF(NAPREDBUF_LEN))
  NMIXBUF_CNT = 0
  NAPREDBUF_CNT = 0
ENDIF

! Print the tables
! ----------------
CALL PRINT_TABLE(0,LDVERBOSE=.TRUE.)
CALL PRINT_TABLE(1,LDVERBOSE=.TRUE.)
CALL PRINT_TABLE(5)

CALL GSTATS(1978,1)

IF (LHOOK) CALL DR_HOOK('VarBC_setup:setup_traj',1,ZHOOK_HANDLE)

END SUBROUTINE SETUP_TRAJ

!-----------------------------------------------------------------------------
SUBROUTINE SETUP_GROUPS

! 0. on entry:
!    - table from previous cycle has been loaded in yvarbc
!    - class modules have been initialised
! 1. initialise this module 
! 2. find VarBC data groups in ODB
! 3. append new groups to the table, with nparam=0
! 4. check entire table for modifications


INTEGER(KIND=JPIM) :: INPARAM, INCSTART
INTEGER(KIND=JPIM) :: IG, JG, IP
LOGICAL            :: LLMODIFY, LLRESET, LLMODE
INTEGER(KIND=JPIM) :: JGKEEP(JPMXNGROUP) 
INTEGER(KIND=JPIM) :: IPREDCS(JPMXNPARAM), IPREDCS_C(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZPARAMS(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZDFGDEP
REAL(KIND=JPRB)    :: ZQCPARMS(JPMXNQCPARMS)

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (setup_groups)'

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:setup_groups',0,ZHOOK_HANDLE)

WRITE(NULOUT,'(/,a)') MYNAME//': Defining groups'

! Default settings:
! ----------------
LCOLDSTART = .FALSE. ! Do not force a coldstart  
LCLEANTABLE = .FALSE. ! Do not remove items from table when no data 
L_NOCYCLINGRUN = .FALSE. ! Monitor EXPERIMENTAL data

! Read namelist parameters for settings applying to all groups:
! ------------------------------------------------------------
WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC, first iteration'
CALL POSNAM(NULNAM,'NAMVARBC')
READ(NULNAM,NAMVARBC)

IF (LSCREEN) THEN

! Force coldstart on all data (UNUSUAL)
! ---------------------------
  IF (LCOLDSTART) THEN  ! Ignore the cycled table
    NOBGROUP = 0
    NOBPARAM = 0
    WRITE(NULOUT,'(a)') MYNAME//': Forced cold start: Building new group table'
  ENDIF

! Clean the table
! ---------------
  IG = 0
  DO JG = 1, NOBGROUP
    IF (YVARBC(JG)%OBSCLASS=='none') THEN
      WRITE(NULOUT,'(a,i0,a)') MYNAME//': Marking group ', JG, &
     &                       ' for deletion (class=none)'
    ELSEIF (LCLEANTABLE .AND. YVARBC(JG)%NCOUNT==0) THEN  
      WRITE(NULOUT,'(a,i0,a)') MYNAME//': Marking group ', JG, &
     &                       ' for deletion (ncount=0)'
    ELSE
      IG = IG + 1
      JGKEEP(IG) = JG
    ENDIF
  ENDDO
  IF (IG/=NOBGROUP) THEN
    NOBGROUP = IG
    CALL COMPRESS_TABLE (JGKEEP)
  ENDIF

! Add new data groups present in ODB
! ----------------------------------
  ALLOCATE(CKEYS(JPMXNGROUP))

  IF (LBC_RAD) THEN
    CALL VARBC_RAD_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS ('rad', CKEYS, IG)
  ENDIF
  IF (LBC_ALLSKY) THEN
    CALL VARBC_ALLSKY_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS ('allsky', CKEYS, IG)
  ENDIF
  IF (LBC_TO3) THEN
    CALL VARBC_TO3_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS ('to3', CKEYS, IG)
  ENDIF
  IF (LBC_TCWV) THEN
    CALL VARBC_TCWV_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS ('tcwv', CKEYS, IG)
  ENDIF
  IF (LBC_AIREP) THEN
    CALL VARBC_AIREP_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS ('airep', CKEYS, IG)
  ENDIF
  IF (LBC_GBRAD) THEN
    CALL VARBC_GBRAD_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS ('gbrad', CKEYS, IG)
  ENDIF
  IF (LBC_SFCOBS) THEN
    CALL VARBC_SFCOBS_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS ('sfcobs', CKEYS, IG)
  ENDIF

  DEALLOCATE(CKEYS)

ENDIF

! Check all groups in the table; modify or delete any groups that
! are inconsistent with the current bias group definitions
! ---------------------------------------------------------------
IF (NOBGROUP>0) THEN

  WRITE(NULOUT,'(a)') MYNAME//': Checking existing group tables'
! WRITE(nulout,'('' LBC_AIREP= '',L1)') LBC_AIREP
  
  IG = 0   
  DO JG = 1, NOBGROUP
!   WRITE(nulout,'('' jg= '',i10,x,a)') jg,yvarbc(jg)%obsclass
    LLMODE = .FALSE.

!   Get the a-priori predictor information for this group.

    IF     (LBC_RAD .AND. YVARBC(JG)%OBSCLASS=='rad') THEN

      CALL VARBC_RAD_PRED ( YVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, LLMODE, INCSTART, ZDFGDEP, ZQCPARMS )      

    ELSEIF (LBC_ALLSKY .AND. YVARBC(JG)%OBSCLASS=='allsky') THEN

      CALL VARBC_ALLSKY_PRED ( YVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSEIF (LBC_TO3 .AND. YVARBC(JG)%OBSCLASS=='to3') THEN

      CALL VARBC_TO3_PRED ( YVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSEIF (LBC_TCWV .AND. YVARBC(JG)%OBSCLASS=='tcwv') THEN

      CALL VARBC_TCWV_PRED ( YVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSEIF (LBC_AIREP .AND. YVARBC(JG)%OBSCLASS=='airep') THEN

      CALL VARBC_AIREP_PRED ( YVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )
    ELSEIF (LBC_GBRAD .AND. YVARBC(JG)%OBSCLASS=='gbrad') THEN

      CALL VARBC_GBRAD_PRED ( YVARBC(JG)%GROUPKEY, INPARAM, &
                            & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSEIF (LBC_SFCOBS .AND. YVARBC(JG)%OBSCLASS=='sfcobs') THEN

      CALL VARBC_SFCOBS_PRED ( YVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSE

      INPARAM = 0        ! Triggers deletion from the table

    ENDIF

!   We now have information for this group:

!     inparam            : number of predictors, if any 
!     ipredcs(1:inparam) : list of predictors, if any 
!     zparams(1:inparam) : prescribed parameter values, if any
!     llreset            : if true then reset parameters to prescribed values
!     llmode             : if true then correct mode instead of mean
!     incstart           : coldstart method, if needed
!     zdfgdep            : range to use for binning first-guess departures
!     zqcparms           : quality control parameters

!   There are five possibilities:

!     keep, new addition
!     keep, as is
!     keep, but modify predictors
!     keep, but reset parameter values
!     delete (if inparam==0)
  
    IF (INPARAM>0) THEN 

      IG = IG + 1
      JGKEEP(IG) = JG
      YVARBC(JG)%LLMODE  = LLMODE
      YVARBC(JG)%NCSTART = INCSTART
      YVARBC(JG)%DFGDEP  = ZDFGDEP
      YVARBC(JG)%QCPARMS(1:JPMXNQCPARMS) = ZQCPARMS(1:JPMXNQCPARMS)

!     Modify if the predictor selection has changed

      LLMODIFY = (LLRESET .OR. INPARAM/=YVARBC(JG)%NPARAM)
      IF (.NOT. LLMODIFY) THEN
        IPREDCS_C(1:YVARBC(JG)%NPARAM) = YVARBC(JG)%NPREDCS
        DO IP = 1, INPARAM
          LLMODIFY = (LLMODIFY .OR. (IPREDCS(IP)/=IPREDCS_C(IP)))
        ENDDO
      ENDIF

      IF (LLMODIFY) THEN
        WRITE(NULOUT,'(a,i0,a)') MYNAME//': Modifying group ', JG, &
                 & ' (class '//TRIM(YVARBC(JG)%OBSCLASS)//', key '//TRIM(YVARBC(JG)%GROUPKEY)//')'
        CALL MODIFY (JG, INPARAM, IPREDCS, ZPARAMS, LLRESET)
      ENDIF

    ELSE

      WRITE(NULOUT,'(a,i0,a)') MYNAME//': Marking for deletion group ', JG, &
                 & ' (class '//TRIM(YVARBC(JG)%OBSCLASS)//', key '//TRIM(YVARBC(JG)%GROUPKEY)//')'

    ENDIF

  ENDDO

! If there are any groups to delete, then push the table entries

  IF (IG/=NOBGROUP) THEN
    NOBGROUP = IG
    CALL COMPRESS_TABLE (JGKEEP)
  ENDIF

ENDIF

! Read namelist parameters to override settings applying to individual groups:
! ---------------------------------------------------------------------------
WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC, second iteration'
CALL POSNAM(NULNAM,'NAMVARBC')
READ(NULNAM,NAMVARBC)

WRITE(NULOUT,'(a,i6)') MYNAME//': Total number of bias groups = ', NOBGROUP
WRITE(NULOUT,'(a,i6)') MYNAME//': Total number of parameters  = ', NOBPARAM

IF (LHOOK) CALL DR_HOOK('VarBCsetup:setup_groups',1,ZHOOK_HANDLE)

END SUBROUTINE SETUP_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE ADD_GROUPS (CDCLASS, CDKEYS, KNG)

! Add groups to the table if not already there

INTEGER(KIND=JPIM), INTENT(IN) :: KNG
CHARACTER(LEN=*),   INTENT(IN) :: CDCLASS, CDKEYS(:)

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (add_groups)'

INTEGER(KIND=JPIM) :: IN, IG, JG
LOGICAL            :: LLNEW
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:add_groups',0,ZHOOK_HANDLE)

IF (KNG>0) THEN

  IN = NOBGROUP
  DO IG = 1, KNG  
    LLNEW = .TRUE. 
    DO JG = 1, NOBGROUP    ! see if this group is already in the table
      IF (YVARBC(JG)%OBSCLASS /= CDCLASS) CYCLE
      IF (YVARBC(JG)%GROUPKEY == CDKEYS(IG)) THEN
        LLNEW = .FALSE.
        EXIT
      ENDIF
    ENDDO
    IF (LLNEW) THEN
      IN = IN + 1
      IF (IN>SIZE(YVARBC)) &
      & CALL ABOR1(MYNAME//': Insufficient allocation - increase jpmxngroup')
      WRITE(NULOUT,'(a,i0,a)') MYNAME//': Adding group ', IN, &
                 & ' (class '//TRIM(CDCLASS)//', key '//TRIM(CDKEYS(IG))//')'

      YVARBC(IN)%OBSCLASS  = CDCLASS    ! class for this group
      YVARBC(IN)%GROUPKEY  = CDKEYS(IG)
      YVARBC(IN)%NPARAM    = 0          ! this will trigger new predictor settings   
      YVARBC(IN)%NCOUNT    = 0          !     
      ALLOCATE(YVARBC(IN)%NHSTFGDEP(NHSTBINS)) 
      YVARBC(IN)%NHSTFGDEP = 0          ! histogram of bkg departures
    
    ENDIF
  ENDDO

  IF (IN > NOBGROUP) THEN
    WRITE(NULOUT,'(a,i6,a)') MYNAME//': Added ', IN-NOBGROUP, &
                                      & ' groups in class '//TRIM(CDCLASS) 
    NOBGROUP = IN
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBCsetup:add_groups',1,ZHOOK_HANDLE)

END SUBROUTINE ADD_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE MODIFY (KGROUP, KPARAM, KPREDCS, PPARAMS, LDRESET)

! Modify predictors and parameter values for group kgroup in yvarbc.
! This also includes new groups (if yvarbc(jg)%nparam==0) and
! resetting parameters in existing groups (if ldreset=.true.)
 
INTEGER(KIND=JPIM), INTENT(IN) :: KGROUP
INTEGER(KIND=JPIM), INTENT(IN) :: KPARAM
INTEGER(KIND=JPIM), INTENT(IN) :: KPREDCS(JPMXNPARAM)
REAL(KIND=JPRB)   , INTENT(IN) :: PPARAMS(JPMXNPARAM)
LOGICAL           , INTENT(IN) :: LDRESET

INTEGER(KIND=JPIM) :: JG, IP, JP, INPARAM_C 
LOGICAL            :: LLNEW
INTEGER(KIND=JPIM) :: IPREDCS_C(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZPARAMS_C(JPMXNPARAM)

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (modify)'

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:modify',0,ZHOOK_HANDLE)

! Reallocate arrays if necessary
! ------------------------------
JG = KGROUP
INPARAM_C = YVARBC(JG)%NPARAM
LLNEW = (INPARAM_C==0)
IPREDCS_C(1:INPARAM_C) = YVARBC(JG)%NPREDCS
ZPARAMS_C(1:INPARAM_C) = YVARBC(JG)%APARAMS
IF (KPARAM/=INPARAM_C) THEN ! reallocate arrays
  IF (.NOT. LLNEW) THEN ! save and deallocate
    DEALLOCATE(YVARBC(JG)%NPREDCS) 
    DEALLOCATE(YVARBC(JG)%APARAMS) 
    DEALLOCATE(YVARBC(JG)%APARAM0) 
  ENDIF
  YVARBC(JG)%NPARAM = KPARAM
  ALLOCATE(YVARBC(JG)%NPREDCS(KPARAM))
  ALLOCATE(YVARBC(JG)%APARAMS(KPARAM))
  ALLOCATE(YVARBC(JG)%APARAM0(KPARAM))
  NOBPARAM = NOBPARAM + KPARAM - INPARAM_C  ! update the total parameter count
ENDIF

! Set the list of predictors and parameter values
! -----------------------------------------------
YVARBC(JG)%NPREDCS(1:KPARAM) = KPREDCS(1:KPARAM)

IF (LLNEW .OR. LDRESET) THEN    ! Set to a priori parameter values where available
 
  YVARBC(JG)%APARAMS(1:KPARAM) = PPARAMS(1:KPARAM)   

ELSE               ! Existing group: Use cycled parameter values where predictors match

  YVARBC(JG)%APARAMS = 0.0_JPRB   
  DO IP = 1, KPARAM
    DO JP = 1, INPARAM_C
      IF (KPREDCS(IP)==IPREDCS_C(JP)) YVARBC(JG)%APARAMS(IP) = ZPARAMS_C(JP)
    ENDDO
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBCsetup:modify',1,ZHOOK_HANDLE)

END SUBROUTINE MODIFY
!-----------------------------------------------------------------------------

SUBROUTINE COLDSTART

INTEGER(KIND=JPIM) :: IX, IB(1)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE, ZM

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (coldstart)'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:coldstart',0,ZHOOK_HANDLE)

DO IX = 1, NOBGROUP

! Cold start (or restart) is triggered by RMDI parameter values
! -------------------------------------------------------------

  IF ((YVARBC(IX)%OBSCLASS=='rad'    .AND. LCOLDSTART_RAD   ) .OR. &
   &  (YVARBC(IX)%OBSCLASS=='to3'    .AND. LCOLDSTART_TO3   ) .OR. &
   &  (YVARBC(IX)%OBSCLASS=='tcwv  ' .AND. LCOLDSTART_TCWV  ) .OR. &
   &  (YVARBC(IX)%OBSCLASS=='allsky' .AND. LCOLDSTART_ALLSKY) .OR. &
   &  (YVARBC(IX)%OBSCLASS=='airep'  .AND. LCOLDSTART_AIREP ) .OR. &
   &  (YVARBC(IX)%OBSCLASS=='gbrad'  .AND. LCOLDSTART_GBRAD ) .OR. &
   &  (YVARBC(IX)%OBSCLASS=='sfcobs' .AND. LCOLDSTART_SFCOBS)) THEN
     YVARBC(IX)%APARAMS=RMDI
  ENDIF

  IF (.NOT. (ANY(YVARBC(IX)%APARAMS==RMDI)) ) CYCLE 

! Several options:
! ---------------
  IF (YVARBC(IX)%NCSTART==CSTART_ZERO) THEN

!   Initialise to zero
!   ------------------
    YVARBC(IX)%APARAMS = 0.0_JPRB
    WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to zero for group ', IX, &
                 & ' (class '//TRIM(YVARBC(IX)%OBSCLASS)//', key '//TRIM(YVARBC(IX)%GROUPKEY)//')'

  ELSEIF (YVARBC(IX)%NCSTART==CSTART_PRESCRIBED) THEN

    YVARBC(IX)%APARAMS = YVARBC(IX)%ZPARAMS
    WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to prescribed values for group ', IX, &
                 & ' (class '//TRIM(YVARBC(IX)%OBSCLASS)//', key '//TRIM(YVARBC(IX)%GROUPKEY)//')'

  ELSEIF (YVARBC(IX)%NCSTART==CSTART_MODE) THEN
  
!   Use the mode of the first-guess departures if possible 
!   ------------------------------------------------------     
    IF (SUM(YVARBC(IX)%NHSTFGDEP(:))>0) THEN ! Histogram of uncorrected departures is defined

      YVARBC(IX)%APARAMS(:) = 0.0_JPRB

      IF (YVARBC(IX)%NPREDCS(1)==0) THEN   ! Only makes sense for p0 (constant)
        IB = MAXLOC(YVARBC(IX)%NHSTFGDEP(:))       
        ZM = YVARBC(IX)%DFGDEP * (REAL(IB(1))/REAL(NHSTBINS) - 0.5_JPRB)       
        YVARBC(IX)%APARAMS(1:1) = ZM
        WRITE(NULOUT,'(a,g10.2e2,a,i0,a)') &
      & MYNAME//': Bias parameters set to mode = ', ZM,' for group ', IX, &
                 & ' (class '//TRIM(YVARBC(IX)%OBSCLASS)//', key '//TRIM(YVARBC(IX)%GROUPKEY)//')'
        WRITE(NULOUT,'(a,i0,a)') &
      & MYNAME//': Using the mode of uncorrected departures to initialise group ', IX, &
                 & ' (class '//TRIM(YVARBC(IX)%OBSCLASS)//', key '//TRIM(YVARBC(IX)%GROUPKEY)//')'
      ELSE
        WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to zero for group ', IX, &
                 & ' (class '//TRIM(YVARBC(IX)%OBSCLASS)//', key '//TRIM(YVARBC(IX)%GROUPKEY)//')'
      ENDIF  
      
    ELSE
      YVARBC(IX)%APARAMS(:) = RMDI
    ENDIF    
    
  ENDIF

! quality control
! ---------------
  IF (ABS(SUM(YVARBC(IX)%APARAMS))>=YVARBC(IX)%QCPARMS(1)) THEN 
    YVARBC(IX)%APARAMS = RMDI
    WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to RMDI for group ', IX, &
                 & ' (class '//TRIM(YVARBC(IX)%OBSCLASS)//', key '//TRIM(YVARBC(IX)%GROUPKEY)//')'
  ELSEIF (ABS(SUM(YVARBC(IX)%APARAMS))>YVARBC(IX)%QCPARMS(2)) THEN
    YVARBC(IX)%APARAMS = 0.0_JPRB
    WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to zero for group ', IX, &
                 & ' (class '//TRIM(YVARBC(IX)%OBSCLASS)//', key '//TRIM(YVARBC(IX)%GROUPKEY)//')'
  ENDIF
          
  YVARBC(IX)%APARAM0 = YVARBC(IX)%APARAMS

ENDDO

IF (LHOOK) CALL DR_HOOK('VarBCsetup:coldstart',1,ZHOOK_HANDLE)

END SUBROUTINE COLDSTART   
!-----------------------------------------------------------------------------

SUBROUTINE COMPRESS_TABLE (KGKEEP)

INTEGER(KIND=JPIM), INTENT(IN) :: KGKEEP(JPMXNGROUP) 

INTEGER(KIND=JPIM) :: IG, JG, INPARAM

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (compress_table)'

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:compress_table',0,ZHOOK_HANDLE)

NOBPARAM = 0
DO IG = 1, NOBGROUP
  JG = KGKEEP(IG)
  IF (JG/=IG) THEN
    YVARBC(IG)%OBSCLASS  = YVARBC(JG)%OBSCLASS 
    YVARBC(IG)%GROUPKEY  = YVARBC(JG)%GROUPKEY
    YVARBC(IG)%NCOUNT    = YVARBC(JG)%NCOUNT
    YVARBC(IG)%NCSTART   = YVARBC(JG)%NCSTART
    YVARBC(IG)%NHSTFGDEP = YVARBC(JG)%NHSTFGDEP
    YVARBC(IG)%DFGDEP    = YVARBC(JG)%DFGDEP
    YVARBC(IG)%QCPARMS(1:JPMXNQCPARMS) = YVARBC(JG)%QCPARMS(1:JPMXNQCPARMS)
    IF (YVARBC(IG)%NPARAM/=YVARBC(JG)%NPARAM) THEN
      DEALLOCATE(YVARBC(IG)%NPREDCS) 
      DEALLOCATE(YVARBC(IG)%APARAMS) 
      DEALLOCATE(YVARBC(IG)%APARAM0) 
      INPARAM = YVARBC(JG)%NPARAM  
      YVARBC(IG)%NPARAM = INPARAM 
      ALLOCATE(YVARBC(IG)%NPREDCS(INPARAM))
      ALLOCATE(YVARBC(IG)%APARAMS(INPARAM))
      ALLOCATE(YVARBC(IG)%APARAM0(INPARAM))
    ENDIF
    YVARBC(IG)%NPREDCS = YVARBC(JG)%NPREDCS
    YVARBC(IG)%APARAMS = YVARBC(JG)%APARAMS
    YVARBC(IG)%APARAM0 = YVARBC(JG)%APARAMS
  ENDIF
  NOBPARAM = NOBPARAM + YVARBC(IG)%NPARAM
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBCsetup:compress_table',1,ZHOOK_HANDLE)

END SUBROUTINE COMPRESS_TABLE
!-----------------------------------------------------------------------------

SUBROUTINE SETUP_MIN (KPARAM)   

! During minimisation, parameter increments are defined with 
! respect to the estimates used in the latest trajectory run.
! The minimisation therefore always starts with zero increments 
! for the parameters (see SUVAZX). In order to correctly 
! compute the background term (if any), the change-of-variable 
! routines for the parameter section of the control variable 
! therefore require the background parameters as well as the 
! estimates used in the latest trajectory run.

!   Externals.
!   ----------
!   DSYTRD, DSTEQR from LAPACK


! Proper conditioning of the minimisation depends on knowledge
! of the active data count for each bias group, and the (typical)
! observation error standard deviation for those data.

INTEGER(KIND=JPIM), INTENT(OUT) :: KPARAM

INTEGER(KIND=JPIM) :: INCOUNT, INPARAM
INTEGER(KIND=JPIM) :: I, J, IX, JP, IP, INFO(1) 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: INBKG(JPMXNGROUP)

REAL(KIND=JPRB)    :: ZHESSIAN(JPMXNPARAM,JPMXNPARAM)
REAL(KIND=JPRB)    :: ZEIGNVEC(JPMXNPARAM,JPMXNPARAM)
REAL(KIND=JPRB)    :: ZEIGNVAL(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZSUBDIAG(JPMXNPARAM-1), ZTAU(JPMXNPARAM-1) 
REAL(KIND=JPRB)    :: ZWORK(JPMXNPARAM*JPMXNPARAM)

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (setup_min)'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:setup_min',0,ZHOOK_HANDLE)

CALL GSTATS(1979,0)

WRITE(NULOUT,'(/,a)') MYNAME//': Setting up for minimisation'

! Default settings:
! ----------------
LBGCONSTR  = .TRUE.  ! Use background constraint for parameter values
NBGSTDV    =  10000  ! Equivalent obs count for bkg constraint
LCONSTANT  = .FALSE. ! Do not keep varbc parameters constant
LMASKRS    = .FALSE. ! Do not use radiosonde mask
LMODE      = .FALSE. ! Do not correct the mode
LINCR      = .FALSE. ! Do not use the latest parameters estimate

! Read namelist parameters for default settings:
! ---------------------------------------------
WRITE(NULOUT,'(2a)') MYNAME//': Reading namelist NAMVARBC for ', &
                    & 'minimisation options'
CALL POSNAM(NULNAM,'NAMVARBC')
READ(NULNAM,NAMVARBC)

! Configure class modules
! ----------------------- 
CALL VARBC_RAD_CONFIG
CALL VARBC_ALLSKY_CONFIG
CALL VARBC_TO3_CONFIG
CALL VARBC_TCWV_CONFIG
CALL VARBC_AIREP_CONFIG
CALL VARBC_GBRAD_CONFIG
CALL VARBC_SFCOBS_CONFIG

! Load table with cycled group definitions and parameter info
! -----------------------------------------------------------
CALL LOAD_TABLE 
KPARAM = NOBPARAM                      

! Get data counts and rms(obs error stdv) from ODB
! ------------------------------------------------
CALL DATA_STATS

! Collect settings in main varbc table
! ------------------------------------
DO IX = 1, NOBGROUP

! Default settings

  INBKG(IX) = NBGSTDV  ! used for defining bkg error std dev, below
  YVARBC(IX)%LLBKGCON  = LBGCONSTR
  YVARBC(IX)%LLMASKRS  = LMASKRS
  YVARBC(IX)%LLMASKCLD = .FALSE.
  YVARBC(IX)%LLMODE    = LMODE
  YVARBC(IX)%LLINCR    = LINCR
  ALLOCATE(YVARBC(IX)%LLCONST(1:YVARBC(IX)%NPARAM))
  ALLOCATE(YVARBC(IX)%APARAM5(1:YVARBC(IX)%NPARAM))
  YVARBC(IX)%LLCONST(:) = LCONSTANT
  YVARBC(IX)%APARAM5(:) = YVARBC(IX)%APARAMS(:)

! Override with class-dependent settings
! -----------------------------------------
  IF     (YVARBC(IX)%OBSCLASS=='rad'   ) THEN
        
    CALL VARBC_RAD_MIN (YVARBC(IX)%GROUPKEY, YVARBC(IX)%NPARAM, &
                      & YVARBC(IX)%LLCONST, INBKG(IX), YVARBC(IX)%LLMASKRS, &
                      & YVARBC(IX)%LLMODE, YVARBC(IX)%LLINCR, YVARBC(IX)%DFGDEP, &
                      & YVARBC(IX)%LLMASKCLD )

  ELSEIF (YVARBC(IX)%OBSCLASS=='allsky') THEN

    CALL VARBC_ALLSKY_MIN (YVARBC(IX)%GROUPKEY, YVARBC(IX)%NPARAM, &
                      & YVARBC(IX)%LLCONST, INBKG(IX), YVARBC(IX)%LLMASKRS, &
                      & YVARBC(IX)%LLMODE, YVARBC(IX)%DFGDEP )

  ELSEIF (YVARBC(IX)%OBSCLASS=='to3'   ) THEN

    CALL VARBC_TO3_MIN (YVARBC(IX)%GROUPKEY, YVARBC(IX)%NPARAM, &
                      & INBKG(IX), YVARBC(IX)%DFGDEP)

  ELSEIF (YVARBC(IX)%OBSCLASS=='tcwv'  ) THEN

    CALL VARBC_TCWV_MIN (YVARBC(IX)%GROUPKEY, YVARBC(IX)%NPARAM, &
                      & INBKG(IX), YVARBC(IX)%DFGDEP)

  ELSEIF (YVARBC(IX)%OBSCLASS=='airep'  ) THEN

    CALL VARBC_AIREP_MIN (YVARBC(IX)%GROUPKEY, YVARBC(IX)%NPARAM, &
                      & INBKG(IX), YVARBC(IX)%DFGDEP)

  ELSEIF (YVARBC(IX)%OBSCLASS=='gbrad'  ) THEN

    CALL VARBC_GBRAD_MIN (YVARBC(IX)%GROUPKEY, YVARBC(IX)%NPARAM, &
                        & YVARBC(IX)%LLCONST, INBKG(IX), &
                        & YVARBC(IX)%LLMODE, YVARBC(IX)%DFGDEP)

  ELSEIF (YVARBC(IX)%OBSCLASS=='sfcobs'    ) THEN

    CALL VARBC_SFCOBS_MIN  (YVARBC(IX)%GROUPKEY, YVARBC(IX)%NPARAM, &
                          & YVARBC(IX)%NCOUNT, INBKG(IX), YVARBC(IX)%DFGDEP)

  ELSE

    CALL ABOR1(MYNAME//': unsupported class.')

  ENDIF

  IF (INBKG(IX)<0) YVARBC(IX)%LLBKGCON = .FALSE.  ! no background constraint

! Override from NAMVARBC to keep all parameters constant:
! ------------------------------------------------------
  IF (LCONSTANT) YVARBC(IX)%LLCONST(:) = .TRUE.
        
ENDDO

! Load radiosonde mask if needed
! ------------------------------
IMASKRS(:,:)  =  0
DO IX = 1, NOBGROUP
  IF (YVARBC(IX)%LLMASKRS) THEN
    WRITE(NULOUT,'(a)') myname//': Opening radiosonde mask file'
    OPEN(169,FILE='mask_asc')
    READ(169,'(1X,90I1)') imaskrs
    CLOSE(169)
    EXIT
  ENDIF  
ENDDO

! For each parameter group, set the background error std dev and
! precompute the transformation needed for change-of-variable routines
! --------------------------------------------------------------------
DO IX = 1, NOBGROUP
  INPARAM = YVARBC(IX)%NPARAM
  INCOUNT = YVARBC(IX)%NCOUNT

  ALLOCATE(YVARBC(IX)%BKGERR(INPARAM))
  ALLOCATE(YVARBC(IX)%ACHGVAR(INPARAM,INPARAM))
  ALLOCATE(YVARBC(IX)%ACVARIN(INPARAM,INPARAM))

! Initialize (1st and final) gradients w/r to the bias parameters
! ---------------------------------------------------------------
  ALLOCATE(YVARBC(IX)%AGRAD0(INPARAM))
  ALLOCATE(YVARBC(IX)%AGRAD(INPARAM))
  YVARBC(IX)%AGRAD0(:) = 0.0_JPRB
  YVARBC(IX)%AGRAD(:)  = 0.0_JPRB

! Set the background error, based on equivalent number of observations
! --------------------------------------------------------------------
  IF (INBKG(IX)>0) THEN
    YVARBC(IX)%BKGERR(1:INPARAM) = YVARBC(IX)%OBSERR/SQRT(REAL(INBKG(IX)))
  ELSE
    YVARBC(IX)%LLBKGCON  = .FALSE.
    YVARBC(IX)%BKGERR(1:INPARAM) = -1.0_JPRB
  ENDIF

  IF (INCOUNT==0) THEN ! this parameter group is not active in minimisation;
                       ! use the identity for change-of-variable routines
    YVARBC(IX)%LLBKGCON = .FALSE.
    YVARBC(IX)%ACHGVAR = 0.0_JPRB
    YVARBC(IX)%ACVARIN = 0.0_JPRB
    DO IP = 1, INPARAM
      YVARBC(IX)%ACHGVAR(IP,IP) = 1.0_JPRB
      YVARBC(IX)%ACVARIN(IP,IP) = 1.0_JPRB
    ENDDO

  ELSE  ! this parameter group is active
  
! Approximate the Hessian for this group, based on predictor 
! statistics collected in the previous trajectory run
! ----------------------------------------------------------
    DO IP = 1, INPARAM
      I = YVARBC(IX)%NPREDCS(IP)
      DO JP = IP, INPARAM
        J = YVARBC(IX)%NPREDCS(JP)
        ZHESSIAN(IP,JP) = (INCOUNT/YVARBC(IX)%OBSERR**2)*(APREDXCOV(I,J,IX) + &
                                              & APREDMEAN(I,IX)*APREDMEAN(J,IX))
        ZHESSIAN(JP,IP) = ZHESSIAN(IP,JP) ! (not necessary)
      ENDDO
      IF (YVARBC(IX)%LLBKGCON) &
      & ZHESSIAN(IP,IP) = 1.0_JPRB/YVARBC(IX)%BKGERR(IP)**2 + ZHESSIAN(IP,IP)
    ENDDO

! Compute the symmetric square root (using LAPACK routines DSYTRD and DSTEQR)

    IF (INPARAM==1) THEN      ! scalar case (one predictor)
                              ! ---------------------------
      ZEIGNVAL(1) = ZHESSIAN(1,1)
      IF (ZEIGNVAL(1)<=0) THEN
        WRITE(NULERR,*) MYNAME//': group ', IX, ' eigenvalue: ', ZEIGNVAL(1)
        CALL ABOR1(MYNAME//': non-positive hessian')
      ENDIF
      YVARBC(IX)%ACHGVAR(1,1) =          SQRT(ZEIGNVAL(1))
      YVARBC(IX)%ACVARIN(1,1) = 1.0_JPRB/SQRT(ZEIGNVAL(1))

    ELSE                      ! matrix case (more than one predictor)
                              ! -------------------------------------
      CALL DSYTRD('U',INPARAM,ZHESSIAN,JPMXNPARAM,ZEIGNVAL,ZSUBDIAG,&
                 &    ZTAU,ZWORK,JPMXNPARAM*JPMXNPARAM,INFO(1))
      IF (INFO(1)/=0) THEN
        WRITE(NULERR,*) MYNAME//': info = ', INFO(1), ' on return from DSYTRD'
        CALL ABOR1(MYNAME//': problem with DSYTRD')
      ENDIF
      CALL DSTEQR('I',INPARAM,ZEIGNVAL,ZSUBDIAG,ZEIGNVEC,JPMXNPARAM,ZWORK,INFO(1))
      IF (INFO(1)/=0) THEN
        WRITE(NULERR,*) MYNAME//': info = ', INFO(1), ' on return from DSTEQR'
        CALL ABOR1(MYNAME//': problem with DSTEQR')
      ENDIF
      IF (ANY(ZEIGNVAL(1:INPARAM)<=0)) THEN
        WRITE(NULERR,*) MYNAME//': group ', IX, ' eigenvalues: ', &
                                  & ZEIGNVAL(1:INPARAM)
        CALL ABOR1(MYNAME//': non-positive hessian')
      ENDIF
      DO IP = 1, INPARAM
        DO JP = IP, INPARAM
          YVARBC(IX)%ACHGVAR(IP,JP) = SUM(ZEIGNVEC(IP,1:INPARAM) * &
           & SQRT(         ZEIGNVAL(1:INPARAM))*ZEIGNVEC(JP,1:INPARAM))  
          YVARBC(IX)%ACHGVAR(JP,IP) = YVARBC(IX)%ACHGVAR(IP,JP)
          YVARBC(IX)%ACVARIN(IP,JP) = SUM(ZEIGNVEC(IP,1:INPARAM) * &
           & SQRT(1.0_JPRB/ZEIGNVAL(1:INPARAM))*ZEIGNVEC(JP,1:INPARAM))  
          YVARBC(IX)%ACVARIN(JP,IP) = YVARBC(IX)%ACVARIN(IP,JP)
        ENDDO
      ENDDO

    ENDIF

  ENDIF

ENDDO

! Print the table
! ---------------
CALL PRINT_TABLE(0)
CALL PRINT_TABLE(1)
CALL PRINT_TABLE(6)

CALL GSTATS(1979,1)

IF (LHOOK) CALL DR_HOOK('VarBCsetup:setup_min',1,ZHOOK_HANDLE)

END SUBROUTINE SETUP_MIN   
!-----------------------------------------------------------------------------

SUBROUTINE DATA_STATS

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (data_stats)'

INTEGER(KIND=JPIM) :: IRET, INFO(1), ILEN, IX, JOBS, JLEV
REAL(KIND=JPRB)    :: ZINFO(0), ZHOOK_HANDLE, ZERR

INTEGER(KIND=JPIM) :: INDATA(JPMXNGROUP)
REAL(KIND=JPRB)    :: ZSFOESQ(JPMXNGROUP)
REAL(KIND=JPRB)    :: ZOBSERR(JPMXNGROUP)

REAL(KIND=JPRB), ALLOCATABLE :: ZSFOESQ_COMP(:,:)

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VarBCsetup:data_stats',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') MYNAME//': Get data counts and obs errors'

! Get data counts and typical obs error std dev
! ---------------------------------------------
CALL GETDB('VARBC_SETUP', 0, iret, info, 0, zinfo, 0, -1, -1, -1, -1, -1, -1)  

ILEN = IRET

IF (LREPRO4DVAR) ALLOCATE(ZSFOESQ_COMP(NOBGROUP,ILEN))

INDATA(:) = 0
ZSFOESQ(:) = 0.0_JPRB
DO JOBS = 1, ILEN
  DO JLEV = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1
    IX   = ROBODY(JLEV,MDB_VARBC_IX_AT_BODY)
    ZERR = ROBODY(JLEV,MDBFOE)
    IF (IX>0 .AND. ZERR/=RMDI) THEN
      INDATA(IX)  = INDATA(IX)  + 1
      ZSFOESQ(IX) = ZSFOESQ(IX) + ZERR**2
      IF (LREPRO4DVAR) ZSFOESQ_COMP(IX,INDATA(IX)) = ZERR**2
    ENDIF
  ENDDO
ENDDO
  
CALL PUTDB('VARBC_SETUP',0,iret,info,0,zinfo,0)

! Sum over all PE's

CALL GSTATS(309,0)
IF (.NOT. LREPRO4DVAR) THEN
  CALL MPL_ALLREDUCE(ZSFOESQ,'sum',LDREPROD=.TRUE.,CDSTRING='VARBC_SETUP:DATA_STATS')
ELSE
  CALL ORDER_INDEP_GLOBAL_SUM2(ZSFOESQ_COMP,ZSFOESQ,NOBGROUP,2,INDATA)
ENDIF

CALL MPL_ALLREDUCE(INDATA ,'sum',LDREPROD=.TRUE.,CDSTRING='VARBC_SETUP:DATA_STATS')
CALL GSTATS(309,1)

DO IX = 1, NOBGROUP
  ZOBSERR(IX) = 0.0_JPRB
  IF (INDATA(IX)>0) THEN
    ZOBSERR(IX) = SQRT(ZSFOESQ(IX)/INDATA(IX))
    IF (ZOBSERR(IX)==0) CALL ABOR1(MYNAME//': Active data with zero obs error')
  ENDIF
  YVARBC(IX)%NCOUNT = INDATA(IX)
  YVARBC(IX)%OBSERR = ZOBSERR(IX)
ENDDO

IF (LREPRO4DVAR) DEALLOCATE(ZSFOESQ_COMP)

IF (LHOOK) CALL DR_HOOK('VarBCsetup:data_stats',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE DATA_STATS   
!-----------------------------------------------------------------------------

SUBROUTINE SET_VARBCIX

!-----------------------------------------------------------------------
!   set_varbcix - Set VarBC group indices in ODB

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM)              :: JG, IG
INTEGER(KIND=JPIM), ALLOCATABLE :: IX(:)
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (set_varbcix)'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:set_varbcix',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') MYNAME//': Defining VarBC group indices'

ALLOCATE(IX(NOBGROUP), CKEYS(NOBGROUP)) 

! Set indices for each class
! --------------------------
IG = 0
DO JG = 1, NOBGROUP
  IF (YVARBC(JG)%OBSCLASS /= 'rad') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_RAD_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, NOBGROUP
  IF (YVARBC(JG)%OBSCLASS /= 'allsky') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_ALLSKY_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, NOBGROUP
  IF (YVARBC(JG)%OBSCLASS /= 'to3') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_TO3_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, NOBGROUP
  IF (YVARBC(JG)%OBSCLASS /= 'tcwv') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_TCWV_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, NOBGROUP
  IF (YVARBC(JG)%OBSCLASS /= 'airep') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_AIREP_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, NOBGROUP
  IF (YVARBC(JG)%OBSCLASS /= 'gbrad') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_GBRAD_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, NOBGROUP
  IF (YVARBC(JG)%OBSCLASS /= 'sfcobs') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_SFCOBS_VARBCIX (CKEYS, IX, IG)

DEALLOCATE(IX, CKEYS) 

IF (LHOOK) CALL DR_HOOK('VarBCsetup:set_varbcix',1,ZHOOK_HANDLE)

END SUBROUTINE SET_VARBCIX

!-----------------------------------------------------------------------------
SUBROUTINE GROUPDESCR (CDCLASS, CDKEY, CDESCR)

!-----------------------------------------------------------------------
! Returns group description for printing

! cdclass:    class that the group belongs to
! cdkey:      class-dependent key
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------
CHARACTER(LEN=*), INTENT(OUT) :: CDESCR
CHARACTER(LEN=*), INTENT(IN)  :: CDCLASS, CDKEY

CHARACTER(LEN=100) :: CLW  ! local workspace
INTEGER(KIND=JPIM) :: ILEN
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (groupdescr)'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:groupdesrc',0,ZHOOK_HANDLE)

CLW(:) = ' '
IF (CDCLASS=='rad') THEN
  CALL VARBC_RAD_GROUPDESCR (CDKEY, CLW)
ELSEIF (CDCLASS=='allsky') THEN
  CALL VARBC_ALLSKY_GROUPDESCR (CDKEY, CLW)
ELSEIF (CDCLASS=='to3') THEN
  CALL VARBC_TO3_GROUPDESCR (CDKEY, CLW)
ELSEIF (CDCLASS=='tcwv') THEN
  CALL VARBC_TCWV_GROUPDESCR (CDKEY, CLW)
ELSEIF (CDCLASS=='airep') THEN
  CALL VARBC_AIREP_GROUPDESCR (CDKEY, CLW)
ELSEIF (CDCLASS=='gbrad') THEN
  CALL VARBC_GBRAD_GROUPDESCR (CDKEY, CLW)
ELSEIF (CDCLASS=='sfcobs') THEN
  CALL VARBC_SFCOBS_GROUPDESCR (CDKEY, CLW)
ELSE
  IF (LEN(CDCLASS)+LEN(TRIM(CDKEY))>=LEN(CLW)) CALL ABOR1(MYNAME//': Increase LEN(clw)')  
  CLW = CDCLASS//' '//TRIM(CDKEY)
ENDIF

ILEN = LEN(TRIM(CLW))
IF (LEN(CDESCR)<ILEN) CALL ABOR1(MYNAME//': Increase LEN(cdescr)')
CDESCR(:) = ' '
CDESCR(1:ILEN) = TRIM(CLW)

IF (LHOOK) CALL DR_HOOK('VarBCsetup:groupdesrc',1,ZHOOK_HANDLE)

END SUBROUTINE GROUPDESCR
!-----------------------------------------------------------------------

SUBROUTINE DUMP_TABLE(CDFILENAME)
!-----------------------------------------------------------------------
!   dump_table - Write file with variational bias parameter information

!   Purpose.
!   --------
!   Cycling of variational bias parameter information

!   Optional: cdfilename  - Name of VarBC file where to write

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!   Guidard     2010/02/03 - Add optional intent
!-----------------------------------------------------------------------

CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILENAME
INTEGER(KIND=JPIM) :: IOPROC, IOS, JG, INPARAM
INTEGER(KIND=JPIM) :: IULTMP
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
CHARACTER(LEN=100) :: CLABEL
CHARACTER(LEN=80) :: CLFNAME

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (dump_table)'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:dump_table',0,ZHOOK_HANDLE)

IF (PRESENT(CDFILENAME)) THEN
  CLFNAME=CDFILENAME
ELSE
  CLFNAME=CDFNAME
ENDIF

WRITE(NULOUT,'(/,a)') &
 & MYNAME//': Writing VarBC information to file '//TRIM(CLFNAME)  
WRITE(NULOUT,'(/,a,a4,a,i8,a,i6)') &
 & MYNAME//': expid = ', CNMEXP(1:4), &
 &          ' date = ', NANDAT, &
 &          ' time = ', NANTIM
 
!  Write the table to file
!  -----------------------
IOPROC = 1
IF (MYPROC==IOPROC) THEN

  IULTMP = RESERVE_LUN()
  OPEN(IULTMP,FILE=TRIM(CLFNAME),FORM='formatted',STATUS='replace',IOSTAT=IOS)
  IF (IOS/=0) CALL ABOR1(MYNAME//': Cannot open file '//TRIM(CLFNAME))

! Header information
! ------------------
  WRITE(IULTMP,'(a,i3.3)') 'VARBC_cycle.version', JPVERSION
  WRITE(IULTMP,'(a,2(i10))') CNMEXP(1:4), NANDAT, NANTIM
  WRITE(IULTMP,'(2(i10))') NOBGROUP, NOBPARAM

! Record for each bias group
! --------------------------
  INPARAM = 0
  DO JG = 1, NOBGROUP
    CALL GROUPDESCR ( YVARBC(JG)%OBSCLASS, YVARBC(JG)%GROUPKEY, CLABEL )
    WRITE(IULTMP,'(a,i0)')              'ix='    , JG 
    WRITE(IULTMP,'(a,a)')               'class=' , TRIM(YVARBC(JG)%OBSCLASS) 
    WRITE(IULTMP,'(a,a)')               'key='   , TRIM(YVARBC(JG)%GROUPKEY)   
    WRITE(IULTMP,'(a,a)')               'label=' , TRIM(CLABEL)
    WRITE(IULTMP,'(a,i0)')              'ndata=' , YVARBC(JG)%NCOUNT 
    WRITE(IULTMP,'(a,i0)')              'npred=' , YVARBC(JG)%NPARAM
    WRITE(IULTMP,'(a,999(i0,x))')       'predcs=', YVARBC(JG)%NPREDCS
    WRITE(IULTMP,'(a,999(es10.3e2,x))') 'param0=', YVARBC(JG)%APARAM0
    WRITE(IULTMP,'(a,999(es10.3e2,x))') 'params=', YVARBC(JG)%APARAMS
    WRITE(IULTMP,'(a,999(i0,x))')       'hstgrm=', YVARBC(JG)%NHSTFGDEP
    INPARAM = INPARAM + YVARBC(JG)%NPARAM
  ENDDO

  IF (NOBPARAM /= INPARAM) CALL ABOR1(MYNAME//': Inconsistent parameter count.')

! Predictor statistics
! --------------------
  WRITE(IULTMP,'(a,i0)')              'numpreds=', SIZE(MPREDXCNT,1)
  DO JG = 1, NOBGROUP
    WRITE(IULTMP,'(a,i0)')              'ix='      , JG 
    WRITE(IULTMP,'(a,999(i0,x))')       'predxcnt=', MPREDXCNT(:,:,JG)
    WRITE(IULTMP,'(a,999(es10.3e2,x))') 'predmean=', APREDMEAN(:,JG)
    WRITE(IULTMP,'(a,999(es10.3e2,x))') 'predxcov=', APREDXCOV(:,:,JG)
  ENDDO
  
  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)

ENDIF

WRITE(NULOUT,'(a,i6,a,i6,a)') &
 & MYNAME//': Wrote ', NOBGROUP, ' groups with ', NOBPARAM, ' parameters'  
WRITE(NULOUT,'(a)') &
 & MYNAME//': Wrote predictor statistics'  

IF (LHOOK) CALL DR_HOOK('VarBCsetup:dump_table',1,ZHOOK_HANDLE)

END SUBROUTINE DUMP_TABLE
!-----------------------------------------------------------------------------

SUBROUTINE LOAD_TABLE (CDFILENAME,KDATEINFO)
!-----------------------------------------------------------------------
!   LOAD_TABLE - Read VarBC table from file

!   Purpose.
!   --------
!   Cycling of variational bias parameter information 

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Optional:  cdfilename  - Namel of VarBC file to be read
!   Optional:  kdateinfo   - Date and Time from VarBC file

!   Modifications.
!   --------------
!   Original    2008/03/01
!   Guidard     2010/02/03  - Add optional intent
!   Hague       2014/11/26  - Only read VARBC.cycle file with task 1 - and broadcast
!   Guidard     2015/10/08  - Add optional arg kdateinfo
!-----------------------------------------------------------------------

CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILENAME
INTEGER(KIND=JPIM), OPTIONAL, INTENT(OUT) :: KDATEINFO(2)
INTEGER(KIND=JPIM)  :: IOS, IG, JG, INPARAM, IDATE, ITIME, IVERSION
INTEGER(KIND=JPIM) :: IPRED, INCHECK, ICDTYPE
INTEGER(KIND=JPIM) :: IULTMP
INTEGER(KIND=JPIM) :: IS1, IS2, IS3
INTEGER(KIND=JPIM) :: MYTAG
CHARACTER(LEN=4)    :: CLEXPID
CHARACTER(LEN=80)   :: CLHEADER
CHARACTER(LEN=80)   :: CLFNAME
CHARACTER(LEN=20000):: CLINE
LOGICAL             :: LLEXIST
REAL(KIND=JPRB)     :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (load_table)'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:load_table',0,ZHOOK_HANDLE)

IF (PRESENT(CDFILENAME)) THEN
  CLFNAME=CDFILENAME
ELSE
  CLFNAME=CDFNAME
ENDIF

IF (.NOT.ALLOCATED(YVARBC)) ALLOCATE(YVARBC(JPMXNGROUP))

WRITE(NULOUT,'(/,a)') MYNAME//': Reading bias information from file '//TRIM(CLFNAME)  

IF(MYPROC.EQ.1) THEN
  INQUIRE(FILE=TRIM(CLFNAME),EXIST=LLEXIST)
ENDIF

MYTAG=34500
CALL MPL_BROADCAST(LLEXIST,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")

IF (.NOT. LLEXIST) THEN

  WRITE(NULOUT,'(a)') MYNAME//': No such file '//TRIM(CLFNAME)
  NOBGROUP = 0
  NOBPARAM = 0

ELSE !  

  IULTMP = RESERVE_LUN()

  IF(MYPROC.EQ.1) THEN 
    OPEN(IULTMP,FILE=TRIM(CLFNAME),FORM='formatted',STATUS='old',IOSTAT=IOS)

    IF (IOS/=0) CALL ABOR1(MYNAME//': Cannot open file '//TRIM(CLFNAME))

! Read header information
! -----------------------
    READ(IULTMP,'(a)') CLHEADER
    IF(CLHEADER(1:11) == 'VARBC_cycle') THEN
      READ(CLHEADER,'(19x,i3)') IVERSION
      READ(IULTMP,*) CLEXPID, IDATE, ITIME
    ELSE
      IVERSION = 0
      READ(CLHEADER,*) CLEXPID, IDATE, ITIME
    ENDIF
    IF (PRESENT(KDATEINFO)) KDATEINFO(1:2) = (/ IDATE, ITIME /)
    WRITE(NULOUT,'(a,a4,a,i8,a,i6,a,i3)') & 
   & MYNAME//': expid = ', CLEXPID(1:4), &
   &          ' date = ', IDATE, &
   &          ' time = ', ITIME,&
   &          ' file version ',IVERSION
    IF (IVERSION /= JPVERSION) &
   &  WRITE(NULOUT,'(a,i3)') MYNAME//': Current VarBC version is ', JPVERSION 
 
    READ(IULTMP,*) NOBGROUP, NOBPARAM
    IF (NOBGROUP>JPMXNGROUP) CALL ABOR1(MYNAME//': Increase jpmxngroup')
  ENDIF 
  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(IVERSION,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(NOBGROUP,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(NOBPARAM,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")

! Read parameter information for each data group
! ----------------------------------------------
  INCHECK = 0
  DO JG = 1, NOBGROUP
    IF (IVERSION == JPVERSION .OR. IVERSION >= 4) THEN
  
      IF(MYPROC.EQ.1) THEN
        READ(IULTMP,'(a)') CLINE
        READ(CLINE(4:),*) IG
  
        IF (JG /= IG) CALL ABOR1(MYNAME//': Inconsistent group index.')

        READ(IULTMP,'(a)') CLINE
        YVARBC(JG)%OBSCLASS = CLINE(7:)

        READ(IULTMP,'(a)') CLINE
        YVARBC(JG)%GROUPKEY = CLINE(5:)

!LLL Extend group key for old format NEXRAD observations (ground-based radar composites),
        IF (YVARBC(JG)%GROUPKEY == '       125') THEN
         YVARBC(JG)%GROUPKEY = '       125 STAGE IV'
          WRITE(NULOUT,'(2a)') 'NEXRAD group key extended to ',YVARBC(JG)%GROUPKEY
        ENDIF
!LLL

        READ(IULTMP,'(a)') CLINE               ! skip label

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(7:),*) YVARBC(JG)%NCOUNT

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(7:),*) YVARBC(JG)%NPARAM

        INPARAM = YVARBC(JG)%NPARAM
        ALLOCATE(YVARBC(JG)%NPREDCS(INPARAM), YVARBC(JG)%APARAM0(INPARAM), &
               & YVARBC(JG)%APARAMS(INPARAM), YVARBC(JG)%NHSTFGDEP(NHSTBINS))

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(8:),*) YVARBC(JG)%NPREDCS

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(8:),*) YVARBC(JG)%APARAM0
        WHERE (ABS(YVARBC(JG)%APARAM0/RMDI - 1.0)<0.01) YVARBC(JG)%APARAM0 = RMDI
      
        READ(IULTMP,'(a)') CLINE
        READ(CLINE(8:),*) YVARBC(JG)%APARAMS
        WHERE (ABS(YVARBC(JG)%APARAMS/RMDI - 1.0)<0.01) YVARBC(JG)%APARAMS = RMDI
      
        READ(IULTMP,'(a)') CLINE
        READ(CLINE(8:),*) YVARBC(JG)%NHSTFGDEP
      ENDIF
      
    ELSE ! older versions
      OPEN(IULTMP,FILE=TRIM(CLFNAME),FORM='formatted',STATUS='old',IOSTAT=IOS)

      IF (IOS/=0) CALL ABOR1(MYNAME//': Cannot open file '//TRIM(CLFNAME))

! Read header information
! -----------------------
      READ(IULTMP,'(a)') CLHEADER
      IF(CLHEADER(1:11) == 'VARBC_cycle') THEN
        READ(CLHEADER,'(19x,i3)') IVERSION
        READ(IULTMP,*) CLEXPID, IDATE, ITIME
      ELSE
        IVERSION = 0
        READ(CLHEADER,*) CLEXPID, IDATE, ITIME
      ENDIF
      WRITE(NULOUT,'(a,a4,a,i8,a,i6,a,i3)') & 
     & MYNAME//': expid = ', CLEXPID(1:4), &
     &          ' date = ', IDATE, &
     &          ' time = ', ITIME,&
     &          ' file version ',IVERSION
      IF (IVERSION /= JPVERSION) &
     &  WRITE(NULOUT,'(a,i3)') MYNAME//': Current VarBC version is ', JPVERSION 
 
      READ(IULTMP,*) NOBGROUP, NOBPARAM
      IF (NOBGROUP>JPMXNGROUP) CALL ABOR1(MYNAME//': Increase jpmxngroup')

      CALL READ_OLDTABLES (IULTMP, IVERSION, JG, INPARAM)
    ENDIF
    INCHECK = INCHECK + INPARAM
  ENDDO

  IF (IVERSION == JPVERSION .OR. IVERSION >= 4) THEN

    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YVARBC(1:NOBGROUP)%OBSCLASS,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YVARBC(1:NOBGROUP)%GROUPKEY,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YVARBC(1:NOBGROUP)%NCOUNT,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YVARBC(1:NOBGROUP)%NPARAM,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
    DO JG=1,NOBGROUP
      INPARAM = YVARBC(JG)%NPARAM
      IF(MYPROC.NE.1) THEN
        INCHECK=INCHECK+INPARAM
        ALLOCATE(YVARBC(JG)%NPREDCS(INPARAM), YVARBC(JG)%APARAM0(INPARAM), &
               & YVARBC(JG)%APARAMS(INPARAM), YVARBC(JG)%NHSTFGDEP(NHSTBINS))
      ENDIF
      MYTAG=MYTAG+1
      CALL MPL_BROADCAST(YVARBC(JG)%NPREDCS,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
      MYTAG=MYTAG+1
      CALL MPL_BROADCAST(YVARBC(JG)%APARAM0,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
      MYTAG=MYTAG+1
      CALL MPL_BROADCAST(YVARBC(JG)%APARAMS,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
      MYTAG=MYTAG+1
      CALL MPL_BROADCAST(YVARBC(JG)%NHSTFGDEP,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
   ENDDO
    

  ENDIF
  WRITE(NULOUT,'(a,i6,a,i6,a)') &
     & MYNAME//': Read ', NOBGROUP, ' groups with ', NOBPARAM, ' parameters'  

  IF (NOBPARAM /= INCHECK) CALL ABOR1(MYNAME//': Inconsistent parameter count.')

! Read predictor statistics
! -------------------------

  IF (IVERSION==JPVERSION .OR. IVERSION>=4) THEN
    IF(MYPROC.EQ.1) THEN
      READ(IULTMP,FMT='(a)') CLINE
      READ(CLINE(10:),*) IPRED
      IF (IPRED-1>JPMXNPRED) CALL ABOR1(MYNAME//': Increase JPMXNPRED.') 
    ENDIF

    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(IPRED,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")

    IF (IVERSION==4) THEN
      IF(MYPROC.EQ.1) THEN      

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(10:),*) MPREDXCNT(0:IPRED-1,0:IPRED-1,1)
      
        READ(IULTMP,'(a)') CLINE
        READ(CLINE(10:),*) APREDMEAN(0:IPRED-1,1)
      
        READ(IULTMP,'(a)') CLINE
        READ(CLINE(10:),*) APREDXCOV(0:IPRED-1,0:IPRED-1,1)

        ! In old versions, predictor stats are global. As first approximation, copy this to all groups
        DO JG = 2, NOBGROUP
          MPREDXCNT(0:IPRED-1,0:IPRED-1,JG) = MPREDXCNT(0:IPRED-1,0:IPRED-1,1)
          APREDMEAN(0:IPRED-1,JG)           = APREDMEAN(0:IPRED-1,1)
          APREDXCOV(0:IPRED-1,0:IPRED-1,JG) = APREDXCOV(0:IPRED-1,0:IPRED-1,1)
        ENDDO
      ENDIF

    ELSE
 
      IF (.NOT.PRESENT(CDFILENAME)) THEN
        IF (.NOT.ALLOCATED(MPREDXCNT)) ALLOCATE(MPREDXCNT(0:JPMXNPRED,0:JPMXNPRED,1:JPMXNGROUP))
        IF (.NOT.ALLOCATED(APREDMEAN)) ALLOCATE(APREDMEAN(0:JPMXNPRED,1:JPMXNGROUP))
        IF (.NOT.ALLOCATED(APREDXCOV)) ALLOCATE(APREDXCOV(0:JPMXNPRED,0:JPMXNPRED,1:JPMXNGROUP))
      ENDIF

      IS1=SIZE(MPREDXCNT,DIM=1)
      IS2=SIZE(MPREDXCNT,DIM=2)
      IS3=SIZE(MPREDXCNT,DIM=3)

      IF(MYPROC.EQ.1) THEN
        DO JG = 1, NOBGROUP
      
          READ(IULTMP,'(a)') CLINE
          READ(CLINE(4:),*) IG
  
          IF (JG /= IG) CALL ABOR1(MYNAME//': Inconsistent group index in predictor stats')
  
          READ(IULTMP,'(a)') CLINE
          READ(CLINE(10:),*) MPREDXCNT(0:IPRED-1,0:IPRED-1,JG)
      
          READ(IULTMP,'(a)') CLINE
          READ(CLINE(10:),*) APREDMEAN(0:IPRED-1,JG)
        
          READ(IULTMP,'(a)') CLINE
          READ(CLINE(10:),*) APREDXCOV(0:IPRED-1,0:IPRED-1,JG)

        ENDDO
      ENDIF

      CLOSE(IULTMP)

      CALL FREE_LUN(IULTMP)

    ENDIF

    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(MPREDXCNT(0:IS1-1,0:IS2-1,1:IS3),KTAG=MYTAG,CDSTRING='VARBC_SETUP:LOAD_TABLE')
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(APREDMEAN(0:IS1-1,1:IS3),        KTAG=MYTAG,CDSTRING='VARBC_SETUP:LOAD_TABLE')
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(APREDXCOV(0:IS1-1,0:IS2-1,1:IS3),KTAG=MYTAG,CDSTRING='VARBC_SETUP:LOAD_TABLE')

  ELSE ! older versions
    IF (IVERSION==0) THEN
      IPRED = 10
    ELSEIF (IVERSION==1) THEN
      IPRED=11
    ELSEIF (IVERSION==2 .OR. IVERSION==3) THEN  
      READ(IULTMP,*) IPRED
    ENDIF
     
    READ(IULTMP,*) MPREDXCNT(0:IPRED,0:IPRED,1), APREDMEAN(0:IPRED,1), APREDXCOV(0:IPRED,0:IPRED,1)
    ! In old versions, predictor stats are global. As first approximation, copy this to all groups
    DO JG = 2, NOBGROUP
      MPREDXCNT(0:IPRED-1,0:IPRED-1,JG) = MPREDXCNT(0:IPRED-1,0:IPRED-1,1)
      APREDMEAN(0:IPRED-1,JG)           = APREDMEAN(0:IPRED-1,1)
      APREDXCOV(0:IPRED-1,0:IPRED-1,JG) = APREDXCOV(0:IPRED-1,0:IPRED-1,1)
    ENDDO

    CLOSE(IULTMP)

    CALL FREE_LUN(IULTMP)

  ENDIF

  WRITE(NULOUT,'(a)') &
     & MYNAME//': Read predictor statistics'  


ENDIF

IF (LHOOK) CALL DR_HOOK('VarBCsetup:load_table',1,ZHOOK_HANDLE)

END SUBROUTINE LOAD_TABLE
!-----------------------------------------------------------------------------

SUBROUTINE READ_OLDTABLES (KUNIT, KVERSION, KG, KNPARAM)

! Deal with older versions of the VARBC.cycle file
! (radiance data only prior to version 3)
! ------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN)    :: KUNIT
INTEGER(KIND=JPIM), INTENT(IN)    :: KVERSION, KG 
INTEGER(KIND=JPIM), INTENT(OUT)   :: KNPARAM

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (read_oldtables)'

INTEGER(KIND=JPIM)           :: IINFO(1:6), IG, ICDTYPE
REAL(KIND=JPRB), ALLOCATABLE :: ZDUMMY(:)
REAL(KIND=JPRB)              :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:read_oldtables',0,ZHOOK_HANDLE)

IF (KVERSION == 0) THEN

  READ(KUNIT,*) IINFO(1:5)
  YVARBC(KG)%OBSCLASS = 'rad'   ! radiance data only
  YVARBC(KG)%NPARAM   = IINFO(4)         
  YVARBC(KG)%NCOUNT   = IINFO(5)  
  WRITE(YVARBC(KG)%GROUPKEY,'(3(i0,x))') IINFO(1:3)

ELSEIF (KVERSION <= 2) THEN

  READ(KUNIT,*) IINFO(1:6)
  YVARBC(KG)%OBSCLASS = 'rad'   ! radiance data only
  YVARBC(KG)%NPARAM   = IINFO(5)         
  YVARBC(KG)%NCOUNT   = IINFO(6)
  
  IF (IINFO(3)==210) THEN
    WRITE(YVARBC(KG)%GROUPKEY,'(3(i0,x))') IINFO(1:2),IINFO(4)
  ELSE
    YVARBC(KG)%OBSCLASS = 'none'     ! to be removed
  ENDIF

ELSEIF (KVERSION == 3) THEN

  READ(KUNIT,'(i6,x,i2,x,i7,x,i3,4x,a80)') IG,       &
               & YVARBC(KG)%NPARAM,  &
               & YVARBC(KG)%NCOUNT,  & 
               & ICDTYPE,           & 
               & YVARBC(KG)%GROUPKEY
  IF (KG /= IG) CALL ABOR1(MYNAME//': Inconsistent group index.')
  IF     (ICDTYPE==210) THEN
    YVARBC(KG)%OBSCLASS = 'rad'      ! radiance data
  ELSEIF (ICDTYPE==215) THEN       
    YVARBC(KG)%OBSCLASS = 'allsky'   ! allsky radiance data
  ELSEIF (ICDTYPE==206) THEN       
    YVARBC(KG)%OBSCLASS = 'to3'      ! ozone data
  ELSE
    YVARBC(KG)%OBSCLASS = 'none'     ! to be removed
  ENDIF

ELSE

  CALL ABOR1(MYNAME//': Cannot read this version.')

ENDIF

KNPARAM = YVARBC(KG)%NPARAM
ALLOCATE(YVARBC(KG)%NPREDCS(KNPARAM))
ALLOCATE(YVARBC(KG)%APARAMS(KNPARAM))
ALLOCATE(YVARBC(KG)%APARAM0(KNPARAM))
ALLOCATE(YVARBC(KG)%NHSTFGDEP(NHSTBINS))

IF (KVERSION <= 2) THEN

  ALLOCATE(ZDUMMY(KNPARAM))
  READ(KUNIT,*) YVARBC(KG)%NPREDCS, YVARBC(KG)%APARAMS, YVARBC(KG)%APARAM0, ZDUMMY 
  YVARBC(KG)%NHSTFGDEP = 0  ! No histograms
  DEALLOCATE(ZDUMMY)

ELSEIF (KVERSION == 3) THEN

  READ(KUNIT,*) YVARBC(KG)%NPREDCS
  READ(KUNIT,*) YVARBC(KG)%APARAM0
  READ(KUNIT,*) YVARBC(KG)%APARAMS
  READ(KUNIT,*) YVARBC(KG)%NHSTFGDEP

ENDIF  

IF (LHOOK) CALL DR_HOOK('VarBCsetup:read_oldtables',1,ZHOOK_HANDLE)

END SUBROUTINE READ_OLDTABLES
!-----------------------------------------------------------------------------

SUBROUTINE PRINT_TABLE (KTABLE, LDVERBOSE)
!-----------------------------------------------------------------------
!   print_table - Print variational bias parameter information

!   Purpose.
!   --------
!   Print variational bias parameter information

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!   30-Jun-2011 Reduce verbosity due to huge numbers of AIREP groups 
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM),INTENT(IN) :: KTABLE 
LOGICAL,INTENT(IN),OPTIONAL   :: LDVERBOSE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (print_table)'
INTEGER(KIND=JPIM) :: JG, JP, IP

CHARACTER(LEN=10)  :: CLPRED(0:JPMXNPRED)
CHARACTER(LEN=22)  :: CLDESC

CHARACTER(LEN=100) :: CLDESC_LONG
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
LOGICAL            :: LLVERBOSE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:print_table',0,ZHOOK_HANDLE)

IF (PRESENT(LDVERBOSE)) THEN
  LLVERBOSE = LDVERBOSE
ELSE
  LLVERBOSE = .FALSE.
ENDIF

DO IP = 0, JPMXNPRED
   
  IF (IP<10) THEN
    WRITE(CLPRED(IP),'(a1,i1,8x)') 'p', IP
  ELSE
    WRITE(CLPRED(IP),'(a1,i2,7x)') 'p', IP
  ENDIF
ENDDO

WRITE(NULOUT,'(a16,I3,X,a1)') '(begin varbc table',KTABLE,')'

SELECT CASE (KTABLE)

CASE (0) ! group definitions

  WRITE(NULOUT,'(/,a)') 'VarBC indices and group descriptions:'  
  DO JG = 1, NOBGROUP
    CLDESC_LONG(:) = ' '
    IF (YVARBC(JG)%OBSCLASS=='rad') &
        & CALL VARBC_RAD_GROUPDESCR (YVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YVARBC(JG)%OBSCLASS=='allsky') &
        & CALL VARBC_ALLSKY_GROUPDESCR (YVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YVARBC(JG)%OBSCLASS=='to3') &
        & CALL VARBC_TO3_GROUPDESCR (YVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YVARBC(JG)%OBSCLASS=='tcwv') &
        & CALL VARBC_TCWV_GROUPDESCR (YVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YVARBC(JG)%OBSCLASS=='airep') &
        & CALL VARBC_AIREP_GROUPDESCR (YVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YVARBC(JG)%OBSCLASS=='gbrad') &
        & CALL VARBC_GBRAD_GROUPDESCR (YVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YVARBC(JG)%OBSCLASS=='sfcobs') &
        & CALL VARBC_SFCOBS_GROUPDESCR (YVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
      & WRITE(NULOUT,'(a,i6,a,4x,a)') 'varbcix=', JG, ':', CLDESC_LONG
  ENDDO

CASE (1) ! parameter values

  WRITE(NULOUT,'(/,a,31x,a)') 'Bias groups:','Bias parameters:'  
  WRITE(NULOUT,'(a,12x,99a10)') ' varbcix class (groupkey) count', CLPRED
  DO JG = 1, NOBGROUP
    CLPRED(0:JPMXNPRED) = '   --       '
    DO JP = 1, YVARBC(JG)%NPARAM
      IP = YVARBC(JG)%NPREDCS(JP)
      IF (YVARBC(JG)%APARAMS(JP)==RMDI) THEN
              CLPRED(IP) = '  RMDI    '
      ELSE
        WRITE(CLPRED(IP),'(g10.2e2)') YVARBC(JG)%APARAMS(JP)
      ENDIF
    ENDDO
      CLDESC = '('//YVARBC(JG)%GROUPKEY(1:20)//')'
      IF (LEN_TRIM(YVARBC(JG)%GROUPKEY)>20) CLDESC(21:21)='>'
    IF (YVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
     & WRITE(NULOUT,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                 & JG, YVARBC(JG)%OBSCLASS, CLDESC, YVARBC(JG)%NCOUNT, CLPRED     
  ENDDO

CASE (2) ! active data, background errors

  WRITE(NULOUT,'(/,a,31x,a)') 'Bias groups:','Background errors:'  
  WRITE(NULOUT,'(a,12x,99a10)') ' varbcix class (groupkey) count', CLPRED
  DO JG = 1, NOBGROUP
    IF (YVARBC(JG)%NCOUNT>0) THEN
      CLPRED(0:JPMXNPRED) = '   --     '
      DO JP = 1, YVARBC(JG)%NPARAM
        IP = YVARBC(JG)%NPREDCS(JP)
        IF (YVARBC(JG)%BKGERR(JP)>=0) THEN
          WRITE(CLPRED(IP),'(g10.2e1)') YVARBC(JG)%BKGERR(JP)
        ELSE
          CLPRED(IP) = '  Inf     '
        ENDIF
      ENDDO
      CLDESC = '('//YVARBC(JG)%GROUPKEY(1:20)//')'
      IF (LEN_TRIM(YVARBC(JG)%GROUPKEY)>20) CLDESC(21:21)='>'
      IF (YVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
       & WRITE(NULOUT,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                   & JG, YVARBC(JG)%OBSCLASS, CLDESC, YVARBC(JG)%NCOUNT, CLPRED     
    ENDIF
  ENDDO

CASE (3) ! gradients

  WRITE(NULOUT,'(/,a,31x,a)') 'Bias groups:','Gradients:'  
  WRITE(NULOUT,'(a,12x,99a10)') ' varbcix class (groupkey) count', CLPRED
  DO JG = 1, NOBGROUP
    IF (YVARBC(JG)%NCOUNT>0) THEN
      CLPRED(0:JPMXNPRED) = '   --     '
      DO JP = 1, YVARBC(JG)%NPARAM
        IP = YVARBC(JG)%NPREDCS(JP)
        WRITE(CLPRED(IP),'(g10.2e2)') YVARBC(JG)%AGRAD(JP)
      ENDDO
      CLDESC = '('//YVARBC(JG)%GROUPKEY(1:20)//')'
      IF (LEN_TRIM(YVARBC(JG)%GROUPKEY)>20) CLDESC(21:21)='>'
      IF (YVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
        & WRITE(NULOUT,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                   & JG, YVARBC(JG)%OBSCLASS, CLDESC, YVARBC(JG)%NCOUNT, CLPRED     
    ENDIF
  ENDDO

CASE (4) ! gradient reductions

  WRITE(NULOUT,'(/,a,31x,a)') 'Bias groups:','Gradient reductions:'  
  WRITE(NULOUT,'(a,12x,99a10)') ' varbcix class (groupkey) count', CLPRED
  DO JG = 1, NOBGROUP
    IF (YVARBC(JG)%NCOUNT>0) THEN
      CLPRED(0:JPMXNPRED) = '   --     '
      DO JP = 1, YVARBC(JG)%NPARAM
        IP = YVARBC(JG)%NPREDCS(JP)
        IF (YVARBC(JG)%AGRAD0(JP)/=0.0_JPRB) THEN
          WRITE(CLPRED(IP),'(g10.2e2)') ABS(YVARBC(JG)%AGRAD(JP)/YVARBC(JG)%AGRAD0(JP))
        ELSE
          WRITE(CLPRED(IP),'(g10.2e2)') 0.0_JPRB
        ENDIF
      ENDDO
      CLDESC = '('//YVARBC(JG)%GROUPKEY(1:20)//')'
      IF (LEN_TRIM(YVARBC(JG)%GROUPKEY)>20) CLDESC(21:21)='>'
      IF (YVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
        & WRITE(NULOUT,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                   & JG, YVARBC(JG)%OBSCLASS, CLDESC, YVARBC(JG)%NCOUNT, CLPRED     
    ENDIF
  ENDDO

CASE (5) ! configuration options (traj)

  WRITE(NULOUT,'(/,a)') 'Bias group options (traj):'  
  DO JG = 1, NOBGROUP
    IF (YVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
     & WRITE(NULOUT,'(2(a,i0),2(a,es6.1e1),(a,i0),(a,l1))') &
                 & 'varbcix=', JG, &
                 & ' ndata=', YVARBC(JG)%NCOUNT, &
                 & ' obserr=', YVARBC(JG)%OBSERR, &
                 & ' dfgdep=', YVARBC(JG)%DFGDEP, &
                 & ' ncstart=', YVARBC(JG)%NCSTART, &
                 & ' lmode=',   YVARBC(JG)%LLMODE

  ENDDO

CASE (6) ! configuration options (min)

  WRITE(NULOUT,'(/,a)') 'Bias group options (min):'  
  DO JG = 1, NOBGROUP
    IF (YVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
     & WRITE(NULOUT,'(2(a,i0),a,es6.1e1,a,i0,5(a,l1),a,99(l1,x))') &
                 & 'varbcix=', JG, &
                 & ' ndata=', YVARBC(JG)%NCOUNT, &
                 & ' obserr=', YVARBC(JG)%OBSERR, &
                 & ' nparam=', YVARBC(JG)%NPARAM, &
                 & ' lbkgcon=', YVARBC(JG)%LLBKGCON, &
                 & ' lmode=',   YVARBC(JG)%LLMODE, &
                 & ' lincr=',   YVARBC(JG)%LLINCR, &
                 & ' lmaskrs=', YVARBC(JG)%LLMASKRS, &
                 & ' lmaskcld=', YVARBC(JG)%LLMASKCLD, &
                 & ' lconst=', YVARBC(JG)%LLCONST(:)
  ENDDO

END SELECT

IF (.NOT. LLVERBOSE) WRITE(NULOUT,*) 'For AIREP see the VARBC.cycle file'

WRITE(NULOUT,'(a16,I3,X,a1)') '(end varbc table',KTABLE,')'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:print_table',1,ZHOOK_HANDLE)

END SUBROUTINE PRINT_TABLE
!-----------------------------------------------------------------------------

SUBROUTINE COMPILE_STATISTICS

! Finalise histograms of background departures collected in HOP

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (compile_statistics)'

INTEGER(KIND=JPIM) :: I, J, II, IWORK(NOBGROUP*NHSTBINS)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:compile_statistics',0,ZHOOK_HANDLE)

! Compile histograms of background departures collected in hop->taskob
! --------------------------------------------------------------------
IF (LSCREEN) THEN
  II = 0
  DO I = 1, NOBGROUP
    DO J = 1, NHSTBINS
      II = II + 1
      IWORK(II)= YVARBC(I)%NHSTFGDEP(J)
    ENDDO
  ENDDO
  CALL GSTATS(309,0)
  CALL MPL_ALLREDUCE(IWORK,'sum',LDREPROD=.FALSE.,CDSTRING='VARBC_SETUP:COMPILE_STATISTICS')
  CALL GSTATS(309,1)
  II = 0
  DO I = 1, NOBGROUP
    DO J = 1, NHSTBINS
      II = II + 1
      YVARBC(I)%NHSTFGDEP(J) = IWORK(II)
    ENDDO
  ENDDO
ENDIF

! Compile predictor statistics collected in varbc_pred
! ----------------------------------------------------
CALL VARBC_PRED_STATS

IF (LHOOK) CALL DR_HOOK('VarBCsetup:compile_statistics',1,ZHOOK_HANDLE)

END SUBROUTINE COMPILE_STATISTICS
!-----------------------------------------------------------------------------

SUBROUTINE MODE_HISTOGRAM

! Recompute histograms of background departures based on sample after
! screening. This is done for mode-based bias correction only.

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (mode_histogram)'

INTEGER(KIND=JPIM) :: JBIN, JSET, JBGRP, ITHRMAX
REAL(KIND=JPRB)    :: ZBIAS, ZFGDEP, ZOMF
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VarBCsetup:mode_histogram',0,ZHOOK_HANDLE)

ITHRMAX=OML_MAX_THREADS()
ALLOCATE(NHSTFGDEP_COMP(NOBGROUP,NHSTBINS,ITHRMAX))

!$OMP PARALLEL DO 
DO JSET=1,ITHRMAX
  NHSTFGDEP_COMP(:,:,JSET)=0
ENDDO
!$OMP END PARALLEL DO

! This could be called in a parallelised loop over sets/timeslots 
! as for taskob/hop but to get something up and running quickly, 
! we ignore that.
CALL MODE_OBS

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1)&
!$OMP&PRIVATE(JSET,JBIN,JBGRP) 
DO JBIN=1,NHSTBINS
  DO JSET=1,ITHRMAX
    DO JBGRP=1,NOBGROUP
      YVARBC(JBGRP)%NHSTFGDEP(JBIN)= &
           & YVARBC(JBGRP)%NHSTFGDEP(JBIN)+NHSTFGDEP_COMP(JBGRP,JBIN,JSET)
    ENDDO
  ENDDO
ENDDO
!$OMP END PARALLEL DO

DEALLOCATE(NHSTFGDEP_COMP) 
  

IF (LHOOK) CALL DR_HOOK('VarBCsetup:mode_histogram',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE MODE_HISTOGRAM
!-----------------------------------------------------------------------------

SUBROUTINE MODE_OBS 

! Recompute histograms of background departures based on sample after
! screening.

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (mode_obs)'

INTEGER(KIND=JPIM) :: JLEV, IX, IB, ITID, ILEN, IRET, INFO(1), JOBS
REAL(KIND=JPRB)    :: ZBIAS, ZFGDEP, ZOMF, ZINFO(1)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('VarBCsetup:mode_obs',0,ZHOOK_HANDLE)

ITID = OML_MY_THREAD()

! AJGDB need to do parallelise this by kset / timeslot ???
CALL GETDB('VARBC_MODE_HIST', 0, iret, info, 0, zinfo, 0, -1, -1, -1, -1, -1, -1)  
ILEN = IRET

DO JOBS = 1, ILEN
  DO JLEV = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1

    IX     = ROBODY(JLEV,MDB_VARBC_IX_AT_BODY)
    ZBIAS  = ROBODY(JLEV,MDBTORB)
    ZFGDEP = ROBODY(JLEV,MDBOMF)
    IF (IX>0 .AND. ZBIAS/=RMDI .AND. ZFGDEP/=RMDI) THEN
      IF ( YVARBC(IX)%LLMODE ) THEN

        ZOMF = ZFGDEP + ZBIAS 

        IB = NINT( NHSTBINS * ( 0.5 + ZOMF / YVARBC(IX)%DFGDEP ) )
        IF ((IB>0).AND.(IB<=NHSTBINS)) NHSTFGDEP_COMP(IX,IB,ITID) = &
                                     & NHSTFGDEP_COMP(IX,IB,ITID) + 1

      ENDIF
    ENDIF
  ENDDO
ENDDO

CALL PUTDB('VARBC_MODE_HIST',0,iret,info,0,zinfo,0)

IF (LHOOK) CALL DR_HOOK('VarBCsetup:mode_obs',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE MODE_OBS
!-----------------------------------------------------------------------------

SUBROUTINE VARBC_COPY_TABLE(YDVARBC)
!-----------------------------------------------------------------------
!   varbc_copy_table - Copy variational bias parameter information

!   Purpose.
!   --------
!   Copy variational bias parameter information

!   WARNING !
!   Not all members of varbc_type are copied

!   Author.
!   -------
!   Vincent Guidard (Meteo-France)

!   Modifications.
!   --------------
!   Original    2010/02/03
!-----------------------------------------------------------------------

  TYPE(TYPE_VARBC), INTENT(OUT) :: YDVARBC(:)
  INTEGER(KIND=JPIM) :: ISIZEVARBC,II

  CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (varbc_copy_table)'
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('VarBCsetup:varbc_copy_table',0,ZHOOK_HANDLE)

  ISIZEVARBC=SIZE(YVARBC)
  IF (SIZE(YDVARBC) /= SIZE(YVARBC)) THEN
    CALL ABOR1('varbc_copy_table: incompatible size of structures')
  ENDIF

  YDVARBC(1:ISIZEVARBC)%NPARAM=YVARBC(1:ISIZEVARBC)%NPARAM
  YDVARBC(1:ISIZEVARBC)%NCOUNT=YVARBC(1:ISIZEVARBC)%NCOUNT
  YDVARBC(1:ISIZEVARBC)%OBSCLASS=YVARBC(1:ISIZEVARBC)%OBSCLASS
  YDVARBC(1:ISIZEVARBC)%GROUPKEY=YVARBC(1:ISIZEVARBC)%GROUPKEY
  YDVARBC(1:ISIZEVARBC)%DFGDEP=YVARBC(1:ISIZEVARBC)%DFGDEP

  DO II=1, ISIZEVARBC
    ALLOCATE(YDVARBC(II)%NPREDCS(SIZE(YVARBC(II)%NPREDCS)))
    YDVARBC(II)%NPREDCS(:)=YVARBC(II)%NPREDCS(:)
    ALLOCATE(YDVARBC(II)%APARAMS(SIZE(YVARBC(II)%APARAMS)))
    YDVARBC(II)%APARAMS(:)=YVARBC(II)%APARAMS(:)
    ALLOCATE(YDVARBC(II)%ZPARAMS(SIZE(YVARBC(II)%ZPARAMS)))
    YDVARBC(II)%ZPARAMS(:)=YVARBC(II)%ZPARAMS(:)
    ALLOCATE(YDVARBC(II)%APARAM0(SIZE(YVARBC(II)%APARAM0)))
    YDVARBC(II)%APARAM0(:)=YVARBC(II)%APARAM0(:)
    ALLOCATE(YDVARBC(II)%NHSTFGDEP(SIZE(YVARBC(II)%NHSTFGDEP)))
    YDVARBC(II)%NHSTFGDEP(:)=YVARBC(II)%NHSTFGDEP(:)
    YDVARBC(II)%QCPARMS(1:JPMXNQCPARMS)=YVARBC(II)%QCPARMS(1:JPMXNQCPARMS)
  ENDDO

IF (LHOOK) CALL DR_HOOK('VarBCsetup:varbc_copy_table',1,ZHOOK_HANDLE)

END SUBROUTINE VARBC_COPY_TABLE
!-----------------------------------------------------------------------------

END MODULE VARBC_SETUP
