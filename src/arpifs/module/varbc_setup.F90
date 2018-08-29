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
!   Alan Geer     27-Jul-2015 OOPSify
!   V. Guidard    06-Oct-2016 Adapt for program merge_varbc
!--------------------------------------------------------------------------------------
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE YOMDIMO , ONLY : NOBTOT
USE YOMCT0  , ONLY : LSCREEN, LIFSTRAJ, CNMEXP
USE YOMANA  , ONLY : NANDAT, NANTIM
USE YOMANCS , ONLY : RMDI, NMDI
USE YOMLUN  , ONLY : NULOUT, NULERR, NULNAM, RESERVE_LUN, FREE_LUN
USE YOMVAR  , ONLY : LREPRO4DVAR
USE YOMMP0  , ONLY : MYPROC
USE OML_MOD , ONLY : OML_MY_THREAD, OML_MAX_THREADS
USE YOMDB

USE VARBC_PRED, ONLY: JPMXNPARAM, JPMXNPRED, &
                    & NMIXBUF_LEN,  NMIXBUF_CNT, NAPREDBUF_LEN, NAPREDBUF_CNT, &
                    & MIXBUF, APREDBUF   ! AJGDB needs to be OOPSed eventually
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
USE VARBC_RSONDE, ONLY : LBC_RSONDE, LCOLDSTART_RSONDE, &
                    & VARBC_RSONDE_CONFIG,   VARBC_RSONDE_GROUPS,    &
                    & VARBC_RSONDE_PRED,     VARBC_RSONDE_VARBCIX,   &
                    & VARBC_RSONDE_MIN,      VARBC_RSONDE_GROUPDESCR
USE VARBC_SFCOBS, ONLY : LBC_SFCOBS, LCOLDSTART_SFCOBS, &
                    & VARBC_SFCOBS_CONFIG,   VARBC_SFCOBS_GROUPS,    &
                    & VARBC_SFCOBS_PRED,     VARBC_SFCOBS_VARBCIX,   &
                    & VARBC_SFCOBS_MIN,      VARBC_SFCOBS_GROUPDESCR

USE VARBC_TABLE, ONLY : JPMXNQCPARMS, TYPE_VARBC, &
  & CSTART_ZERO, CSTART_PRESCRIBED, CSTART_MODE

USE MPL_MODULE, ONLY : MPL_ALLREDUCE
USE ORDER_INDEPENDENT_SUMMATION_MOD , ONLY : ORDER_INDEP_GLOBAL_SUM2

USE MPL_BROADCAST_MOD, ONLY : MPL_BROADCAST

!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC VARBC_SETUP_TRAJ, VARBC_SETUP_MIN
PUBLIC VARBC_SAVE, VARBC_PRINT, VARBC_STATS
PUBLIC VARBC_COPY_TABLE, VARBC_COMPRESS_TABLE

PUBLIC IMASKRS, NHSTBINS, JPMXNGROUP

PUBLIC NAMVARBC, LCOLDSTART, LBGCONSTR, NBGSTDV, &
     & LCONSTANT, LMASKRS, LMODE, LINCR, LCLEANTABLE, &
     & NDREMOVE, L_NOCYCLINGRUN, LMRG_REPLACE_SFCOBS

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

INTERFACE VARBC_COMPRESS_TABLE
  MODULE PROCEDURE COMPRESS_TABLE
END INTERFACE VARBC_COMPRESS_TABLE

CHARACTER(LEN=*),   PARAMETER :: MODNAME    = 'VarBC_setup'

INTEGER(KIND=JPIM), PARAMETER :: JPVERSION  = 6    ! VarBC version number
INTEGER(KIND=JPIM), PARAMETER :: NHSTBINS   = 100  ! number of histogram bins
                    !  (must change VarBC version number when changing nhstbins)  

CHARACTER(LEN=*),   PARAMETER :: CDFNAME = 'VARBC.cycle'  ! file name for cycling
 
CHARACTER(LEN=80), ALLOCATABLE :: CKEYS(:)

INTEGER(KIND=JPIM) :: JPMXNGROUP = 100000 ! max number of bias groups

INTEGER(KIND=JPIM) :: IMASKRS(360,181) ! Radio-sonde Mask (0/1)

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
INTEGER(KIND=JPIM) :: NDREMOVE     ! Number of days after which a non-active group is removed (only when >0)
LOGICAL            :: L_NOCYCLINGRUN ! .T. rejects data instead of monitoring them
LOGICAL            :: LMRG_REPLACE_SFCOBS

NAMELIST /NAMVARBC/ LCOLDSTART, &
                  & LBGCONSTR, NBGSTDV, &
                  & LCONSTANT, LMASKRS, LMODE, LINCR, LCLEANTABLE, NDREMOVE, L_NOCYCLINGRUN, &
                  & LMRG_REPLACE_SFCOBS
!-----------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE SETUP_TRAJ(YDVARBC, KOBGROUP, KOBPARAM, CDFILENAME, KDATEINFO)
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
!        V Guidard:  08-10-15 add optional argument kdateinfo for merge_varbc
!------------------------------------------------------------------------------------
TYPE(TYPE_VARBC), POINTER, INTENT(OUT) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: KOBGROUP, KOBPARAM
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILENAME
INTEGER(KIND=JPIM), OPTIONAL, INTENT(OUT) :: KDATEINFO(2)
INTEGER(KIND=JPIM) :: JG, IOS, INPARAM
CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (setup_traj)'

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VARBC_SETUP:SETUP_TRAJ',0,ZHOOK_HANDLE)

IF (PRESENT(KDATEINFO) .AND. .NOT.PRESENT(CDFILENAME)) THEN
  CALL ABOR1("setup_traj with optional arg kdateinfo but without optional arg cdfilename")
ENDIF

CALL GSTATS(1978,0)

WRITE(NULOUT,'(/,a)') MYNAME//': Setting up variational bias correction (VarBC)'

IF (PRESENT(CDFILENAME)) THEN
  IF (PRESENT(KDATEINFO)) THEN
    CALL LOAD_TABLE(YDVARBC,KOBGROUP,KOBPARAM,CDFILENAME,KDATEINFO)
  ELSE
    CALL LOAD_TABLE(YDVARBC,KOBGROUP,KOBPARAM,CDFILENAME)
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

  CALL VARBC_RSONDE_CONFIG
  IF (.NOT. LBC_RSONDE) &
    & WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class rsonde'

  CALL VARBC_SFCOBS_CONFIG
  IF (.NOT. LBC_SFCOBS) &
    & WRITE(NULOUT,'(/,a)') MYNAME//': VarBC switched OFF for data in class sfcobs'

  ! Load table with cycled group definitions and parameter info
  ! -----------------------------------------------------------
  CALL LOAD_TABLE(YDVARBC,KOBGROUP,KOBPARAM)

  ! Set up VarBC groups and predictors
  ! ----------------------------------
  CALL SETUP_GROUPS(YDVARBC,KOBGROUP,KOBPARAM)
ENDIF



IF (LSCREEN) THEN

! Set group index in ODB
! ----------------------
  CALL SET_VARBCIX(YDVARBC,KOBGROUP)

! Cold start where needed
! ----------------------
  CALL COLDSTART(YDVARBC,KOBGROUP)

! Set background parameters
! -------------------------
  DO JG = 1, KOBGROUP
    YDVARBC(JG)%APARAM0 = YDVARBC(JG)%APARAMS
  ENDDO

ENDIF

IF (KOBGROUP==0) THEN
  WRITE(NULOUT,'(/,a)') MYNAME//': Nothing else to do.'
  CALL GSTATS(1978,1)
  IF (LHOOK) CALL DR_HOOK('VarBC_setup:setup_traj',1,ZHOOK_HANDLE)
  RETURN
ENDIF

! Get data counts and other group statistics from ODB
! ---------------------------------------------------
IF (.NOT.PRESENT(CDFILENAME)) CALL DATA_STATS(YDVARBC,KOBGROUP)

! Trajectory = latest estimate
! ----------------------------
DO JG = 1, KOBGROUP
  ALLOCATE(YDVARBC(JG)%APARAM5(YDVARBC(JG)%NPARAM))
  YDVARBC(JG)%APARAM5 = YDVARBC(JG)%APARAMS
ENDDO

! Reset fg-departure histograms
! -----------------------------
IF (LSCREEN) THEN
  DO JG = 1, KOBGROUP
    YDVARBC(JG)%NHSTFGDEP(1:NHSTBINS) = 0
  ENDDO 
ENDIF

! Reset predictor statistics 
! --------------------------
IF (LIFSTRAJ) THEN
  DO JG = 1, KOBGROUP
      INPARAM = YDVARBC(JG)%NPARAM
      YDVARBC(JG)%MPREDXCNT(1:INPARAM,1:INPARAM)=0
      YDVARBC(JG)%APREDMEAN(1:INPARAM          )=0.0_JPRB
      YDVARBC(JG)%APREDXCOV(1:INPARAM,1:INPARAM)=0.0_JPRB
  ENDDO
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
CALL PRINT_TABLE(YDVARBC,KOBGROUP,0,LDVERBOSE=.TRUE.)
CALL PRINT_TABLE(YDVARBC,KOBGROUP,1,LDVERBOSE=.TRUE.)
CALL PRINT_TABLE(YDVARBC,KOBGROUP,5)

CALL GSTATS(1978,1)

IF (LHOOK) CALL DR_HOOK('VarBC_setup:setup_traj',1,ZHOOK_HANDLE)

END SUBROUTINE SETUP_TRAJ

!-----------------------------------------------------------------------------
SUBROUTINE SETUP_GROUPS(YDVARBC, KOBGROUP, KOBPARAM)

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(INOUT) :: KOBGROUP, KOBPARAM

! 0. on entry:
!    - table from previous cycle has been loaded in YDVARBC
!    - class modules have been initialised
! 1. initialise this module 
! 2. find VarBC data groups in ODB
! 3. append new groups to the table, with nparam=0
! 4. check entire table for modifications


INTEGER(KIND=JPIM) :: INPARAM, INCSTART
INTEGER(KIND=JPIM) :: IG, JG, IP
LOGICAL            :: LLMODIFY, LLRESET
INTEGER(KIND=JPIM) :: JGKEEP(JPMXNGROUP) 
INTEGER(KIND=JPIM) :: IPREDCS(JPMXNPARAM), IPREDCS_C(JPMXNPARAM)
INTEGER(KIND=JPIM) :: IYY,IMM,IDD,JYY,JMM,LSTDAT,JDD,NDAY_DIFF,IRET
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
NDREMOVE    = 0       ! Do not remove items from table when no data was found for a number of days
L_NOCYCLINGRUN = .FALSE. ! Monitor EXPERIMENTAL data
LMRG_REPLACE_SFCOBS = .FALSE. ! In case of merge_varbc, remove sfcobs from global

! Read namelist parameters for settings applying to all groups:
! ------------------------------------------------------------
WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC, first iteration'
CALL POSNAM(NULNAM,'NAMVARBC')
READ(NULNAM,NAMVARBC)

IF (LSCREEN) THEN

! Force coldstart on all data (UNUSUAL)
! ---------------------------
  IF (LCOLDSTART) THEN  ! Ignore the cycled table
    KOBGROUP = 0
    KOBPARAM = 0
    WRITE(NULOUT,'(a)') MYNAME//': Forced cold start: Building new group table'
  ENDIF

! Clean the table
! ---------------
  IG = 0
  DO JG = 1, KOBGROUP
    IF (YDVARBC(JG)%OBSCLASS=='none') THEN
      WRITE(NULOUT,'(a,i0,a)') MYNAME//': Marking group ', JG, &
     &                       ' for deletion (class=none)'
    ELSEIF (LCLEANTABLE .AND. YDVARBC(JG)%NCOUNT==0) THEN  
      WRITE(NULOUT,'(a,i0,a)') MYNAME//': Marking group ', JG, &
     &                       ' for deletion (ncount=0)'
    ELSE
      IG = IG + 1
      JGKEEP(IG) = JG
    ENDIF
  ENDDO
  IF (IG/=KOBGROUP) THEN
    KOBGROUP = IG
    CALL COMPRESS_TABLE (YDVARBC, KOBGROUP, JGKEEP, KOBPARAM)
  ENDIF

! Add new data groups present in ODB
! ----------------------------------
  ALLOCATE(CKEYS(JPMXNGROUP))

  IF (LBC_RAD) THEN
    CALL VARBC_RAD_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS (YDVARBC, KOBGROUP, 'rad', CKEYS, IG)
  ENDIF
  IF (LBC_ALLSKY) THEN
    CALL VARBC_ALLSKY_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS (YDVARBC, KOBGROUP, 'allsky', CKEYS, IG)
  ENDIF
  IF (LBC_TO3) THEN
    CALL VARBC_TO3_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS (YDVARBC, KOBGROUP, 'to3', CKEYS, IG)
  ENDIF
  IF (LBC_TCWV) THEN
    CALL VARBC_TCWV_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS (YDVARBC, KOBGROUP, 'tcwv', CKEYS, IG)
  ENDIF
  IF (LBC_AIREP) THEN
    CALL VARBC_AIREP_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS (YDVARBC, KOBGROUP, 'airep', CKEYS, IG)
  ENDIF
  IF (LBC_GBRAD) THEN
    CALL VARBC_GBRAD_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS (YDVARBC, KOBGROUP, 'gbrad', CKEYS, IG)
  ENDIF
  IF (LBC_RSONDE) THEN
    CALL VARBC_RSONDE_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS (YDVARBC, KOBGROUP, 'rsonde', CKEYS, IG)
  ENDIF
  IF (LBC_SFCOBS) THEN
    CALL VARBC_SFCOBS_GROUPS (CKEYS, IG)
    CALL ADD_GROUPS (YDVARBC, KOBGROUP, 'sfcobs', CKEYS, IG)
  ENDIF

  DEALLOCATE(CKEYS)

ENDIF

! Check all groups in the table; modify or delete any groups that
! are inconsistent with the current bias group definitions
! ---------------------------------------------------------------
IF (KOBGROUP>0) THEN

  WRITE(NULOUT,'(a)') MYNAME//': Checking existing group tables'
! WRITE(nulout,'('' LBC_AIREP= '',L1)') LBC_AIREP
  
  IF (NDREMOVE>0) THEN
     IYY=NANDAT/10000
     IMM=MOD(NANDAT,10000)/100
     IDD=MOD(NANDAT,100)
  ENDIF

  IG = 0   
  DO JG = 1, KOBGROUP
!   WRITE(nulout,'('' jg= '',i10,x,a)') jg,YDVARBC(jg)%obsclass

!   Get the a-priori predictor information for this group.

    IF     (LBC_RAD .AND. YDVARBC(JG)%OBSCLASS=='rad') THEN

      CALL VARBC_RAD_PRED ( YDVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )      

    ELSEIF (LBC_ALLSKY .AND. YDVARBC(JG)%OBSCLASS=='allsky') THEN

      CALL VARBC_ALLSKY_PRED ( YDVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSEIF (LBC_TO3 .AND. YDVARBC(JG)%OBSCLASS=='to3') THEN

      CALL VARBC_TO3_PRED ( YDVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSEIF (LBC_TCWV .AND. YDVARBC(JG)%OBSCLASS=='tcwv') THEN

      CALL VARBC_TCWV_PRED ( YDVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSEIF (LBC_AIREP .AND. YDVARBC(JG)%OBSCLASS=='airep') THEN

      CALL VARBC_AIREP_PRED ( YDVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )
    ELSEIF (LBC_GBRAD .AND. YDVARBC(JG)%OBSCLASS=='gbrad') THEN

      CALL VARBC_GBRAD_PRED ( YDVARBC(JG)%GROUPKEY, INPARAM, &
                            & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSEIF (LBC_RSONDE .AND. YDVARBC(JG)%OBSCLASS=='rsonde') THEN

      CALL VARBC_RSONDE_PRED ( YDVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP )

    ELSEIF (LBC_SFCOBS .AND. YDVARBC(JG)%OBSCLASS=='sfcobs') THEN

      CALL VARBC_SFCOBS_PRED ( YDVARBC(JG)%GROUPKEY, INPARAM, &
                          & IPREDCS, ZPARAMS, LLRESET, INCSTART, ZDFGDEP, ZQCPARMS )

    ELSE

      INPARAM = 0        ! Triggers deletion from the table

    ENDIF

!   Check whether the group has been inactive for too long
    IF (NDREMOVE>0) THEN
      LSTDAT= YDVARBC(JG)%PREVDATE
      JYY=LSTDAT/10000
      JMM=MOD(LSTDAT,10000)/100
      JDD=MOD(LSTDAT,100)
      CALL DAYDIFF(IYY,IMM,IDD,JYY,JMM,JDD,NDAY_DIFF,IRET)
      IF(NDAY_DIFF>NDREMOVE) INPARAM = 0    ! Triggers deletion from the table
    ENDIF

!   We now have information for this group:

!     inparam            : number of predictors, if any 
!     ipredcs(1:inparam) : list of predictors, if any 
!     zparams(1:inparam) : prescribed parameter values, if any
!     llreset            : if true then reset parameters to prescribed values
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
      YDVARBC(JG)%NCSTART = INCSTART
      YDVARBC(JG)%DFGDEP  = ZDFGDEP
      YDVARBC(JG)%QCPARMS(1:JPMXNQCPARMS) = ZQCPARMS(1:JPMXNQCPARMS)

!     Modify if the predictor selection has changed

      LLMODIFY = (LLRESET .OR. INPARAM/=YDVARBC(JG)%NPARAM)
      IF (.NOT. LLMODIFY) THEN
        IPREDCS_C(1:YDVARBC(JG)%NPARAM) = YDVARBC(JG)%NPREDCS
        DO IP = 1, INPARAM
          LLMODIFY = (LLMODIFY .OR. (IPREDCS(IP)/=IPREDCS_C(IP)))
        ENDDO
      ENDIF

      IF (LLMODIFY) THEN
        WRITE(NULOUT,'(a,i0,a)') MYNAME//': Modifying group ', JG, &
                 & ' (class '//TRIM(YDVARBC(JG)%OBSCLASS)//', key '//TRIM(YDVARBC(JG)%GROUPKEY)//')'
        CALL MODIFY (YDVARBC, KOBPARAM, JG, INPARAM, IPREDCS, ZPARAMS, LLRESET)
      ENDIF

    ELSE

      WRITE(NULOUT,'(a,i0,2a,i0,a,i0)') MYNAME//': Marking for deletion group ', JG, &
                 & ' (class '//TRIM(YDVARBC(JG)%OBSCLASS)//', key '//TRIM(YDVARBC(JG)%GROUPKEY)//')',&
                 & ' current date: ',NANDAT, ' last active date: ',YDVARBC(JG)%PREVDATE

    ENDIF

  ENDDO

! If there are any groups to delete, then push the table entries

  IF (IG/=KOBGROUP) THEN
    KOBGROUP = IG
    CALL COMPRESS_TABLE (YDVARBC, KOBGROUP, JGKEEP, KOBPARAM)
  ENDIF

ENDIF

! Read namelist parameters to override settings applying to individual groups:
! ---------------------------------------------------------------------------
WRITE(NULOUT,'(a)') MYNAME//': Reading namelist NAMVARBC, second iteration'
CALL POSNAM(NULNAM,'NAMVARBC')
READ(NULNAM,NAMVARBC)

WRITE(NULOUT,'(a,i6)') MYNAME//': Total number of bias groups = ', KOBGROUP
WRITE(NULOUT,'(a,i6)') MYNAME//': Total number of parameters  = ', KOBPARAM

IF (LHOOK) CALL DR_HOOK('VarBCsetup:setup_groups',1,ZHOOK_HANDLE)

END SUBROUTINE SETUP_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE ADD_GROUPS (YDVARBC, KOBGROUP, CDCLASS, CDKEYS, KNG)

! Add groups to the table if not already there

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(INOUT) :: KOBGROUP
INTEGER(KIND=JPIM), INTENT(IN) :: KNG
CHARACTER(LEN=*),   INTENT(IN) :: CDCLASS, CDKEYS(:)

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (add_groups)'

INTEGER(KIND=JPIM) :: IN, IG, JG
LOGICAL            :: LLNEW
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:add_groups',0,ZHOOK_HANDLE)

IF (KNG>0) THEN

  IN = KOBGROUP
  DO IG = 1, KNG  
    LLNEW = .TRUE. 
    DO JG = 1, KOBGROUP    ! see if this group is already in the table
      IF (YDVARBC(JG)%OBSCLASS /= CDCLASS) CYCLE
      IF (YDVARBC(JG)%GROUPKEY == CDKEYS(IG)) THEN
        LLNEW = .FALSE.
        EXIT
      ENDIF
    ENDDO
    IF (LLNEW) THEN
      IN = IN + 1
      IF (IN>SIZE(YDVARBC)) &
      & CALL ABOR1(MYNAME//': Insufficient allocation - increase jpmxngroup')
      WRITE(NULOUT,'(a,i0,a)') MYNAME//': Adding group ', IN, &
                 & ' (class '//TRIM(CDCLASS)//', key '//TRIM(CDKEYS(IG))//')'

      YDVARBC(IN)%PREVDATE  = NANDAT     ! data for this date
      YDVARBC(IN)%OBSCLASS  = CDCLASS    ! class for this group
      YDVARBC(IN)%GROUPKEY  = CDKEYS(IG)
      YDVARBC(IN)%NPARAM    = 0          ! this will trigger new predictor settings   
      YDVARBC(IN)%NCOUNT    = 0          !     
      ALLOCATE(YDVARBC(IN)%NHSTFGDEP(NHSTBINS)) 
      YDVARBC(IN)%NHSTFGDEP = 0          ! histogram of bkg departures
    
    ENDIF
  ENDDO

  IF (IN > KOBGROUP) THEN
    WRITE(NULOUT,'(a,i6,a)') MYNAME//': Added ', IN-KOBGROUP, &
                                      & ' groups in class '//TRIM(CDCLASS) 
    KOBGROUP = IN
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBCsetup:add_groups',1,ZHOOK_HANDLE)

END SUBROUTINE ADD_GROUPS
!-----------------------------------------------------------------------------

SUBROUTINE MODIFY (YDVARBC, KOBPARAM, KGROUP, KPARAM, KPREDCS, PPARAMS, LDRESET)

! Modify predictors and parameter values for group kgroup in YDVARBC.
! This also includes new groups (if YDVARBC(jg)%nparam==0) and
! resetting parameters in existing groups (if ldreset=.true.)

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:) 
INTEGER(KIND=JPIM), INTENT(INOUT) :: KOBPARAM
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
INPARAM_C = YDVARBC(JG)%NPARAM
LLNEW = (INPARAM_C==0)
IF (.NOT. LLNEW) THEN
  IPREDCS_C(1:INPARAM_C) = YDVARBC(JG)%NPREDCS
  ZPARAMS_C(1:INPARAM_C) = YDVARBC(JG)%APARAMS
ENDIF
IF (KPARAM/=INPARAM_C) THEN ! reallocate arrays
  IF (.NOT. LLNEW) THEN ! save and deallocate
    DEALLOCATE(YDVARBC(JG)%NPREDCS) 
    DEALLOCATE(YDVARBC(JG)%APARAMS) 
    DEALLOCATE(YDVARBC(JG)%APARAM0) 
    DEALLOCATE(YDVARBC(JG)%APREDMEAN)
    DEALLOCATE(YDVARBC(JG)%MPREDXCNT) 
    DEALLOCATE(YDVARBC(JG)%APREDXCOV)
  ENDIF
  YDVARBC(JG)%NPARAM = KPARAM
  ALLOCATE(YDVARBC(JG)%NPREDCS(KPARAM))
  ALLOCATE(YDVARBC(JG)%APARAMS(KPARAM))
  ALLOCATE(YDVARBC(JG)%APARAM0(KPARAM))
  ALLOCATE(YDVARBC(JG)%APREDMEAN(KPARAM))
  ALLOCATE(YDVARBC(JG)%MPREDXCNT(KPARAM,KPARAM)) 
  ALLOCATE(YDVARBC(JG)%APREDXCOV(KPARAM,KPARAM))

  KOBPARAM = KOBPARAM + KPARAM - INPARAM_C  ! update the total parameter count
ENDIF

! Set the list of predictors and parameter values
! -----------------------------------------------
YDVARBC(JG)%NPREDCS(1:KPARAM) = KPREDCS(1:KPARAM)

IF (LLNEW .OR. LDRESET) THEN    ! Set to a priori parameter values where available
 
  YDVARBC(JG)%APARAMS(1:KPARAM) = PPARAMS(1:KPARAM)   

ELSE               ! Existing group: Use cycled parameter values where predictors match

  YDVARBC(JG)%APARAMS = 0.0_JPRB   
  DO IP = 1, KPARAM
    DO JP = 1, INPARAM_C
      IF (KPREDCS(IP)==IPREDCS_C(JP)) YDVARBC(JG)%APARAMS(IP) = ZPARAMS_C(JP)
    ENDDO
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBCsetup:modify',1,ZHOOK_HANDLE)

END SUBROUTINE MODIFY
!-----------------------------------------------------------------------------

SUBROUTINE COLDSTART(YDVARBC, KOBGROUP)

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KOBGROUP

INTEGER(KIND=JPIM) :: IX, IB(1)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE, ZM

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (coldstart)'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:coldstart',0,ZHOOK_HANDLE)

DO IX = 1, KOBGROUP

! Cold start (or restart) is triggered by RMDI parameter values
! -------------------------------------------------------------

  IF ((YDVARBC(IX)%OBSCLASS=='rad'    .AND. LCOLDSTART_RAD   ) .OR. &
   &  (YDVARBC(IX)%OBSCLASS=='to3'    .AND. LCOLDSTART_TO3   ) .OR. &
   &  (YDVARBC(IX)%OBSCLASS=='tcwv  ' .AND. LCOLDSTART_TCWV  ) .OR. &
   &  (YDVARBC(IX)%OBSCLASS=='allsky' .AND. LCOLDSTART_ALLSKY) .OR. &
   &  (YDVARBC(IX)%OBSCLASS=='airep'  .AND. LCOLDSTART_AIREP ) .OR. &
   &  (YDVARBC(IX)%OBSCLASS=='gbrad'  .AND. LCOLDSTART_GBRAD ) .OR. &
   &  (YDVARBC(IX)%OBSCLASS=='rsonde' .AND. LCOLDSTART_RSONDE) .OR. &
   &  (YDVARBC(IX)%OBSCLASS=='sfcobs' .AND. LCOLDSTART_SFCOBS)) THEN
     YDVARBC(IX)%APARAMS=RMDI
  ENDIF

  IF (.NOT. (ANY(YDVARBC(IX)%APARAMS==RMDI)) ) CYCLE 

! Several options:
! ---------------
  IF (YDVARBC(IX)%NCSTART==CSTART_ZERO) THEN

!   Initialise to zero
!   ------------------
    YDVARBC(IX)%APARAMS = 0.0_JPRB
    WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to zero for group ', IX, &
                 & ' (class '//TRIM(YDVARBC(IX)%OBSCLASS)//', key '//TRIM(YDVARBC(IX)%GROUPKEY)//')'

  ELSEIF (YDVARBC(IX)%NCSTART==CSTART_PRESCRIBED) THEN

    YDVARBC(IX)%APARAMS = YDVARBC(IX)%ZPARAMS
    WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to prescribed values for group ', IX, &
                 & ' (class '//TRIM(YDVARBC(IX)%OBSCLASS)//', key '//TRIM(YDVARBC(IX)%GROUPKEY)//')'

  ELSEIF (YDVARBC(IX)%NCSTART==CSTART_MODE) THEN
  
!   Use the mode of the first-guess departures if possible 
!   ------------------------------------------------------     
    IF (SUM(YDVARBC(IX)%NHSTFGDEP(:))>0) THEN ! Histogram of uncorrected departures is defined

      YDVARBC(IX)%APARAMS(:) = 0.0_JPRB

      IF (YDVARBC(IX)%NPREDCS(1)==0) THEN   ! Only makes sense for p0 (constant)
        IB = MAXLOC(YDVARBC(IX)%NHSTFGDEP(:))       
        ZM = YDVARBC(IX)%DFGDEP * (REAL(IB(1))/REAL(NHSTBINS) - 0.5_JPRB)       
        YDVARBC(IX)%APARAMS(1:1) = ZM
        WRITE(NULOUT,'(a,g10.2e2,a,i0,a)') &
      & MYNAME//': Bias parameters set to mode = ', ZM,' for group ', IX, &
                 & ' (class '//TRIM(YDVARBC(IX)%OBSCLASS)//', key '//TRIM(YDVARBC(IX)%GROUPKEY)//')'
        WRITE(NULOUT,'(a,i0,a)') &
      & MYNAME//': Using the mode of uncorrected departures to initialise group ', IX, &
                 & ' (class '//TRIM(YDVARBC(IX)%OBSCLASS)//', key '//TRIM(YDVARBC(IX)%GROUPKEY)//')'
      ELSE
        WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to zero for group ', IX, &
                 & ' (class '//TRIM(YDVARBC(IX)%OBSCLASS)//', key '//TRIM(YDVARBC(IX)%GROUPKEY)//')'
      ENDIF  
      
    ELSE
      YDVARBC(IX)%APARAMS(:) = RMDI
    ENDIF    
    
  ENDIF

! quality control
! ---------------
  IF (ABS(SUM(YDVARBC(IX)%APARAMS))>=YDVARBC(IX)%QCPARMS(1)) THEN 
    YDVARBC(IX)%APARAMS = RMDI
    WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to RMDI for group ', IX, &
                 & ' (class '//TRIM(YDVARBC(IX)%OBSCLASS)//', key '//TRIM(YDVARBC(IX)%GROUPKEY)//')'
  ELSEIF (ABS(SUM(YDVARBC(IX)%APARAMS))>YDVARBC(IX)%QCPARMS(2)) THEN
    YDVARBC(IX)%APARAMS = 0.0_JPRB
    WRITE(NULOUT,'(a,i0,a)') MYNAME//': Bias parameters set to zero for group ', IX, &
                 & ' (class '//TRIM(YDVARBC(IX)%OBSCLASS)//', key '//TRIM(YDVARBC(IX)%GROUPKEY)//')'
  ENDIF
          
  YDVARBC(IX)%APARAM0 = YDVARBC(IX)%APARAMS

ENDDO

IF (LHOOK) CALL DR_HOOK('VarBCsetup:coldstart',1,ZHOOK_HANDLE)

END SUBROUTINE COLDSTART   
!-----------------------------------------------------------------------------

SUBROUTINE COMPRESS_TABLE (YDVARBC, KOBGROUP, KGKEEP, KOBPARAM)

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(INOUT) :: KOBGROUP
INTEGER(KIND=JPIM), INTENT(OUT) :: KOBPARAM
INTEGER(KIND=JPIM), INTENT(IN) :: KGKEEP(JPMXNGROUP) 

INTEGER(KIND=JPIM) :: IG, JG, INPARAM

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (compress_table)'

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:compress_table',0,ZHOOK_HANDLE)

KOBPARAM = 0
DO IG = 1, KOBGROUP
  JG = KGKEEP(IG)
  IF (JG/=IG) THEN
    WRITE(NULOUT,'(2(A,I6))')MYNAME//': moving group ',JG,' into group ',IG
    YDVARBC(IG)%PREVDATE  = YDVARBC(JG)%PREVDATE 
    YDVARBC(IG)%OBSCLASS  = YDVARBC(JG)%OBSCLASS 
    YDVARBC(IG)%GROUPKEY  = YDVARBC(JG)%GROUPKEY
    YDVARBC(IG)%NCOUNT    = YDVARBC(JG)%NCOUNT
    YDVARBC(IG)%NCSTART   = YDVARBC(JG)%NCSTART
    YDVARBC(IG)%NHSTFGDEP = YDVARBC(JG)%NHSTFGDEP
    YDVARBC(IG)%DFGDEP    = YDVARBC(JG)%DFGDEP
    YDVARBC(IG)%QCPARMS(1:JPMXNQCPARMS) = YDVARBC(JG)%QCPARMS(1:JPMXNQCPARMS)
    IF (YDVARBC(IG)%NPARAM/=YDVARBC(JG)%NPARAM) THEN
      DEALLOCATE(YDVARBC(IG)%NPREDCS) 
      DEALLOCATE(YDVARBC(IG)%APARAMS) 
      DEALLOCATE(YDVARBC(IG)%APARAM0) 
      DEALLOCATE(YDVARBC(IG)%APREDMEAN)
      DEALLOCATE(YDVARBC(IG)%MPREDXCNT) 
      DEALLOCATE(YDVARBC(IG)%APREDXCOV)
      INPARAM = YDVARBC(JG)%NPARAM  
      YDVARBC(IG)%NPARAM = INPARAM 
      ALLOCATE(YDVARBC(IG)%NPREDCS(INPARAM))
      ALLOCATE(YDVARBC(IG)%APARAMS(INPARAM))
      ALLOCATE(YDVARBC(IG)%APARAM0(INPARAM))
      ALLOCATE(YDVARBC(IG)%APREDMEAN(INPARAM))
      ALLOCATE(YDVARBC(IG)%MPREDXCNT(INPARAM,INPARAM)) 
      ALLOCATE(YDVARBC(IG)%APREDXCOV(INPARAM,INPARAM))
    ENDIF
    YDVARBC(IG)%NPREDCS = YDVARBC(JG)%NPREDCS
    YDVARBC(IG)%APARAMS = YDVARBC(JG)%APARAMS
    YDVARBC(IG)%APARAM0 = YDVARBC(JG)%APARAMS
    YDVARBC(IG)%APREDMEAN = YDVARBC(JG)%APREDMEAN
    YDVARBC(IG)%MPREDXCNT = YDVARBC(JG)%MPREDXCNT
    YDVARBC(IG)%APREDXCOV = YDVARBC(JG)%APREDXCOV
  ENDIF
  KOBPARAM = KOBPARAM + YDVARBC(IG)%NPARAM
ENDDO

IF (LHOOK) CALL DR_HOOK('VarBCsetup:compress_table',1,ZHOOK_HANDLE)

END SUBROUTINE COMPRESS_TABLE
!-----------------------------------------------------------------------------

SUBROUTINE SETUP_MIN (YDVARBC, KOBGROUP, KOBPARAM, KPARAM)   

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

TYPE(TYPE_VARBC), INTENT(OUT), POINTER :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: KOBGROUP
INTEGER(KIND=JPIM), INTENT(OUT) :: KPARAM, KOBPARAM

INTEGER(KIND=JPIM) :: INCOUNT, INPARAM
INTEGER(KIND=JPIM) :: I, J, IX, JP, IP, INFO(1) 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: INBKG(JPMXNGROUP)

REAL(KIND=JPRB)    :: ZHESSIAN(JPMXNPARAM,JPMXNPARAM)
REAL(KIND=JPRB)    :: ZEIGNVEC(JPMXNPARAM,JPMXNPARAM)
REAL(KIND=JPRB)    :: ZEIGNVAL(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZSUBDIAG(JPMXNPARAM-1), ZTAU(JPMXNPARAM-1) 
REAL(KIND=JPRB)    :: ZWORK(JPMXNPARAM*JPMXNPARAM)

#ifdef PARKIND1_SINGLE
#define _LAPACK_SYTRD SSYTRD
#define _LAPACK_STEQR SSTEQR
#else
#define _LAPACK_SYTRD DSYTRD
#define _LAPACK_STEQR DSTEQR
#endif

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
CALL VARBC_RSONDE_CONFIG
CALL VARBC_SFCOBS_CONFIG

! Load table with cycled group definitions and parameter info
! -----------------------------------------------------------
CALL LOAD_TABLE(YDVARBC,KOBGROUP,KOBPARAM)
KPARAM = KOBPARAM                      

! Get data counts and rms(obs error stdv) from ODB
! ------------------------------------------------
CALL DATA_STATS(YDVARBC,KOBGROUP)

! Collect settings in main varbc table
! ------------------------------------
DO IX = 1, KOBGROUP

! Default settings

  INBKG(IX) = NBGSTDV  ! used for defining bkg error std dev, below
  YDVARBC(IX)%LLBKGCON  = LBGCONSTR
  YDVARBC(IX)%LLMASKRS  = LMASKRS
  YDVARBC(IX)%LLMASKCLD = .FALSE.
  YDVARBC(IX)%LLINCR    = LINCR
  ALLOCATE(YDVARBC(IX)%LLCONST(1:YDVARBC(IX)%NPARAM))
  ALLOCATE(YDVARBC(IX)%APARAM5(1:YDVARBC(IX)%NPARAM))
  YDVARBC(IX)%LLCONST(:) = LCONSTANT
  YDVARBC(IX)%APARAM5(:) = YDVARBC(IX)%APARAMS(:)

! Override with class-dependent settings
! -----------------------------------------
  IF     (YDVARBC(IX)%OBSCLASS=='rad'   ) THEN
        
    CALL VARBC_RAD_MIN (YDVARBC(IX)%GROUPKEY, YDVARBC(IX)%NPARAM, &
                      & YDVARBC(IX)%LLCONST, INBKG(IX), YDVARBC(IX)%LLMASKRS, &
                      & YDVARBC(IX)%LLINCR, YDVARBC(IX)%DFGDEP, &
                      & YDVARBC(IX)%LLMASKCLD )

  ELSEIF (YDVARBC(IX)%OBSCLASS=='allsky') THEN

    CALL VARBC_ALLSKY_MIN (YDVARBC(IX)%GROUPKEY, YDVARBC(IX)%NPARAM, &
                      & YDVARBC(IX)%LLCONST, INBKG(IX), YDVARBC(IX)%LLMASKRS, &
                      & YDVARBC(IX)%DFGDEP )

  ELSEIF (YDVARBC(IX)%OBSCLASS=='to3'   ) THEN

    CALL VARBC_TO3_MIN (YDVARBC(IX)%GROUPKEY, YDVARBC(IX)%NPARAM, &
                      & INBKG(IX), YDVARBC(IX)%DFGDEP)

  ELSEIF (YDVARBC(IX)%OBSCLASS=='tcwv'  ) THEN

    CALL VARBC_TCWV_MIN (YDVARBC(IX)%GROUPKEY, YDVARBC(IX)%NPARAM, &
                      & INBKG(IX), YDVARBC(IX)%DFGDEP)

  ELSEIF (YDVARBC(IX)%OBSCLASS=='airep'  ) THEN

    CALL VARBC_AIREP_MIN (YDVARBC(IX)%GROUPKEY, YDVARBC(IX)%NPARAM, &
                      & INBKG(IX), YDVARBC(IX)%DFGDEP)

  ELSEIF (YDVARBC(IX)%OBSCLASS=='gbrad'  ) THEN

    CALL VARBC_GBRAD_MIN (YDVARBC(IX)%GROUPKEY, YDVARBC(IX)%NPARAM, &
                        & YDVARBC(IX)%LLCONST, INBKG(IX), &
                        & YDVARBC(IX)%DFGDEP)

  ELSEIF (YDVARBC(IX)%OBSCLASS=='rsonde'    ) THEN

    CALL VARBC_RSONDE_MIN  (YDVARBC(IX)%GROUPKEY, YDVARBC(IX)%NPARAM, &
                          & YDVARBC(IX)%NCOUNT, INBKG(IX), YDVARBC(IX)%DFGDEP)

  ELSEIF (YDVARBC(IX)%OBSCLASS=='sfcobs'    ) THEN

    CALL VARBC_SFCOBS_MIN  (YDVARBC(IX)%GROUPKEY, YDVARBC(IX)%NPARAM, &
                          & YDVARBC(IX)%NCOUNT, INBKG(IX), YDVARBC(IX)%DFGDEP)

  ELSE

    CALL ABOR1(MYNAME//': unsupported class.')

  ENDIF

  IF (INBKG(IX)<0) YDVARBC(IX)%LLBKGCON = .FALSE.  ! no background constraint

! Override from NAMVARBC to keep all parameters constant:
! ------------------------------------------------------
  IF (LCONSTANT) YDVARBC(IX)%LLCONST(:) = .TRUE.
        
ENDDO

! Load radiosonde mask if needed
! ------------------------------
IMASKRS(:,:)  =  0
DO IX = 1, KOBGROUP
  IF (YDVARBC(IX)%LLMASKRS) THEN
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
DO IX = 1, KOBGROUP
  INPARAM = YDVARBC(IX)%NPARAM
  INCOUNT = YDVARBC(IX)%NCOUNT

  ALLOCATE(YDVARBC(IX)%BKGERR(INPARAM))
  ALLOCATE(YDVARBC(IX)%ACHGVAR(INPARAM,INPARAM))
  ALLOCATE(YDVARBC(IX)%ACVARIN(INPARAM,INPARAM))

! Initialize (1st and final) gradients w/r to the bias parameters
! ---------------------------------------------------------------
  ALLOCATE(YDVARBC(IX)%AGRAD0(INPARAM))
  ALLOCATE(YDVARBC(IX)%AGRAD(INPARAM))
  YDVARBC(IX)%AGRAD0(:) = 0.0_JPRB
  YDVARBC(IX)%AGRAD(:)  = 0.0_JPRB

! Set the background error, based on equivalent number of observations
! --------------------------------------------------------------------
  IF (INBKG(IX)>0) THEN
    YDVARBC(IX)%BKGERR(1:INPARAM) = YDVARBC(IX)%OBSERR/SQRT(REAL(INBKG(IX)))
  ELSE
    YDVARBC(IX)%LLBKGCON  = .FALSE.
    YDVARBC(IX)%BKGERR(1:INPARAM) = -1.0_JPRB
  ENDIF

  IF (INCOUNT==0) THEN ! this parameter group is not active in minimisation;
                       ! use the identity for change-of-variable routines
    YDVARBC(IX)%LLBKGCON = .FALSE.
    YDVARBC(IX)%ACHGVAR = 0.0_JPRB
    YDVARBC(IX)%ACVARIN = 0.0_JPRB
    DO IP = 1, INPARAM
      YDVARBC(IX)%ACHGVAR(IP,IP) = 1.0_JPRB
      YDVARBC(IX)%ACVARIN(IP,IP) = 1.0_JPRB
    ENDDO

  ELSE  ! this parameter group is active
  
! Approximate the Hessian for this group, based on predictor 
! statistics collected in the previous trajectory run
! ----------------------------------------------------------
    DO IP = 1, INPARAM
      DO JP = IP, INPARAM
        ZHESSIAN(IP,JP) = (INCOUNT/YDVARBC(IX)%OBSERR**2)*(YDVARBC(IX)%APREDXCOV(IP,JP) + &
                          & YDVARBC(IX)%APREDMEAN(IP)*YDVARBC(IX)%APREDMEAN(JP))
        ZHESSIAN(JP,IP) = ZHESSIAN(IP,JP) ! (not necessary)
      ENDDO
      IF (YDVARBC(IX)%LLBKGCON) &
      & ZHESSIAN(IP,IP) = 1.0_JPRB/YDVARBC(IX)%BKGERR(IP)**2 + ZHESSIAN(IP,IP)
    ENDDO

! Compute the symmetric square root (using LAPACK routines DSYTRD and DSTEQR)

    IF (INPARAM==1) THEN      ! scalar case (one predictor)
                              ! ---------------------------
      ZEIGNVAL(1) = ZHESSIAN(1,1)
      IF (ZEIGNVAL(1)<=0) THEN
        WRITE(NULERR,*) MYNAME//': group ', IX, ' eigenvalue: ', ZEIGNVAL(1)
        CALL ABOR1(MYNAME//': non-positive hessian')
      ENDIF
      YDVARBC(IX)%ACHGVAR(1,1) =          SQRT(ZEIGNVAL(1))
      YDVARBC(IX)%ACVARIN(1,1) = 1.0_JPRB/SQRT(ZEIGNVAL(1))

    ELSE                      ! matrix case (more than one predictor)
                              ! -------------------------------------
      CALL _LAPACK_SYTRD('U',INPARAM,ZHESSIAN,JPMXNPARAM,ZEIGNVAL,ZSUBDIAG,&
                 &    ZTAU,ZWORK,JPMXNPARAM*JPMXNPARAM,INFO(1))
      IF (INFO(1)/=0) THEN
        WRITE(NULERR,*) MYNAME//': info = ', INFO(1), ' on return from [SD]SYTRD'
        CALL ABOR1(MYNAME//': problem with [SD]SYTRD')
      ENDIF
      CALL _LAPACK_STEQR('I',INPARAM,ZEIGNVAL,ZSUBDIAG,ZEIGNVEC,JPMXNPARAM,ZWORK,INFO(1))
      IF (INFO(1)/=0) THEN
        WRITE(NULERR,*) MYNAME//': info = ', INFO(1), ' on return from [SD]STEQR'
        CALL ABOR1(MYNAME//': problem with [SD]STEQR')
      ENDIF
      IF (ANY(ZEIGNVAL(1:INPARAM)<=0)) THEN
        WRITE(NULERR,*) MYNAME//': group ', IX, ' eigenvalues: ', &
                                  & ZEIGNVAL(1:INPARAM)
        CALL ABOR1(MYNAME//': non-positive hessian')
      ENDIF
      DO IP = 1, INPARAM
        DO JP = IP, INPARAM
          YDVARBC(IX)%ACHGVAR(IP,JP) = SUM(ZEIGNVEC(IP,1:INPARAM) * &
           & SQRT(         ZEIGNVAL(1:INPARAM))*ZEIGNVEC(JP,1:INPARAM))  
          YDVARBC(IX)%ACHGVAR(JP,IP) = YDVARBC(IX)%ACHGVAR(IP,JP)
          YDVARBC(IX)%ACVARIN(IP,JP) = SUM(ZEIGNVEC(IP,1:INPARAM) * &
           & SQRT(1.0_JPRB/ZEIGNVAL(1:INPARAM))*ZEIGNVEC(JP,1:INPARAM))  
          YDVARBC(IX)%ACVARIN(JP,IP) = YDVARBC(IX)%ACVARIN(IP,JP)
        ENDDO
      ENDDO

    ENDIF

  ENDIF

ENDDO

! Print the table
! ---------------
CALL PRINT_TABLE(YDVARBC,KOBGROUP,0)
CALL PRINT_TABLE(YDVARBC,KOBGROUP,1)
CALL PRINT_TABLE(YDVARBC,KOBGROUP,6)

CALL GSTATS(1979,1)

IF (LHOOK) CALL DR_HOOK('VarBCsetup:setup_min',1,ZHOOK_HANDLE)

END SUBROUTINE SETUP_MIN   
!-----------------------------------------------------------------------------

SUBROUTINE DATA_STATS(YDVARBC, KOBGROUP)

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KOBGROUP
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

IF (LREPRO4DVAR) ALLOCATE(ZSFOESQ_COMP(KOBGROUP,ILEN))

INDATA(:) = 0
ZSFOESQ(:) = 0.0_JPRB
DO JOBS = 1, ILEN
  DO JLEV = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1
    IX   = ROBODY(JLEV,MDB_VARBC_IX_AT_BODY)
    ZERR = ROBODY(JLEV,MDBFOE)
    IF (IX>0 .AND. IX/=NMDI .AND. ZERR/=RMDI) THEN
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
  CALL ORDER_INDEP_GLOBAL_SUM2(ZSFOESQ_COMP,ZSFOESQ,KOBGROUP,2,INDATA)
ENDIF

CALL MPL_ALLREDUCE(INDATA ,'sum',LDREPROD=.TRUE.,CDSTRING='VARBC_SETUP:DATA_STATS')
CALL GSTATS(309,1)

DO IX = 1, KOBGROUP
  ZOBSERR(IX) = 0.0_JPRB
  IF (INDATA(IX)>0) THEN
    ZOBSERR(IX) = SQRT(ZSFOESQ(IX)/INDATA(IX))
    IF (ZOBSERR(IX)==0) CALL ABOR1(MYNAME//': Active data with zero obs error')
  ENDIF
  YDVARBC(IX)%NCOUNT = INDATA(IX)
  YDVARBC(IX)%OBSERR = ZOBSERR(IX)
ENDDO

IF (LREPRO4DVAR) DEALLOCATE(ZSFOESQ_COMP)

IF (LHOOK) CALL DR_HOOK('VarBCsetup:data_stats',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE DATA_STATS   
!-----------------------------------------------------------------------------

SUBROUTINE SET_VARBCIX(YDVARBC,KOBGROUP)

!-----------------------------------------------------------------------
!   set_varbcix - Set VarBC group indices in ODB

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KOBGROUP
INTEGER(KIND=JPIM)              :: JG, IG
INTEGER(KIND=JPIM), ALLOCATABLE :: IX(:)
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (set_varbcix)'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:set_varbcix',0,ZHOOK_HANDLE)

WRITE (NULOUT,'(/,a)') MYNAME//': Defining VarBC group indices'

ALLOCATE(IX(KOBGROUP), CKEYS(KOBGROUP)) 

! Set indices for each class
! --------------------------
IG = 0
DO JG = 1, KOBGROUP
  IF (YDVARBC(JG)%OBSCLASS /= 'rad') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YDVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_RAD_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, KOBGROUP
  IF (YDVARBC(JG)%OBSCLASS /= 'allsky') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YDVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_ALLSKY_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, KOBGROUP
  IF (YDVARBC(JG)%OBSCLASS /= 'to3') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YDVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_TO3_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, KOBGROUP
  IF (YDVARBC(JG)%OBSCLASS /= 'tcwv') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YDVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_TCWV_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, KOBGROUP
  IF (YDVARBC(JG)%OBSCLASS /= 'airep') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YDVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_AIREP_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, KOBGROUP
  IF (YDVARBC(JG)%OBSCLASS /= 'gbrad') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YDVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_GBRAD_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, KOBGROUP
  IF (YDVARBC(JG)%OBSCLASS /= 'rsonde') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YDVARBC(JG)%GROUPKEY
  IX(IG)    = JG
ENDDO
CALL VARBC_RSONDE_VARBCIX (CKEYS, IX, IG)

IG = 0
DO JG = 1, KOBGROUP
  IF (YDVARBC(JG)%OBSCLASS /= 'sfcobs') CYCLE
  IG        = IG + 1
  CKEYS(IG) = YDVARBC(JG)%GROUPKEY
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
ELSEIF (CDCLASS=='rsonde') THEN
  CALL VARBC_RSONDE_GROUPDESCR (CDKEY, CLW)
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

SUBROUTINE DUMP_TABLE(YDVARBC, KOBGROUP, KOBPARAM, CDFILENAME)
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
!   Suzat       2016/10/20 - Increase write FMT from 999 to 9999 because of rsonde
!-----------------------------------------------------------------------

TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KOBGROUP
INTEGER(KIND=JPIM), INTENT(IN) :: KOBPARAM
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILENAME
INTEGER(KIND=JPIM) :: IOPROC, IOS, JG, INPARAM
INTEGER(KIND=JPIM) :: IULTMP
INTEGER(KIND=JPIM) :: IP,JP,IA,JA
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
  WRITE(IULTMP,'(2(i10))') KOBGROUP, KOBPARAM

! Update latest active date in case data is found for this cycle
  DO JG = 1, KOBGROUP
     IF(YDVARBC(JG)%NCOUNT>0) YDVARBC(JG)%PREVDATE=NANDAT
  ENDDO

! Record for each bias group
! --------------------------
  INPARAM = 0
  DO JG = 1, KOBGROUP
    CALL GROUPDESCR ( YDVARBC(JG)%OBSCLASS, YDVARBC(JG)%GROUPKEY, CLABEL )
    WRITE(IULTMP,'(a,i0)')              'ix='    , JG 
    WRITE(IULTMP,'(a,i0)')              'pdate=' , YDVARBC(JG)%PREVDATE
    WRITE(IULTMP,'(a,a)')               'class=' , TRIM(YDVARBC(JG)%OBSCLASS) 
    WRITE(IULTMP,'(a,a)')               'key='   , TRIM(YDVARBC(JG)%GROUPKEY)   
    WRITE(IULTMP,'(a,a)')               'label=' , TRIM(CLABEL)
    WRITE(IULTMP,'(a,i0)')              'ndata=' , YDVARBC(JG)%NCOUNT 
    WRITE(IULTMP,'(a,i0)')              'npred=' , YDVARBC(JG)%NPARAM
    WRITE(IULTMP,'(a,9999(i0,x))')       'predcs=', YDVARBC(JG)%NPREDCS
    WRITE(IULTMP,'(a,9999(es10.3e2,x))') 'param0=', YDVARBC(JG)%APARAM0
    WRITE(IULTMP,'(a,9999(es10.3e2,x))') 'params=', YDVARBC(JG)%APARAMS
    WRITE(IULTMP,'(a,9999(i0,x))')       'hstgrm=', YDVARBC(JG)%NHSTFGDEP
    WRITE(IULTMP,'(a,9999(i0,x))')       'predxcnt=', YDVARBC(JG)%MPREDXCNT(:,:)
    WRITE(IULTMP,'(a,9999(es10.3e2,x))') 'predmean=', YDVARBC(JG)%APREDMEAN(:)
    WRITE(IULTMP,'(a,9999(es10.3e2,x))') 'predxcov=', YDVARBC(JG)%APREDXCOV(:,:)
    INPARAM = INPARAM + YDVARBC(JG)%NPARAM

  ENDDO

  IF (KOBPARAM /= INPARAM) CALL ABOR1(MYNAME//': Inconsistent parameter count.')

  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)

ENDIF

WRITE(NULOUT,'(a,i6,a,i6,a)') &
 & MYNAME//': Wrote ', KOBGROUP, ' groups with ', KOBPARAM, ' parameters'  
WRITE(NULOUT,'(a)') &
 & MYNAME//': Wrote predictor statistics'  

IF (LHOOK) CALL DR_HOOK('VarBCsetup:dump_table',1,ZHOOK_HANDLE)

END SUBROUTINE DUMP_TABLE
!-----------------------------------------------------------------------------

SUBROUTINE LOAD_TABLE (YDVARBC, KOBGROUP, KOBPARAM, CDFILENAME, KDATEINFO)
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

TYPE(TYPE_VARBC), INTENT(OUT), POINTER :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(OUT) :: KOBGROUP, KOBPARAM
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: CDFILENAME
INTEGER(KIND=JPIM), OPTIONAL, INTENT(OUT) :: KDATEINFO(2)
INTEGER(KIND=JPIM)  :: IOS, IG, JG, IA, JA, IP, JP,  INPARAM, IDATE, ITIME, IVERSION
INTEGER(KIND=JPIM) :: INCHECK
INTEGER(KIND=JPIM) :: IULTMP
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

IF (.NOT.ASSOCIATED(YDVARBC)) ALLOCATE(YDVARBC(JPMXNGROUP))

WRITE(NULOUT,'(/,a)') MYNAME//': Reading bias information from file '//TRIM(CLFNAME)  

IF(MYPROC==1) THEN
  INQUIRE(FILE=TRIM(CLFNAME),EXIST=LLEXIST)
ENDIF

MYTAG=34500
CALL MPL_BROADCAST(LLEXIST,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")

IF (.NOT. LLEXIST) THEN

  WRITE(NULOUT,'(a)') MYNAME//': No such file '//TRIM(CLFNAME)
  KOBGROUP = 0
  KOBPARAM = 0

ELSE !  

  IULTMP = RESERVE_LUN()

  IF(MYPROC==1) THEN 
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
    IF (IVERSION /= JPVERSION) THEN 
      WRITE(NULOUT,'(a,2i3)') MYNAME//': version cycle file does not match Current VarBC version: ', IVERSION,JPVERSION 
      CALL ABOR1(MYNAME//': Please convert the VARBC.cycle file to the appropriate version')
    ENDIF
 
    READ(IULTMP,*) KOBGROUP, KOBPARAM
    IF (KOBGROUP>JPMXNGROUP) CALL ABOR1(MYNAME//': Increase jpmxngroup')
  ENDIF 
  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(KOBGROUP,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(KOBPARAM,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")

! Read parameter information for each data group
! ----------------------------------------------
  INCHECK = 0
  DO JG = 1, KOBGROUP
    IF(MYPROC==1) THEN
        READ(IULTMP,'(a)') CLINE
        READ(CLINE(4:),*) IG
        IF (JG /= IG) CALL ABOR1(MYNAME//': Inconsistent group index.')

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(7:),*) YDVARBC(JG)%PREVDATE

        READ(IULTMP,'(a)') CLINE
        YDVARBC(JG)%OBSCLASS = CLINE(7:)

        READ(IULTMP,'(a)') CLINE
        YDVARBC(JG)%GROUPKEY = CLINE(5:)

!LLL Extend group key for old format NEXRAD observations (ground-based radar composites),
        IF (YDVARBC(JG)%GROUPKEY == '       125') THEN
          YDVARBC(JG)%GROUPKEY = '       125 STAGE IV'
          WRITE(NULOUT,'(2a)') 'NEXRAD group key extended to ',YDVARBC(JG)%GROUPKEY
        ENDIF
!LLL

        READ(IULTMP,'(a)') CLINE               ! skip label
  
        READ(IULTMP,'(a)') CLINE
        READ(CLINE(7:),*) YDVARBC(JG)%NCOUNT
  
        READ(IULTMP,'(a)') CLINE
        READ(CLINE(7:),*) YDVARBC(JG)%NPARAM

        INPARAM = YDVARBC(JG)%NPARAM
        ALLOCATE(YDVARBC(JG)%NPREDCS(INPARAM), YDVARBC(JG)%APARAM0(INPARAM), &
               & YDVARBC(JG)%APARAMS(INPARAM), YDVARBC(JG)%NHSTFGDEP(NHSTBINS))
        ALLOCATE(YDVARBC(JG)%APREDMEAN(INPARAM))
        ALLOCATE(YDVARBC(JG)%MPREDXCNT(INPARAM,INPARAM))
        ALLOCATE(YDVARBC(JG)%APREDXCOV(INPARAM,INPARAM))

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(8:),*) YDVARBC(JG)%NPREDCS

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(8:),*) YDVARBC(JG)%APARAM0
        WHERE (ABS(YDVARBC(JG)%APARAM0/RMDI - 1.0)<0.01) YDVARBC(JG)%APARAM0 = RMDI

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(8:),*) YDVARBC(JG)%APARAMS
        WHERE (ABS(YDVARBC(JG)%APARAMS/RMDI - 1.0)<0.01) YDVARBC(JG)%APARAMS = RMDI

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(8:),*) YDVARBC(JG)%NHSTFGDEP

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(10:),*) YDVARBC(JG)%MPREDXCNT

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(10:),*) YDVARBC(JG)%APREDMEAN

        READ(IULTMP,'(a)') CLINE
        READ(CLINE(10:),*) YDVARBC(JG)%APREDXCOV

        INCHECK = INCHECK + INPARAM
    ENDIF
  ENDDO
  IF (MYPROC==1 .AND. KOBPARAM /= INCHECK) CALL ABOR1(MYNAME//': Inconsistent parameter count.')

  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(YDVARBC(1:KOBGROUP)%PREVDATE,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(YDVARBC(1:KOBGROUP)%OBSCLASS,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(YDVARBC(1:KOBGROUP)%GROUPKEY,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(YDVARBC(1:KOBGROUP)%NCOUNT,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
  MYTAG=MYTAG+1
  CALL MPL_BROADCAST(YDVARBC(1:KOBGROUP)%NPARAM,KTAG=MYTAG,CDSTRING="VarBCsetup:load_table")
  DO JG=1,KOBGROUP
    INPARAM = YDVARBC(JG)%NPARAM
    IF(MYPROC/=1) THEN
      ALLOCATE(YDVARBC(JG)%NPREDCS(INPARAM), YDVARBC(JG)%APARAM0(INPARAM), &
             & YDVARBC(JG)%APARAMS(INPARAM), YDVARBC(JG)%NHSTFGDEP(NHSTBINS))
      ALLOCATE(YDVARBC(JG)%APREDMEAN(INPARAM))
      ALLOCATE(YDVARBC(JG)%MPREDXCNT(INPARAM,INPARAM))
      ALLOCATE(YDVARBC(JG)%APREDXCOV(INPARAM,INPARAM))
    ENDIF

    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YDVARBC(JG)%NPREDCS,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YDVARBC(JG)%APARAM0,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YDVARBC(JG)%APARAMS,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YDVARBC(JG)%NHSTFGDEP,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YDVARBC(JG)%APREDMEAN,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YDVARBC(JG)%MPREDXCNT,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
    MYTAG=MYTAG+1
    CALL MPL_BROADCAST(YDVARBC(JG)%APREDXCOV,KTAG=MYTAG,CDSTRING="VARBC_SETUP:LOAD_TABLE")
  ENDDO
    
  WRITE(NULOUT,'(a,i6,a,i6,a)') &
     & MYNAME//': Read ', KOBGROUP, ' groups with ', KOBPARAM, ' parameters'  

  IF (MYPROC==1) CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)

ENDIF

IF (LHOOK) CALL DR_HOOK('VarBCsetup:load_table',1,ZHOOK_HANDLE)

END SUBROUTINE LOAD_TABLE
!-----------------------------------------------------------------------------

SUBROUTINE PRINT_TABLE (YDVARBC, KOBGROUP, KTABLE, LDVERBOSE)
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

TYPE(TYPE_VARBC), INTENT(IN) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KOBGROUP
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
  DO JG = 1, KOBGROUP
    CLDESC_LONG(:) = ' '
    IF (YDVARBC(JG)%OBSCLASS=='rad') &
        & CALL VARBC_RAD_GROUPDESCR (YDVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YDVARBC(JG)%OBSCLASS=='allsky') &
        & CALL VARBC_ALLSKY_GROUPDESCR (YDVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YDVARBC(JG)%OBSCLASS=='to3') &
        & CALL VARBC_TO3_GROUPDESCR (YDVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YDVARBC(JG)%OBSCLASS=='tcwv') &
        & CALL VARBC_TCWV_GROUPDESCR (YDVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YDVARBC(JG)%OBSCLASS=='airep') &
        & CALL VARBC_AIREP_GROUPDESCR (YDVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YDVARBC(JG)%OBSCLASS=='gbrad') &
        & CALL VARBC_GBRAD_GROUPDESCR (YDVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YDVARBC(JG)%OBSCLASS=='rsonde') &
        & CALL VARBC_RSONDE_GROUPDESCR (YDVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YDVARBC(JG)%OBSCLASS=='sfcobs') &
        & CALL VARBC_SFCOBS_GROUPDESCR (YDVARBC(JG)%GROUPKEY, CLDESC_LONG)
    IF (YDVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
      & WRITE(NULOUT,'(a,i6,a,4x,a)') 'varbcix=', JG, ':', CLDESC_LONG
  ENDDO

CASE (1) ! parameter values

  WRITE(NULOUT,'(/,a,31x,a)') 'Bias groups:','Bias parameters:'  
  WRITE(NULOUT,'(a,12x,99a10)') ' varbcix class (groupkey) count', CLPRED
  DO JG = 1, KOBGROUP
    CLPRED(0:JPMXNPRED) = '   --       '
    DO JP = 1, YDVARBC(JG)%NPARAM
      IP = YDVARBC(JG)%NPREDCS(JP)
      IF (YDVARBC(JG)%APARAMS(JP)==RMDI) THEN
              CLPRED(IP) = '  RMDI    '
      ELSE
        WRITE(CLPRED(IP),'(g10.2e2)') YDVARBC(JG)%APARAMS(JP)
      ENDIF
    ENDDO
      CLDESC = '('//YDVARBC(JG)%GROUPKEY(1:20)//')'
      IF (LEN_TRIM(YDVARBC(JG)%GROUPKEY)>20) CLDESC(21:21)='>'
    IF (YDVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
     & WRITE(NULOUT,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                 & JG, YDVARBC(JG)%OBSCLASS, CLDESC, YDVARBC(JG)%NCOUNT, CLPRED     
  ENDDO

CASE (2) ! active data, background errors

  WRITE(NULOUT,'(/,a,31x,a)') 'Bias groups:','Background errors:'  
  WRITE(NULOUT,'(a,12x,99a10)') ' varbcix class (groupkey) count', CLPRED
  DO JG = 1, KOBGROUP
    IF (YDVARBC(JG)%NCOUNT>0) THEN
      CLPRED(0:JPMXNPRED) = '   --     '
      DO JP = 1, YDVARBC(JG)%NPARAM
        IP = YDVARBC(JG)%NPREDCS(JP)
        IF (YDVARBC(JG)%BKGERR(JP)>=0) THEN
          WRITE(CLPRED(IP),'(g10.2e1)') YDVARBC(JG)%BKGERR(JP)
        ELSE
          CLPRED(IP) = '  Inf     '
        ENDIF
      ENDDO
      CLDESC = '('//YDVARBC(JG)%GROUPKEY(1:20)//')'
      IF (LEN_TRIM(YDVARBC(JG)%GROUPKEY)>20) CLDESC(21:21)='>'
      IF (YDVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
       & WRITE(NULOUT,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                   & JG, YDVARBC(JG)%OBSCLASS, CLDESC, YDVARBC(JG)%NCOUNT, CLPRED     
    ENDIF
  ENDDO

CASE (3) ! gradients

  WRITE(NULOUT,'(/,a,31x,a)') 'Bias groups:','Gradients:'  
  WRITE(NULOUT,'(a,12x,99a10)') ' varbcix class (groupkey) count', CLPRED
  DO JG = 1, KOBGROUP
    IF (YDVARBC(JG)%NCOUNT>0) THEN
      CLPRED(0:JPMXNPRED) = '   --     '
      DO JP = 1, YDVARBC(JG)%NPARAM
        IP = YDVARBC(JG)%NPREDCS(JP)
        WRITE(CLPRED(IP),'(g10.2e2)') YDVARBC(JG)%AGRAD(JP)
      ENDDO
      CLDESC = '('//YDVARBC(JG)%GROUPKEY(1:20)//')'
      IF (LEN_TRIM(YDVARBC(JG)%GROUPKEY)>20) CLDESC(21:21)='>'
      IF (YDVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
        & WRITE(NULOUT,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                   & JG, YDVARBC(JG)%OBSCLASS, CLDESC, YDVARBC(JG)%NCOUNT, CLPRED     
    ENDIF
  ENDDO

CASE (4) ! gradient reductions

  WRITE(NULOUT,'(/,a,31x,a)') 'Bias groups:','Gradient reductions:'  
  WRITE(NULOUT,'(a,12x,99a10)') ' varbcix class (groupkey) count', CLPRED
  DO JG = 1, KOBGROUP
    IF (YDVARBC(JG)%NCOUNT>0) THEN
      CLPRED(0:JPMXNPRED) = '   --     '
      DO JP = 1, YDVARBC(JG)%NPARAM
        IP = YDVARBC(JG)%NPREDCS(JP)
        IF (YDVARBC(JG)%AGRAD0(JP)/=0.0_JPRB) THEN
          WRITE(CLPRED(IP),'(g10.2e2)') ABS(YDVARBC(JG)%AGRAD(JP)/YDVARBC(JG)%AGRAD0(JP))
        ELSE
          WRITE(CLPRED(IP),'(g10.2e2)') 0.0_JPRB
        ENDIF
      ENDDO
      CLDESC = '('//YDVARBC(JG)%GROUPKEY(1:20)//')'
      IF (LEN_TRIM(YDVARBC(JG)%GROUPKEY)>20) CLDESC(21:21)='>'
      IF (YDVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
        & WRITE(NULOUT,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                   & JG, YDVARBC(JG)%OBSCLASS, CLDESC, YDVARBC(JG)%NCOUNT, CLPRED     
    ENDIF
  ENDDO

CASE (5) ! configuration options (traj)

  WRITE(NULOUT,'(/,a)') 'Bias group options (traj):'  
  DO JG = 1, KOBGROUP
    IF (YDVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
     & WRITE(NULOUT,'(2(a,i0),2(a,es6.1e1),(a,i0),(a,l1))') &
                 & 'varbcix=', JG, &
                 & ' ndata=', YDVARBC(JG)%NCOUNT, &
                 & ' obserr=', YDVARBC(JG)%OBSERR, &
                 & ' dfgdep=', YDVARBC(JG)%DFGDEP, &
                 & ' ncstart=', YDVARBC(JG)%NCSTART

  ENDDO

CASE (6) ! configuration options (min)

  WRITE(NULOUT,'(/,a)') 'Bias group options (min):'  
  DO JG = 1, KOBGROUP
    IF (YDVARBC(JG)%OBSCLASS/='airep' .OR. LLVERBOSE) &
     & WRITE(NULOUT,'(2(a,i0),a,es6.1e1,a,i0,5(a,l1),a,99(l1,x))') &
                 & 'varbcix=', JG, &
                 & ' ndata=', YDVARBC(JG)%NCOUNT, &
                 & ' obserr=', YDVARBC(JG)%OBSERR, &
                 & ' nparam=', YDVARBC(JG)%NPARAM, &
                 & ' lbkgcon=', YDVARBC(JG)%LLBKGCON, &
                 & ' lincr=',   YDVARBC(JG)%LLINCR, &
                 & ' lmaskrs=', YDVARBC(JG)%LLMASKRS, &
                 & ' lmaskcld=', YDVARBC(JG)%LLMASKCLD, &
                 & ' lconst=', YDVARBC(JG)%LLCONST(:)
  ENDDO

END SELECT

IF (.NOT. LLVERBOSE) WRITE(NULOUT,*) 'For AIREP see the VARBC.cycle file'

WRITE(NULOUT,'(a16,I3,X,a1)') '(end varbc table',KTABLE,')'

IF (LHOOK) CALL DR_HOOK('VarBCsetup:print_table',1,ZHOOK_HANDLE)

END SUBROUTINE PRINT_TABLE
!-----------------------------------------------------------------------------

SUBROUTINE COMPILE_STATISTICS(YDVARBC,KOBGROUP)

! Finalise histograms of background departures collected in HOP


TYPE(TYPE_VARBC), INTENT(INOUT) :: YDVARBC(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KOBGROUP

CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (compile_statistics)'

INTEGER(KIND=JPIM) :: I, J, II, IWORK(KOBGROUP*NHSTBINS)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('VarBCsetup:compile_statistics',0,ZHOOK_HANDLE)

! Compile histograms of background departures collected in hop->taskob
! --------------------------------------------------------------------
IF (LSCREEN) THEN
  II = 0
  DO I = 1, KOBGROUP
    DO J = 1, NHSTBINS
      II = II + 1
      IWORK(II)= YDVARBC(I)%NHSTFGDEP(J)
    ENDDO
  ENDDO
  CALL GSTATS(309,0)
  CALL MPL_ALLREDUCE(IWORK,'sum',LDREPROD=.FALSE.,CDSTRING='VARBC_SETUP:COMPILE_STATISTICS')
  CALL GSTATS(309,1)
  II = 0
  DO I = 1, KOBGROUP
    DO J = 1, NHSTBINS
      II = II + 1
      YDVARBC(I)%NHSTFGDEP(J) = IWORK(II)
    ENDDO
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('VarBCsetup:compile_statistics',1,ZHOOK_HANDLE)

END SUBROUTINE COMPILE_STATISTICS
!-----------------------------------------------------------------------------

SUBROUTINE VARBC_COPY_TABLE(YDVARBC, YDVARBC_OUT)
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

  TYPE(TYPE_VARBC), INTENT(IN)  :: YDVARBC(:)
  TYPE(TYPE_VARBC), INTENT(OUT) :: YDVARBC_OUT(:)
  INTEGER(KIND=JPIM) :: ISIZEVARBC,II

  CHARACTER(LEN=*), PARAMETER :: MYNAME = MODNAME//' (varbc_copy_table)'
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('VarBCsetup:varbc_copy_table',0,ZHOOK_HANDLE)

  ISIZEVARBC=SIZE(YDVARBC)
  IF (SIZE(YDVARBC_OUT) /= SIZE(YDVARBC)) THEN
    CALL ABOR1('varbc_copy_table: incompatible size of structures')
  ENDIF

  YDVARBC_OUT(1:ISIZEVARBC)%NPARAM=YDVARBC(1:ISIZEVARBC)%NPARAM
  YDVARBC_OUT(1:ISIZEVARBC)%NCOUNT=YDVARBC(1:ISIZEVARBC)%NCOUNT
  YDVARBC_OUT(1:ISIZEVARBC)%OBSCLASS=YDVARBC(1:ISIZEVARBC)%OBSCLASS
  YDVARBC_OUT(1:ISIZEVARBC)%GROUPKEY=YDVARBC(1:ISIZEVARBC)%GROUPKEY
  YDVARBC_OUT(1:ISIZEVARBC)%DFGDEP=YDVARBC(1:ISIZEVARBC)%DFGDEP

  DO II=1, ISIZEVARBC
    ALLOCATE(YDVARBC_OUT(II)%NPREDCS(SIZE(YDVARBC(II)%NPREDCS)))
    YDVARBC_OUT(II)%NPREDCS(:)=YDVARBC(II)%NPREDCS(:)
    ALLOCATE(YDVARBC_OUT(II)%APARAMS(SIZE(YDVARBC(II)%APARAMS)))
    YDVARBC_OUT(II)%APARAMS(:)=YDVARBC(II)%APARAMS(:)
    ALLOCATE(YDVARBC_OUT(II)%ZPARAMS(SIZE(YDVARBC(II)%ZPARAMS)))
    YDVARBC_OUT(II)%ZPARAMS(:)=YDVARBC(II)%ZPARAMS(:)
    ALLOCATE(YDVARBC_OUT(II)%APARAM0(SIZE(YDVARBC(II)%APARAM0)))
    YDVARBC_OUT(II)%APARAM0(:)=YDVARBC(II)%APARAM0(:)
    ALLOCATE(YDVARBC_OUT(II)%NHSTFGDEP(SIZE(YDVARBC(II)%NHSTFGDEP)))
    YDVARBC_OUT(II)%NHSTFGDEP(:)=YDVARBC(II)%NHSTFGDEP(:)
    YDVARBC_OUT(II)%QCPARMS(1:JPMXNQCPARMS)=YDVARBC(II)%QCPARMS(1:JPMXNQCPARMS)
  ENDDO

IF (LHOOK) CALL DR_HOOK('VarBCsetup:varbc_copy_table',1,ZHOOK_HANDLE)

END SUBROUTINE VARBC_COPY_TABLE
!-----------------------------------------------------------------------------

END MODULE VARBC_SETUP
