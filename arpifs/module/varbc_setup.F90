MODULE VARBC_setup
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
USE parkind1, ONLY : JPIM, JPRB
USE yomhook , ONLY : LHOOK, DR_HOOK
USE yomdimo , ONLY : NOBTOT
USE yomct0  , ONLY : LSCREEN, LIFSTRAJ, CNMEXP
USE yomana  , ONLY : NANDAT, NANTIM
USE yomancs , ONLY : RMDI 
USE yomlun  , ONLY : NULOUT, NULERR, NULNAM, RESERVE_LUN, FREE_LUN
USE yomvar  , ONLY : LREPRO4DVAR
USE yommp0  , ONLY : MYPROC
USE oml_mod , ONLY : OML_MY_THREAD, OML_MAX_THREADS
USE yomdb

USE varbc_pred, ONLY: VARBC_PRED_STATS, JPMXNPRED, MPREDXCNT, &
                    & APREDMEAN, APREDXCOV, &
                    & NMIXBUF_LEN,  NMIXBUF_CNT, NAPREDBUF_LEN, NAPREDBUF_CNT, &
                    & MIXBUF, APREDBUF
USE varbc_rad, ONLY : LBC_RAD, LCOLDSTART_RAD, &
                    & VARBC_RAD_CONFIG, VARBC_RAD_GROUPS,  &
                    & VARBC_RAD_PRED,   VARBC_RAD_VARBCIX, &
                    & VARBC_RAD_MIN,    VARBC_RAD_GROUPDESCR
USE varbc_allsky, ONLY :   &
                    & LBC_ALLSKY, LCOLDSTART_ALLSKY, &
                    & VARBC_ALLSKY_CONFIG, VARBC_ALLSKY_GROUPS,  &
                    & VARBC_ALLSKY_PRED,   VARBC_ALLSKY_VARBCIX, &
                    & VARBC_ALLSKY_MIN,    VARBC_ALLSKY_GROUPDESCR
USE varbc_to3, ONLY : LBC_TO3, LCOLDSTART_TO3, &
                    & VARBC_TO3_CONFIG, VARBC_TO3_GROUPS,  &
                    & VARBC_TO3_PRED,   VARBC_TO3_VARBCIX, &
                    & VARBC_TO3_MIN,    VARBC_TO3_GROUPDESCR
USE varbc_tcwv, ONLY : LBC_TCWV, LCOLDSTART_TCWV, &
                    & VARBC_TCWV_CONFIG, VARBC_TCWV_GROUPS,  &
                    & VARBC_TCWV_PRED,   VARBC_TCWV_VARBCIX, &
                    & VARBC_TCWV_MIN,    VARBC_TCWV_GROUPDESCR
USE varbc_airep, ONLY: LBC_AIREP, LCOLDSTART_AIREP, &
                    & VARBC_AIREP_CONFIG, VARBC_AIREP_GROUPS,  &
                    & VARBC_AIREP_PRED,   VARBC_AIREP_VARBCIX, &
                    & VARBC_AIREP_MIN,    VARBC_AIREP_GROUPDESCR
USE varbc_gbrad, ONLY :   &
                    & LBC_GBRAD, LCOLDSTART_GBRAD, &
                    & VARBC_GBRAD_CONFIG, VARBC_GBRAD_GROUPS,  &
                    & VARBC_GBRAD_PRED,   VARBC_GBRAD_VARBCIX, &
                    & VARBC_GBRAD_MIN,    VARBC_GBRAD_GROUPDESCR
USE varbc_sfcobs, ONLY : LBC_SFCOBS, LCOLDSTART_SFCOBS, &
                    & VARBC_SFCOBS_CONFIG,   VARBC_SFCOBS_GROUPS,    &
                    & VARBC_SFCOBS_PRED,     VARBC_SFCOBS_VARBCIX,   &
                    & VARBC_SFCOBS_MIN,      VARBC_SFCOBS_GROUPDESCR

USE varbc_table, ONLY : NOBGROUP, JPMXNGROUP, JPMXNQCPARMS, &
  & CSTART_ZERO, CSTART_PRESCRIBED, CSTART_MODE

USE mpl_module, ONLY : MPL_ALLREDUCE, MPL_BARRIER
USE ORDER_INDEPENDENT_SUMMATION_MOD , ONLY : ORDER_INDEP_GLOBAL_SUM2

USE MPL_BROADCAST_MOD, ONLY : MPL_BROADCAST

!------------------------------------------------------------------------

IMPLICIT NONE
SAVE

PRIVATE
PUBLIC varbc_setup_traj, varbc_setup_min
PUBLIC varbc_save, varbc_print, varbc_stats, varbc_mode_histogram
PUBLIC varbc_copy_table

PUBLIC yvarbc, nobgroup, nobparam, jpmxnparam, afjpcost 
PUBLIC imaskrs, nhstfgdep_comp, nhstbins, L_NOCYCLINGRUN
PUBLIC type_varbc

INTERFACE varbc_setup_traj
  MODULE PROCEDURE setup_traj
END INTERFACE varbc_setup_traj

INTERFACE varbc_setup_min
  MODULE PROCEDURE setup_min
END INTERFACE varbc_setup_min

INTERFACE varbc_save
  MODULE PROCEDURE dump_table
END INTERFACE varbc_save

INTERFACE varbc_print
  MODULE PROCEDURE print_table
END INTERFACE varbc_print

INTERFACE varbc_stats
  MODULE PROCEDURE compile_statistics
END INTERFACE varbc_stats

INTERFACE varbc_mode_histogram
  MODULE PROCEDURE mode_histogram
END INTERFACE varbc_mode_histogram


CHARACTER(LEN=*),   PARAMETER :: modname    = 'VarBC_setup'

INTEGER(KIND=JPIM), PARAMETER :: jpversion  = 5    ! VarBC version number
INTEGER(KIND=JPIM), PARAMETER :: nhstbins   = 100  ! number of histogram bins
                    !  (must change VarBC version number when changing nhstbins)  

! Table for administration of bias groups
! ---------------------------------------
TYPE type_varbc
  INTEGER(KIND=JPIM)          :: nparam       ! number of bias parameters
  INTEGER(KIND=JPIM)          :: ncount       ! data count
  CHARACTER(LEN=8)            :: obsclass     ! observation class
  CHARACTER(LEN=80)           :: groupkey     ! class-dependent group description
  INTEGER(KIND=JPIM), POINTER :: npredcs(:)   ! list of predictors
  REAL(KIND=JPRB), POINTER    :: aparams(:)   ! bias parameters - latest estimate
  REAL(KIND=JPRB), POINTER    :: zparams(:)   ! bias parameters - prescribed values
  INTEGER(KIND=JPIM)          :: ncstart      ! coldstart option
  LOGICAL                     :: llbkgcon     ! flag for background constraint
  LOGICAL                     :: llmaskrs     ! flag for radiosonde masking
  LOGICAL                     :: llmaskcld    ! flag for cloud-cover masking
  LOGICAL                     :: llmode       ! flag for mode correction
  LOGICAL                     :: llincr       ! flag for incremental solution
  LOGICAL, POINTER            :: llconst(:)   ! flag for constant parameters
  REAL(KIND=JPRB)             :: obserr       ! rms obs error
  REAL(KIND=JPRB), POINTER    :: bkgerr(:)    ! background error std dev
  REAL(KIND=JPRB), POINTER    :: aparam0(:)   ! background parameter values
  REAL(KIND=JPRB), POINTER    :: aparam5(:)   ! trajectory parameter valuess
  REAL(KIND=JPRB), POINTER    :: achgvar(:,:) ! change-of-variable operator
  REAL(KIND=JPRB), POINTER    :: acvarin(:,:) ! inverse change-of-variable
  REAL(KIND=JPRB), POINTER    :: agrad(:)     ! gradient w/r to bias parameters
  REAL(KIND=JPRB), POINTER    :: agrad0(:)    ! initial gradient w/r to bias parameters
  INTEGER(KIND=JPIM), POINTER :: nhstfgdep(:) ! histogram of background departures
  REAL(KIND=JPRB)             :: dfgdep       ! histogram range
  REAL(KIND=JPRB)             :: qcparms(jpmxnqcparms)   ! QC parameters
END TYPE type_varbc

TYPE(type_varbc), ALLOCATABLE :: yvarbc(:)

CHARACTER(LEN=*),   PARAMETER :: cdfname = 'VARBC.cycle'  ! file name for cycling
 
INTEGER(KIND=JPIM), PARAMETER :: jpmxnparam = jpmxnpred+1 ! max number of parameters per group

CHARACTER(LEN=80), ALLOCATABLE :: ckeys(:)

INTEGER(KIND=JPIM) :: nobparam   ! total number of bias parameters

REAL(KIND=JPRB)    :: afjpcost = 0.0_JPRB  ! initial contribution to cost function

INTEGER(KIND=JPIM) :: imaskrs(360,181) ! Radio-sonde Mask (0/1)

! Arrays for parallel summation
! -----------------------------
INTEGER(KIND=JPIM), ALLOCATABLE :: nhstfgdep_comp(:,:,:) ! nhstfgdep partial sum

!-----------------------------------------------------------------------
! Namelist parameters
!-----------------------------------------------------------------------
LOGICAL            :: lcoldstart   ! Coldstart on all groups
LOGICAL            :: lbgconstr    ! Use background constraint for bias parameters
INTEGER(KIND=JPIM) :: nbgstdv      ! Bkg error std dev in terms of eqv no of obs
LOGICAL            :: lconstant    ! Constant VarBC switch 
LOGICAL            :: lmaskrs      ! Radio-sonde mask switch
LOGICAL            :: lmode        ! Mode (not mean) correction switch
LOGICAL            :: lincr        ! Incremental solution for VarBC parameters
                                   ! (i.e in 2nd and later minimisation we start
                                   ! from the latest estimates of the bias
                                   ! parameters). If false, we start from the
                                   ! background bias parameters.
LOGICAL            :: lcleantable  ! Remove groups during screening if zero data 
LOGICAL            :: L_NOCYCLINGRUN ! .T. rejects data instead of monitoring them

NAMELIST /NAMVARBC/ lcoldstart, &
                  & lbgconstr, nbgstdv, &
                  & lconstant, lmaskrs, lmode, lincr, &
                  & lcleantable, L_NOCYCLINGRUN
!-----------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

! ========
CONTAINS
! ========

SUBROUTINE setup_traj(cdfilename)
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
!------------------------------------------------------------------------------------
CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: cdfilename
INTEGER(KIND=JPIM) :: jg, ios
CHARACTER(LEN=*), PARAMETER :: myname = modname//' (setup_traj)'

REAL(KIND=JPRB) :: zhook_handle

IF (lhook) CALL dr_hook('VarBC_setup:setup_traj',0,zhook_handle)

CALL GSTATS(1978,0)

WRITE(nulout,'(/,a)') myname//': Setting up variational bias correction (VarBC)'

ALLOCATE(mpredxcnt(0:jpmxnpred,0:jpmxnpred,1:jpmxngroup))
ALLOCATE(apredmean(0:jpmxnpred,1:jpmxngroup))
ALLOCATE(apredxcov(0:jpmxnpred,0:jpmxnpred,1:jpmxngroup))

IF (PRESENT(cdfilename)) THEN
  CALL load_table(cdfilename)
ELSE
  ! Configure class modules
  ! ----------------------- 
  CALL varbc_rad_config
  IF (.NOT. lbc_rad) &
    & WRITE(NULOUT,'(/,a)') myname//': VarBC switched OFF for data in class rad'

  CALL varbc_allsky_config
  IF (.NOT. lbc_allsky) &
    & WRITE(NULOUT,'(/,a)') myname//': VarBC switched OFF for data in class allsky'

  CALL varbc_to3_config
  IF (.NOT. lbc_to3) &
    & WRITE(NULOUT,'(/,a)') myname//': VarBC switched OFF for data in class to3'

  CALL varbc_tcwv_config
  IF (.NOT. lbc_tcwv) &
    & WRITE(NULOUT,'(/,a)') myname//': VarBC switched OFF for data in class tcwv'

  CALL varbc_airep_config
  IF (.NOT. lbc_airep) &
    & WRITE(NULOUT,'(/,a)') myname//': VarBC switched OFF for data in class airep'

  CALL varbc_gbrad_config
  IF (.NOT. lbc_gbrad) &
    & WRITE(NULOUT,'(/,a)') myname//': VarBC switched OFF for data in class gbrad'

  CALL varbc_sfcobs_config
  IF (.NOT. lbc_sfcobs) &
    & WRITE(NULOUT,'(/,a)') myname//': VarBC switched OFF for data in class sfcobs'

  ! Load table with cycled group definitions and parameter info
  ! -----------------------------------------------------------
  CALL load_table

  ! Set up VarBC groups and predictors
  ! ----------------------------------
  CALL setup_groups
ENDIF



IF (LSCREEN) THEN

! Set group index in ODB
! ----------------------
  CALL set_varbcix

! Cold start where needed
! ----------------------
  CALL coldstart

! Set background parameters
! -------------------------
  DO jg = 1, nobgroup
    yvarbc(jg)%aparam0 = yvarbc(jg)%aparams
  ENDDO

ENDIF

IF (nobgroup==0) THEN
  WRITE(nulout,'(/,a)') myname//': Nothing else to do.'
  CALL GSTATS(1978,1)
  IF (lhook) CALL dr_hook('VarBC_setup:setup_traj',1,zhook_handle)
  RETURN
ENDIF

! Get data counts and other group statistics from ODB
! ---------------------------------------------------
IF (.NOT.PRESENT(cdfilename)) CALL data_stats

! Trajectory = latest estimate
! ----------------------------
DO jg = 1, nobgroup
  ALLOCATE(yvarbc(jg)%aparam5(yvarbc(jg)%nparam))
  yvarbc(jg)%aparam5 = yvarbc(jg)%aparams
ENDDO

! Reset fg-departure histograms
! -----------------------------
IF (LSCREEN) THEN
  DO jg = 1, nobgroup
    yvarbc(jg)%nhstfgdep(1:nhstbins) = 0
  ENDDO 
ENDIF

! Reset predictor statistics 
! --------------------------
IF (lifstraj) THEN
  mpredxcnt(0:jpmxnpred,0:jpmxnpred,1:nobgroup) = 0
  apredmean(0:jpmxnpred,1:nobgroup)             = 0.0_JPRB
  apredxcov(0:jpmxnpred,0:jpmxnpred,1:nobgroup) = 0.0_JPRB
ENDIF

! Allocate buffers for computing reprocible statistics
! ----------------------------------------------------
IF (lifstraj .AND. lrepro4dvar) THEN
  !
  ! 300 = estimated average of body entries per observation 
  !
  nmixbuf_len = nobtot*(2+300)
  napredbuf_len = nobtot*jpmxnparam
  ALLOCATE(mixbuf(nmixbuf_len))
  ALLOCATE(apredbuf(napredbuf_len))
  nmixbuf_cnt = 0
  napredbuf_cnt = 0
ENDIF

! Print the tables
! ----------------
CALL print_table(0,ldverbose=.true.)
CALL print_table(1,ldverbose=.true.)
CALL print_table(5)

CALL GSTATS(1978,1)

IF (lhook) CALL dr_hook('VarBC_setup:setup_traj',1,zhook_handle)

END SUBROUTINE setup_traj

!-----------------------------------------------------------------------------
SUBROUTINE setup_groups

! 0. on entry:
!    - table from previous cycle has been loaded in yvarbc
!    - class modules have been initialised
! 1. initialise this module 
! 2. find VarBC data groups in ODB
! 3. append new groups to the table, with nparam=0
! 4. check entire table for modifications


INTEGER(KIND=JPIM) :: inparam, incstart
INTEGER(KIND=JPIM) :: ig, jg, ip
LOGICAL            :: llmodify, llreset, llmode
INTEGER(KIND=JPIM) :: jgkeep(jpmxngroup) 
INTEGER(KIND=JPIM) :: ipredcs(jpmxnparam), ipredcs_c(jpmxnparam)
REAL(KIND=JPRB)    :: zparams(jpmxnparam)
REAL(KIND=JPRB)    :: zdfgdep
REAL(KIND=JPRB)    :: zqcparms(jpmxnqcparms)

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (setup_groups)'

REAL(KIND=JPRB) :: zhook_handle

IF (lhook) CALL dr_hook('VarBCsetup:setup_groups',0,zhook_handle)

WRITE(nulout,'(/,a)') myname//': Defining groups'

! Default settings:
! ----------------
lcoldstart = .false. ! Do not force a coldstart  
lcleantable = .false. ! Do not remove items from table when no data 
L_NOCYCLINGRUN = .FALSE. ! Monitor EXPERIMENTAL data

! Read namelist parameters for settings applying to all groups:
! ------------------------------------------------------------
WRITE(nulout,'(a)') myname//': Reading namelist NAMVARBC, first iteration'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

IF (LSCREEN) THEN

! Force coldstart on all data (UNUSUAL)
! ---------------------------
  IF (lcoldstart) THEN  ! Ignore the cycled table
    nobgroup = 0
    nobparam = 0
    WRITE(nulout,'(a)') myname//': Forced cold start: Building new group table'
  ENDIF

! Clean the table
! ---------------
  ig = 0
  DO jg = 1, nobgroup
    IF (yvarbc(jg)%obsclass=='none') THEN
      WRITE(nulout,'(a,i0,a)') myname//': Marking group ', jg, &
     &                       ' for deletion (class=none)'
    ELSEIF (lcleantable .AND. yvarbc(jg)%ncount==0) THEN  
      WRITE(nulout,'(a,i0,a)') myname//': Marking group ', jg, &
     &                       ' for deletion (ncount=0)'
    ELSE
      ig = ig + 1
      jgkeep(ig) = jg
    ENDIF
  ENDDO
  IF (ig/=nobgroup) THEN
    nobgroup = ig
    CALL compress_table (jgkeep)
  ENDIF

! Add new data groups present in ODB
! ----------------------------------
  ALLOCATE(ckeys(jpmxngroup))

  IF (LBC_RAD) THEN
    CALL varbc_rad_groups (ckeys, ig)
    CALL add_groups ('rad', ckeys, ig)
  ENDIF
  IF (LBC_ALLSKY) THEN
    CALL varbc_allsky_groups (ckeys, ig)
    CALL add_groups ('allsky', ckeys, ig)
  ENDIF
  IF (LBC_TO3) THEN
    CALL varbc_to3_groups (ckeys, ig)
    CALL add_groups ('to3', ckeys, ig)
  ENDIF
  IF (LBC_TCWV) THEN
    CALL varbc_tcwv_groups (ckeys, ig)
    CALL add_groups ('tcwv', ckeys, ig)
  ENDIF
  IF (LBC_AIREP) THEN
    CALL varbc_airep_groups (ckeys, ig)
    CALL add_groups ('airep', ckeys, ig)
  ENDIF
  IF (LBC_GBRAD) THEN
    CALL varbc_gbrad_groups (ckeys, ig)
    CALL add_groups ('gbrad', ckeys, ig)
  ENDIF
  IF (LBC_SFCOBS) THEN
    CALL varbc_sfcobs_groups (ckeys, ig)
    CALL add_groups ('sfcobs', ckeys, ig)
  ENDIF

  DEALLOCATE(ckeys)

ENDIF

! Check all groups in the table; modify or delete any groups that
! are inconsistent with the current bias group definitions
! ---------------------------------------------------------------
IF (nobgroup>0) THEN

  WRITE(nulout,'(a)') myname//': Checking existing group tables'
! WRITE(nulout,'('' LBC_AIREP= '',L1)') LBC_AIREP
  
  ig = 0   
  DO jg = 1, nobgroup
!   WRITE(nulout,'('' jg= '',i10,x,a)') jg,yvarbc(jg)%obsclass
    llmode = .false.

!   Get the a-priori predictor information for this group.

    IF     (LBC_RAD .AND. yvarbc(jg)%obsclass=='rad') THEN

      CALL varbc_rad_pred ( yvarbc(jg)%groupkey, inparam, &
                          & ipredcs, zparams, llreset, llmode, incstart, zdfgdep, zqcparms )      

    ELSEIF (LBC_ALLSKY .AND. yvarbc(jg)%obsclass=='allsky') THEN

      CALL varbc_allsky_pred ( yvarbc(jg)%groupkey, inparam, &
                          & ipredcs, zparams, llreset, incstart, zdfgdep, zqcparms )

    ELSEIF (LBC_TO3 .AND. yvarbc(jg)%obsclass=='to3') THEN

      CALL varbc_to3_pred ( yvarbc(jg)%groupkey, inparam, &
                          & ipredcs, zparams, llreset, incstart, zdfgdep, zqcparms )

    ELSEIF (LBC_TCWV .AND. yvarbc(jg)%obsclass=='tcwv') THEN

      CALL varbc_tcwv_pred ( yvarbc(jg)%groupkey, inparam, &
                          & ipredcs, zparams, llreset, incstart, zdfgdep, zqcparms )

    ELSEIF (LBC_AIREP .AND. yvarbc(jg)%obsclass=='airep') THEN

      CALL varbc_airep_pred ( yvarbc(jg)%groupkey, inparam, &
                          & ipredcs, zparams, llreset, incstart, zdfgdep, zqcparms )
    ELSEIF (LBC_GBRAD .AND. yvarbc(jg)%obsclass=='gbrad') THEN

      CALL varbc_gbrad_pred ( yvarbc(jg)%groupkey, inparam, &
                            & ipredcs, zparams, llreset, incstart, zdfgdep, zqcparms )

    ELSEIF (LBC_SFCOBS .AND. yvarbc(jg)%obsclass=='sfcobs') THEN

      CALL varbc_sfcobs_pred ( yvarbc(jg)%groupkey, inparam, &
                          & ipredcs, zparams, llreset, incstart, zdfgdep, zqcparms )

    ELSE

      inparam = 0        ! Triggers deletion from the table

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
  
    IF (inparam>0) THEN 

      ig = ig + 1
      jgkeep(ig) = jg
      yvarbc(jg)%llmode  = llmode
      yvarbc(jg)%ncstart = incstart
      yvarbc(jg)%dfgdep  = zdfgdep
      yvarbc(jg)%qcparms(1:jpmxnqcparms) = zqcparms(1:jpmxnqcparms)

!     Modify if the predictor selection has changed

      llmodify = (llreset .OR. inparam/=yvarbc(jg)%nparam)
      IF (.NOT. llmodify) THEN
        ipredcs_c(1:yvarbc(jg)%nparam) = yvarbc(jg)%npredcs
        DO ip = 1, inparam
          llmodify = (llmodify .OR. (ipredcs(ip)/=ipredcs_c(ip)))
        ENDDO
      ENDIF

      IF (llmodify) THEN
        WRITE(nulout,'(a,i0,a)') myname//': Modifying group ', jg, &
                 & ' (class '//TRIM(yvarbc(jg)%obsclass)//', key '//TRIM(yvarbc(jg)%groupkey)//')'
        CALL modify (jg, inparam, ipredcs, zparams, llreset)
      ENDIF

    ELSE

      WRITE(nulout,'(a,i0,a)') myname//': Marking for deletion group ', jg, &
                 & ' (class '//TRIM(yvarbc(jg)%obsclass)//', key '//TRIM(yvarbc(jg)%groupkey)//')'

    ENDIF

  ENDDO

! If there are any groups to delete, then push the table entries

  IF (ig/=nobgroup) THEN
    nobgroup = ig
    CALL compress_table (jgkeep)
  ENDIF

ENDIF

! Read namelist parameters to override settings applying to individual groups:
! ---------------------------------------------------------------------------
WRITE(nulout,'(a)') myname//': Reading namelist NAMVARBC, second iteration'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

WRITE(nulout,'(a,i6)') myname//': Total number of bias groups = ', nobgroup
WRITE(nulout,'(a,i6)') myname//': Total number of parameters  = ', nobparam

IF (lhook) CALL dr_hook('VarBCsetup:setup_groups',1,zhook_handle)

END SUBROUTINE setup_groups
!-----------------------------------------------------------------------------

SUBROUTINE add_groups (cdclass, cdkeys, kng)

! Add groups to the table if not already there

INTEGER(KIND=JPIM), INTENT(IN) :: kng
CHARACTER(LEN=*),   INTENT(IN) :: cdclass, cdkeys(:)

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (add_groups)'

INTEGER(KIND=JPIM) :: in, ig, jg
LOGICAL            :: llnew
REAL(KIND=JPRB)    :: zhook_handle

IF (lhook) CALL dr_hook('VarBCsetup:add_groups',0,zhook_handle)

IF (kng>0) THEN

  in = nobgroup
  DO ig = 1, kng  
    llnew = .true. 
    DO jg = 1, nobgroup    ! see if this group is already in the table
      IF (yvarbc(jg)%obsclass /= cdclass) CYCLE
      IF (yvarbc(jg)%groupkey == cdkeys(ig)) THEN
        llnew = .false.
        EXIT
      ENDIF
    ENDDO
    IF (llnew) THEN
      in = in + 1
      IF (in>size(yvarbc)) &
      & CALL ABOR1(myname//': Insufficient allocation - increase jpmxngroup')
      WRITE(nulout,'(a,i0,a)') myname//': Adding group ', in, &
                 & ' (class '//TRIM(cdclass)//', key '//TRIM(cdkeys(ig))//')'

      yvarbc(in)%obsclass  = cdclass    ! class for this group
      yvarbc(in)%groupkey  = cdkeys(ig)
      yvarbc(in)%nparam    = 0          ! this will trigger new predictor settings   
      yvarbc(in)%ncount    = 0          !     
      ALLOCATE(yvarbc(in)%nhstfgdep(nhstbins)) 
      yvarbc(in)%nhstfgdep = 0          ! histogram of bkg departures
    
    ENDIF
  ENDDO

  IF (in > nobgroup) THEN
    WRITE(nulout,'(a,i6,a)') myname//': Added ', in-nobgroup, &
                                      & ' groups in class '//TRIM(cdclass) 
    nobgroup = in
  ENDIF

ENDIF

IF (lhook) CALL dr_hook('VarBCsetup:add_groups',1,zhook_handle)

END SUBROUTINE add_groups
!-----------------------------------------------------------------------------

SUBROUTINE modify (kgroup, kparam, kpredcs, pparams, ldreset)

! Modify predictors and parameter values for group kgroup in yvarbc.
! This also includes new groups (if yvarbc(jg)%nparam==0) and
! resetting parameters in existing groups (if ldreset=.true.)
 
INTEGER(KIND=JPIM), INTENT(IN) :: kgroup
INTEGER(KIND=JPIM), INTENT(IN) :: kparam
INTEGER(KIND=JPIM), INTENT(IN) :: kpredcs(jpmxnparam)
REAL(KIND=JPRB)   , INTENT(IN) :: pparams(jpmxnparam)
LOGICAL           , INTENT(IN) :: ldreset

INTEGER(KIND=JPIM) :: jg, ip, jp, inparam_c 
LOGICAL            :: llnew
INTEGER(KIND=JPIM) :: ipredcs_c(jpmxnparam)
REAL(KIND=JPRB)    :: zparams_c(jpmxnparam)

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (modify)'

REAL(KIND=JPRB) :: zhook_handle

IF (lhook) CALL dr_hook('VarBCsetup:modify',0,zhook_handle)

! Reallocate arrays if necessary
! ------------------------------
jg = kgroup
inparam_c = yvarbc(jg)%nparam
llnew = (inparam_c==0)
ipredcs_c(1:inparam_c) = yvarbc(jg)%npredcs
zparams_c(1:inparam_c) = yvarbc(jg)%aparams
IF (kparam/=inparam_c) THEN ! reallocate arrays
  IF (.NOT. llnew) THEN ! save and deallocate
    DEALLOCATE(yvarbc(jg)%npredcs) 
    DEALLOCATE(yvarbc(jg)%aparams) 
    DEALLOCATE(yvarbc(jg)%aparam0) 
  ENDIF
  yvarbc(jg)%nparam = kparam
  ALLOCATE(yvarbc(jg)%npredcs(kparam))
  ALLOCATE(yvarbc(jg)%aparams(kparam))
  ALLOCATE(yvarbc(jg)%aparam0(kparam))
  nobparam = nobparam + kparam - inparam_c  ! update the total parameter count
ENDIF

! Set the list of predictors and parameter values
! -----------------------------------------------
yvarbc(jg)%npredcs(1:kparam) = kpredcs(1:kparam)

IF (llnew .or. ldreset) THEN    ! Set to a priori parameter values where available
 
  yvarbc(jg)%aparams(1:kparam) = pparams(1:kparam)   

ELSE               ! Existing group: Use cycled parameter values where predictors match

  yvarbc(jg)%aparams = 0.0_JPRB   
  DO ip = 1, kparam
    DO jp = 1, inparam_c
      IF (kpredcs(ip)==ipredcs_c(jp)) yvarbc(jg)%aparams(ip) = zparams_c(jp)
    ENDDO
  ENDDO

ENDIF

IF (lhook) CALL dr_hook('VarBCsetup:modify',1,zhook_handle)

END SUBROUTINE modify
!-----------------------------------------------------------------------------

SUBROUTINE coldstart

INTEGER(KIND=JPIM) :: ix, ib(1)
REAL(KIND=JPRB)    :: zhook_handle, zm

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (coldstart)'

IF (lhook) CALL dr_hook('VarBCsetup:coldstart',0,zhook_handle)

DO ix = 1, nobgroup

! Cold start (or restart) is triggered by RMDI parameter values
! -------------------------------------------------------------

  IF ((yvarbc(ix)%obsclass=='rad'    .AND. lcoldstart_rad   ) .or. &
   &  (yvarbc(ix)%obsclass=='to3'    .AND. lcoldstart_to3   ) .or. &
   &  (yvarbc(ix)%obsclass=='tcwv  ' .AND. lcoldstart_tcwv  ) .or. &
   &  (yvarbc(ix)%obsclass=='allsky' .AND. lcoldstart_allsky) .or. &
   &  (yvarbc(ix)%obsclass=='airep'  .AND. lcoldstart_airep ) .or. &
   &  (yvarbc(ix)%obsclass=='gbrad'  .AND. lcoldstart_gbrad ) .or. &
   &  (yvarbc(ix)%obsclass=='sfcobs' .AND. lcoldstart_sfcobs)) THEN
     yvarbc(ix)%aparams=RMDI
  ENDIF

  IF (.NOT. (ANY(yvarbc(ix)%aparams==RMDI)) ) CYCLE 

! Several options:
! ---------------
  IF (yvarbc(ix)%ncstart==CSTART_ZERO) THEN

!   Initialise to zero
!   ------------------
    yvarbc(ix)%aparams = 0.0_JPRB
    WRITE(nulout,'(a,i0,a)') myname//': Bias parameters set to zero for group ', ix, &
                 & ' (class '//TRIM(yvarbc(ix)%obsclass)//', key '//TRIM(yvarbc(ix)%groupkey)//')'

  ELSEIF (yvarbc(ix)%ncstart==CSTART_PRESCRIBED) THEN

    yvarbc(ix)%aparams = yvarbc(ix)%zparams
    WRITE(nulout,'(a,i0,a)') myname//': Bias parameters set to prescribed values for group ', ix, &
                 & ' (class '//TRIM(yvarbc(ix)%obsclass)//', key '//TRIM(yvarbc(ix)%groupkey)//')'

  ELSEIF (yvarbc(ix)%ncstart==CSTART_MODE) THEN
  
!   Use the mode of the first-guess departures if possible 
!   ------------------------------------------------------     
    IF (SUM(yvarbc(ix)%nhstfgdep(:))>0) THEN ! Histogram of uncorrected departures is defined

      yvarbc(ix)%aparams(:) = 0.0_JPRB

      IF (yvarbc(ix)%npredcs(1)==0) THEN   ! Only makes sense for p0 (constant)
        ib = MAXLOC(yvarbc(ix)%nhstfgdep(:))       
        zm = yvarbc(ix)%dfgdep * (REAL(ib(1))/REAL(nhstbins) - 0.5_JPRB)       
        yvarbc(ix)%aparams(1:1) = zm
        WRITE(nulout,'(a,g10.2e2,a,i0,a)') &
      & myname//': Bias parameters set to mode = ', zm,' for group ', ix, &
                 & ' (class '//TRIM(yvarbc(ix)%obsclass)//', key '//TRIM(yvarbc(ix)%groupkey)//')'
        WRITE(nulout,'(a,i0,a)') &
      & myname//': Using the mode of uncorrected departures to initialise group ', ix, &
                 & ' (class '//TRIM(yvarbc(ix)%obsclass)//', key '//TRIM(yvarbc(ix)%groupkey)//')'
      ELSE
        WRITE(nulout,'(a,i0,a)') myname//': Bias parameters set to zero for group ', ix, &
                 & ' (class '//TRIM(yvarbc(ix)%obsclass)//', key '//TRIM(yvarbc(ix)%groupkey)//')'
      ENDIF  
      
    ELSE
      yvarbc(ix)%aparams(:) = RMDI
    ENDIF    
    
  ENDIF

! quality control
! ---------------
  IF (ABS(SUM(yvarbc(ix)%aparams))>=yvarbc(ix)%qcparms(1)) THEN 
    yvarbc(ix)%aparams = RMDI
    WRITE(nulout,'(a,i0,a)') myname//': Bias parameters set to RMDI for group ', ix, &
                 & ' (class '//TRIM(yvarbc(ix)%obsclass)//', key '//TRIM(yvarbc(ix)%groupkey)//')'
  ELSEIF (ABS(SUM(yvarbc(ix)%aparams))>yvarbc(ix)%qcparms(2)) THEN
    yvarbc(ix)%aparams = 0.0_JPRB
    WRITE(nulout,'(a,i0,a)') myname//': Bias parameters set to zero for group ', ix, &
                 & ' (class '//TRIM(yvarbc(ix)%obsclass)//', key '//TRIM(yvarbc(ix)%groupkey)//')'
  ENDIF
          
  yvarbc(ix)%aparam0 = yvarbc(ix)%aparams

ENDDO

IF (lhook) CALL dr_hook('VarBCsetup:coldstart',1,zhook_handle)

END SUBROUTINE coldstart   
!-----------------------------------------------------------------------------

SUBROUTINE compress_table (kgkeep)

INTEGER(KIND=JPIM), INTENT(IN) :: kgkeep(jpmxngroup) 

INTEGER(KIND=JPIM) :: ig, jg, inparam

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (compress_table)'

REAL(KIND=JPRB) :: zhook_handle

IF (lhook) CALL dr_hook('VarBCsetup:compress_table',0,zhook_handle)

nobparam = 0
DO ig = 1, nobgroup
  jg = kgkeep(ig)
  IF (jg/=ig) THEN
    yvarbc(ig)%obsclass  = yvarbc(jg)%obsclass 
    yvarbc(ig)%groupkey  = yvarbc(jg)%groupkey
    yvarbc(ig)%ncount    = yvarbc(jg)%ncount
    yvarbc(ig)%ncstart   = yvarbc(jg)%ncstart
    yvarbc(ig)%nhstfgdep = yvarbc(jg)%nhstfgdep
    yvarbc(ig)%dfgdep    = yvarbc(jg)%dfgdep
    yvarbc(ig)%qcparms(1:jpmxnqcparms) = yvarbc(jg)%qcparms(1:jpmxnqcparms)
    IF (yvarbc(ig)%nparam/=yvarbc(jg)%nparam) THEN
      DEALLOCATE(yvarbc(ig)%npredcs) 
      DEALLOCATE(yvarbc(ig)%aparams) 
      DEALLOCATE(yvarbc(ig)%aparam0) 
      inparam = yvarbc(jg)%nparam  
      yvarbc(ig)%nparam = inparam 
      ALLOCATE(yvarbc(ig)%npredcs(inparam))
      ALLOCATE(yvarbc(ig)%aparams(inparam))
      ALLOCATE(yvarbc(ig)%aparam0(inparam))
    ENDIF
    yvarbc(ig)%npredcs = yvarbc(jg)%npredcs
    yvarbc(ig)%aparams = yvarbc(jg)%aparams
    yvarbc(ig)%aparam0 = yvarbc(jg)%aparams
  ENDIF
  nobparam = nobparam + yvarbc(ig)%nparam
ENDDO

IF (lhook) CALL dr_hook('VarBCsetup:compress_table',1,zhook_handle)

END SUBROUTINE compress_table
!-----------------------------------------------------------------------------

SUBROUTINE setup_min (kparam)   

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

INTEGER(KIND=JPIM), INTENT(OUT) :: kparam

INTEGER(KIND=JPIM) :: incount, inparam
INTEGER(KIND=JPIM) :: i, j, ix, jp, ip, info(1) 
REAL(KIND=JPRB)    :: zhook_handle

INTEGER(KIND=JPIM) :: inbkg(jpmxngroup)

REAL(KIND=JPRB)    :: zhessian(jpmxnparam,jpmxnparam)
REAL(KIND=JPRB)    :: zeignvec(jpmxnparam,jpmxnparam)
REAL(KIND=JPRB)    :: zeignval(jpmxnparam)
REAL(KIND=JPRB)    :: zsubdiag(jpmxnparam-1), ztau(jpmxnparam-1) 
REAL(KIND=JPRB)    :: zwork(jpmxnparam*jpmxnparam)

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (setup_min)'

IF (lhook) CALL dr_hook('VarBCsetup:setup_min',0,zhook_handle)

CALL GSTATS(1979,0)

WRITE(nulout,'(/,a)') myname//': Setting up for minimisation'

! Default settings:
! ----------------
lbgconstr  = .true.  ! Use background constraint for parameter values
nbgstdv    =  10000  ! Equivalent obs count for bkg constraint
lconstant  = .false. ! Do not keep varbc parameters constant
lmaskrs    = .false. ! Do not use radiosonde mask
lmode      = .false. ! Do not correct the mode
lincr      = .false. ! Do not use the latest parameters estimate

! Read namelist parameters for default settings:
! ---------------------------------------------
WRITE(nulout,'(2a)') myname//': Reading namelist NAMVARBC for ', &
                    & 'minimisation options'
CALL posnam(nulnam,'NAMVARBC')
READ(nulnam,NAMVARBC)

! Configure class modules
! ----------------------- 
CALL varbc_rad_config
CALL varbc_allsky_config
CALL varbc_to3_config
CALL varbc_tcwv_config
CALL varbc_airep_config
CALL varbc_gbrad_config
CALL varbc_sfcobs_config

! Load table with cycled group definitions and parameter info
! -----------------------------------------------------------
CALL load_table 
kparam = nobparam                      

! Get data counts and rms(obs error stdv) from ODB
! ------------------------------------------------
CALL data_stats

! Collect settings in main varbc table
! ------------------------------------
DO ix = 1, nobgroup

! Default settings

  inbkg(ix) = nbgstdv  ! used for defining bkg error std dev, below
  yvarbc(ix)%llbkgcon  = lbgconstr
  yvarbc(ix)%llmaskrs  = lmaskrs
  yvarbc(ix)%llmaskcld = .false.
  yvarbc(ix)%llmode    = lmode
  yvarbc(ix)%llincr    = lincr
  ALLOCATE(yvarbc(ix)%llconst(1:yvarbc(ix)%nparam))
  ALLOCATE(yvarbc(ix)%aparam5(1:yvarbc(ix)%nparam))
  yvarbc(ix)%llconst(:) = lconstant
  yvarbc(ix)%aparam5(:) = yvarbc(ix)%aparams(:)

! Override with class-dependent settings
! -----------------------------------------
  IF     (yvarbc(ix)%obsclass=='rad'   ) THEN
        
    CALL varbc_rad_min (yvarbc(ix)%groupkey, yvarbc(ix)%nparam, &
                      & yvarbc(ix)%llconst, inbkg(ix), yvarbc(ix)%llmaskrs, &
                      & yvarbc(ix)%llmode, yvarbc(ix)%llincr, yvarbc(ix)%dfgdep, &
                      & yvarbc(ix)%llmaskcld )

  ELSEIF (yvarbc(ix)%obsclass=='allsky') THEN

    CALL varbc_allsky_min (yvarbc(ix)%groupkey, yvarbc(ix)%nparam, &
                      & yvarbc(ix)%llconst, inbkg(ix), yvarbc(ix)%llmaskrs, &
                      & yvarbc(ix)%llmode, yvarbc(ix)%dfgdep )

  ELSEIF (yvarbc(ix)%obsclass=='to3'   ) THEN

    CALL varbc_to3_min (yvarbc(ix)%groupkey, yvarbc(ix)%nparam, &
                      & inbkg(ix), yvarbc(ix)%dfgdep)

  ELSEIF (yvarbc(ix)%obsclass=='tcwv'  ) THEN

    CALL varbc_tcwv_min (yvarbc(ix)%groupkey, yvarbc(ix)%nparam, &
                      & inbkg(ix), yvarbc(ix)%dfgdep)

  ELSEIF (yvarbc(ix)%obsclass=='airep'  ) THEN

    CALL varbc_airep_min (yvarbc(ix)%groupkey, yvarbc(ix)%nparam, &
                      & inbkg(ix), yvarbc(ix)%dfgdep)

  ELSEIF (yvarbc(ix)%obsclass=='gbrad'  ) THEN

    CALL varbc_gbrad_min (yvarbc(ix)%groupkey, yvarbc(ix)%nparam, &
                        & yvarbc(ix)%llconst, inbkg(ix), &
                        & yvarbc(ix)%llmode, yvarbc(ix)%dfgdep)

  ELSEIF (yvarbc(ix)%obsclass=='sfcobs'    ) THEN

    CALL varbc_sfcobs_min  (yvarbc(ix)%groupkey, yvarbc(ix)%nparam, &
                          & yvarbc(ix)%ncount, inbkg(ix), yvarbc(ix)%dfgdep)

  ELSE

    CALL ABOR1(myname//': unsupported class.')

  ENDIF

  IF (inbkg(ix)<0) yvarbc(ix)%llbkgcon = .false.  ! no background constraint

! Override from NAMVARBC to keep all parameters constant:
! ------------------------------------------------------
  IF (lconstant) yvarbc(ix)%llconst(:) = .true.
        
ENDDO

! Load radiosonde mask if needed
! ------------------------------
imaskrs(:,:)  =  0
DO ix = 1, nobgroup
  IF (yvarbc(ix)%llmaskrs) THEN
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
DO ix = 1, nobgroup
  inparam = yvarbc(ix)%nparam
  incount = yvarbc(ix)%ncount

  ALLOCATE(yvarbc(ix)%bkgerr(inparam))
  ALLOCATE(yvarbc(ix)%achgvar(inparam,inparam))
  ALLOCATE(yvarbc(ix)%acvarin(inparam,inparam))

! Initialize (1st and final) gradients w/r to the bias parameters
! ---------------------------------------------------------------
  ALLOCATE(yvarbc(ix)%agrad0(inparam))
  ALLOCATE(yvarbc(ix)%agrad(inparam))
  yvarbc(ix)%agrad0(:) = 0.0_JPRB
  yvarbc(ix)%agrad(:)  = 0.0_JPRB

! Set the background error, based on equivalent number of observations
! --------------------------------------------------------------------
  IF (inbkg(ix)>0) THEN
    yvarbc(ix)%bkgerr(1:inparam) = yvarbc(ix)%obserr/SQRT(REAL(inbkg(ix)))
  ELSE
    yvarbc(ix)%llbkgcon  = .false.
    yvarbc(ix)%bkgerr(1:inparam) = -1.0_JPRB
  ENDIF

  IF (incount==0) THEN ! this parameter group is not active in minimisation;
                       ! use the identity for change-of-variable routines
    yvarbc(ix)%llbkgcon = .false.
    yvarbc(ix)%achgvar = 0.0_JPRB
    yvarbc(ix)%acvarin = 0.0_JPRB
    DO ip = 1, inparam
      yvarbc(ix)%achgvar(ip,ip) = 1.0_JPRB
      yvarbc(ix)%acvarin(ip,ip) = 1.0_JPRB
    ENDDO

  ELSE  ! this parameter group is active
  
! Approximate the Hessian for this group, based on predictor 
! statistics collected in the previous trajectory run
! ----------------------------------------------------------
    DO ip = 1, inparam
      i = yvarbc(ix)%npredcs(ip)
      DO jp = ip, inparam
        j = yvarbc(ix)%npredcs(jp)
        zhessian(ip,jp) = (incount/yvarbc(ix)%obserr**2)*(APREDXCOV(i,j,ix) + &
                                              & APREDMEAN(i,ix)*APREDMEAN(j,ix))
        zhessian(jp,ip) = zhessian(ip,jp) ! (not necessary)
      ENDDO
      IF (yvarbc(ix)%llbkgcon) &
      & zhessian(ip,ip) = 1.0_JPRB/yvarbc(ix)%bkgerr(ip)**2 + zhessian(ip,ip)
    ENDDO

! Compute the symmetric square root (using LAPACK routines DSYTRD and DSTEQR)

    IF (inparam==1) THEN      ! scalar case (one predictor)
                              ! ---------------------------
      zeignval(1) = zhessian(1,1)
      IF (zeignval(1)<=0) THEN
        WRITE(nulerr,*) myname//': group ', ix, ' eigenvalue: ', zeignval(1)
        CALL ABOR1(myname//': non-positive hessian')
      ENDIF
      yvarbc(ix)%achgvar(1,1) =          SQRT(zeignval(1))
      yvarbc(ix)%acvarin(1,1) = 1.0_JPRB/SQRT(zeignval(1))

    ELSE                      ! matrix case (more than one predictor)
                              ! -------------------------------------
      CALL dsytrd('U',inparam,zhessian,jpmxnparam,zeignval,zsubdiag,&
                 &    ztau,zwork,jpmxnparam*jpmxnparam,info(1))
      IF (info(1)/=0) THEN
        WRITE(nulerr,*) myname//': info = ', info(1), ' on return from DSYTRD'
        CALL ABOR1(myname//': problem with DSYTRD')
      ENDIF
      CALL dsteqr('I',inparam,zeignval,zsubdiag,zeignvec,jpmxnparam,zwork,info(1))
      IF (info(1)/=0) THEN
        WRITE(nulerr,*) myname//': info = ', info(1), ' on return from DSTEQR'
        CALL ABOR1(myname//': problem with DSTEQR')
      ENDIF
      IF (ANY(zeignval(1:inparam)<=0)) THEN
        WRITE(nulerr,*) myname//': group ', ix, ' eigenvalues: ', &
                                  & zeignval(1:inparam)
        CALL ABOR1(myname//': non-positive hessian')
      ENDIF
      DO ip = 1, inparam
        DO jp = ip, inparam
          yvarbc(ix)%achgvar(ip,jp) = SUM(zeignvec(ip,1:inparam) * &
           & SQRT(         zeignval(1:inparam))*zeignvec(jp,1:inparam))  
          yvarbc(ix)%achgvar(jp,ip) = yvarbc(ix)%achgvar(ip,jp)
          yvarbc(ix)%acvarin(ip,jp) = SUM(zeignvec(ip,1:inparam) * &
           & SQRT(1.0_JPRB/zeignval(1:inparam))*zeignvec(jp,1:inparam))  
          yvarbc(ix)%acvarin(jp,ip) = yvarbc(ix)%acvarin(ip,jp)
        ENDDO
      ENDDO

    ENDIF

  ENDIF

ENDDO

! Print the table
! ---------------
CALL print_table(0)
CALL print_table(1)
CALL print_table(6)

CALL GSTATS(1979,1)

IF (lhook) CALL dr_hook('VarBCsetup:setup_min',1,zhook_handle)

END SUBROUTINE setup_min   
!-----------------------------------------------------------------------------

SUBROUTINE data_stats

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (data_stats)'

INTEGER(KIND=JPIM) :: iret, info(1), ilen, ix, jobs, jlev
REAL(KIND=JPRB)    :: zinfo(0), zhook_handle, zerr

INTEGER(KIND=JPIM) :: indata(jpmxngroup)
REAL(KIND=JPRB)    :: zsfoesq(jpmxngroup)
REAL(KIND=JPRB)    :: zobserr(jpmxngroup)

REAL(KIND=JPRB), ALLOCATABLE :: zsfoesq_comp(:,:)

#include "openmp_obs.h"

IF (lhook) CALL dr_hook('VarBCsetup:data_stats',0,zhook_handle)

WRITE (nulout,'(/,a)') myname//': Get data counts and obs errors'

! Get data counts and typical obs error std dev
! ---------------------------------------------
CALL GETDB('VARBC_SETUP', 0, iret, info, 0, zinfo, 0, -1, -1, -1, -1, -1, -1)  

ilen = iret

IF (LREPRO4DVAR) ALLOCATE(zsfoesq_comp(nobgroup,ilen))

indata(:) = 0
zsfoesq(:) = 0.0_JPRB
DO jobs = 1, ilen
  DO jlev = MLNKH2B(jobs), MLNKH2B(jobs+1)-1
    ix   = ROBODY(jlev,MDB_VARBC_IX_AT_BODY)
    zerr = ROBODY(jlev,MDBFOE)
    IF (ix>0 .AND. zerr/=RMDI) THEN
      indata(ix)  = indata(ix)  + 1
      zsfoesq(ix) = zsfoesq(ix) + zerr**2
      IF (LREPRO4DVAR) zsfoesq_comp(ix,indata(ix)) = zerr**2
    ENDIF
  ENDDO
ENDDO
  
CALL PUTDB('VARBC_SETUP',0,iret,info,0,zinfo,0)

! Sum over all PE's

CALL GSTATS(309,0)
IF (.NOT. LREPRO4DVAR) THEN
  CALL mpl_allreduce(zsfoesq,'sum',ldreprod=.true.,CDSTRING='VARBC_SETUP:DATA_STATS')
ELSE
  CALL order_indep_global_sum2(zsfoesq_comp,zsfoesq,nobgroup,2,indata)
ENDIF

CALL mpl_allreduce(indata ,'sum',ldreprod=.true.,CDSTRING='VARBC_SETUP:DATA_STATS')
CALL GSTATS(309,1)

DO ix = 1, nobgroup
  zobserr(ix) = 0.0_JPRB
  IF (indata(ix)>0) THEN
    zobserr(ix) = SQRT(zsfoesq(ix)/indata(ix))
    IF (zobserr(ix)==0) CALL ABOR1(myname//': Active data with zero obs error')
  ENDIF
  yvarbc(ix)%ncount = indata(ix)
  yvarbc(ix)%obserr = zobserr(ix)
ENDDO

IF (LREPRO4DVAR) DEALLOCATE(zsfoesq_comp)

IF (lhook) CALL dr_hook('VarBCsetup:data_stats',1,zhook_handle)

#include "openmp_obs_undef.h"

END SUBROUTINE data_stats   
!-----------------------------------------------------------------------------

SUBROUTINE set_varbcix

!-----------------------------------------------------------------------
!   set_varbcix - Set VarBC group indices in ODB

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2008/03/01
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM)              :: jg, ig
INTEGER(KIND=JPIM), ALLOCATABLE :: ix(:)
REAL(KIND=JPRB)                 :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (set_varbcix)'

IF (lhook) CALL dr_hook('VarBCsetup:set_varbcix',0,zhook_handle)

WRITE (nulout,'(/,a)') myname//': Defining VarBC group indices'

ALLOCATE(ix(nobgroup), ckeys(nobgroup)) 

! Set indices for each class
! --------------------------
ig = 0
DO jg = 1, nobgroup
  IF (yvarbc(jg)%obsclass /= 'rad') CYCLE
  ig        = ig + 1
  ckeys(ig) = yvarbc(jg)%groupkey
  ix(ig)    = jg
ENDDO
CALL varbc_rad_varbcix (ckeys, ix, ig)

ig = 0
DO jg = 1, nobgroup
  IF (yvarbc(jg)%obsclass /= 'allsky') CYCLE
  ig        = ig + 1
  ckeys(ig) = yvarbc(jg)%groupkey
  ix(ig)    = jg
ENDDO
CALL varbc_allsky_varbcix (ckeys, ix, ig)

ig = 0
DO jg = 1, nobgroup
  IF (yvarbc(jg)%obsclass /= 'to3') CYCLE
  ig        = ig + 1
  ckeys(ig) = yvarbc(jg)%groupkey
  ix(ig)    = jg
ENDDO
CALL varbc_to3_varbcix (ckeys, ix, ig)

ig = 0
DO jg = 1, nobgroup
  IF (yvarbc(jg)%obsclass /= 'tcwv') CYCLE
  ig        = ig + 1
  ckeys(ig) = yvarbc(jg)%groupkey
  ix(ig)    = jg
ENDDO
CALL varbc_tcwv_varbcix (ckeys, ix, ig)

ig = 0
DO jg = 1, nobgroup
  IF (yvarbc(jg)%obsclass /= 'airep') CYCLE
  ig        = ig + 1
  ckeys(ig) = yvarbc(jg)%groupkey
  ix(ig)    = jg
ENDDO
CALL varbc_airep_varbcix (ckeys, ix, ig)

ig = 0
DO jg = 1, nobgroup
  IF (yvarbc(jg)%obsclass /= 'gbrad') CYCLE
  ig        = ig + 1
  ckeys(ig) = yvarbc(jg)%groupkey
  ix(ig)    = jg
ENDDO
CALL varbc_gbrad_varbcix (ckeys, ix, ig)

ig = 0
DO jg = 1, nobgroup
  IF (yvarbc(jg)%obsclass /= 'sfcobs') CYCLE
  ig        = ig + 1
  ckeys(ig) = yvarbc(jg)%groupkey
  ix(ig)    = jg
ENDDO
CALL varbc_sfcobs_varbcix (ckeys, ix, ig)

DEALLOCATE(ix, ckeys) 

IF (lhook) CALL dr_hook('VarBCsetup:set_varbcix',1,zhook_handle)

END SUBROUTINE set_varbcix

!-----------------------------------------------------------------------------
SUBROUTINE groupdescr (cdclass, cdkey, cdescr)

!-----------------------------------------------------------------------
! Returns group description for printing

! cdclass:    class that the group belongs to
! cdkey:      class-dependent key
! cdescr:     string suitable for printing

!-----------------------------------------------------------------------
CHARACTER(LEN=*), INTENT(OUT) :: cdescr
CHARACTER(LEN=*), INTENT(IN)  :: cdclass, cdkey

CHARACTER(LEN=100) :: clw  ! local workspace
INTEGER(KIND=JPIM) :: ilen
REAL(KIND=JPRB)    :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (groupdescr)'

IF (lhook) CALL dr_hook('VarBCsetup:groupdesrc',0,zhook_handle)

clw(:) = ' '
IF (cdclass=='rad') THEN
  CALL varbc_rad_groupdescr (cdkey, clw)
ELSEIF (cdclass=='allsky') THEN
  CALL varbc_allsky_groupdescr (cdkey, clw)
ELSEIF (cdclass=='to3') THEN
  CALL varbc_to3_groupdescr (cdkey, clw)
ELSEIF (cdclass=='tcwv') THEN
  CALL varbc_tcwv_groupdescr (cdkey, clw)
ELSEIF (cdclass=='airep') THEN
  CALL varbc_airep_groupdescr (cdkey, clw)
ELSEIF (cdclass=='gbrad') THEN
  CALL varbc_gbrad_groupdescr (cdkey, clw)
ELSEIF (cdclass=='sfcobs') THEN
  CALL varbc_sfcobs_groupdescr (cdkey, clw)
ELSE
  IF (LEN(cdclass)+LEN(TRIM(cdkey))>=LEN(clw)) CALL ABOR1(myname//': Increase LEN(clw)')  
  clw = cdclass//' '//TRIM(cdkey)
ENDIF

ilen = LEN(TRIM(clw))
IF (LEN(cdescr)<ilen) CALL ABOR1(myname//': Increase LEN(cdescr)')
cdescr(:) = ' '
cdescr(1:ilen) = TRIM(clw)

IF (lhook) CALL dr_hook('VarBCsetup:groupdesrc',1,zhook_handle)

END SUBROUTINE groupdescr
!-----------------------------------------------------------------------

SUBROUTINE dump_table(cdfilename)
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

CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: cdfilename
INTEGER(KIND=JPIM) :: ioproc, ios, jg, inparam
INTEGER(KIND=JPIM) :: iultmp
REAL(KIND=JPRB)    :: zhook_handle
CHARACTER(LEN=100) :: clabel
CHARACTER(LEN=80) :: clfname

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (dump_table)'

IF (lhook) CALL dr_hook('VarBCsetup:dump_table',0,zhook_handle)

IF (PRESENT(cdfilename)) THEN
  clfname=cdfilename
ELSE
  clfname=cdfname
ENDIF

WRITE(nulout,'(/,a)') &
 & myname//': Writing VarBC information to file '//trim(clfname)  
WRITE(nulout,'(/,a,a4,a,i8,a,i6)') &
 & myname//': expid = ', cnmexp(1:4), &
 &          ' date = ', nandat, &
 &          ' time = ', nantim
 
!  Write the table to file
!  -----------------------
ioproc = 1
IF (myproc==ioproc) THEN

  iultmp = RESERVE_LUN()
  OPEN(iultmp,file=trim(clfname),form='formatted',status='replace',iostat=ios)
  IF (ios/=0) CALL ABOR1(myname//': Cannot open file '//trim(clfname))

! Header information
! ------------------
  WRITE(iultmp,'(a,i3.3)') 'VARBC_cycle.version', jpversion
  WRITE(iultmp,'(a,2(i10))') cnmexp(1:4), nandat, nantim
  WRITE(iultmp,'(2(i10))') nobgroup, nobparam

! Record for each bias group
! --------------------------
  inparam = 0
  DO jg = 1, nobgroup
    CALL groupdescr ( yvarbc(jg)%obsclass, yvarbc(jg)%groupkey, clabel )
    WRITE(iultmp,'(a,i0)')              'ix='    , jg 
    WRITE(iultmp,'(a,a)')               'class=' , TRIM(yvarbc(jg)%obsclass) 
    WRITE(iultmp,'(a,a)')               'key='   , TRIM(yvarbc(jg)%groupkey)   
    WRITE(iultmp,'(a,a)')               'label=' , TRIM(clabel)
    WRITE(iultmp,'(a,i0)')              'ndata=' , yvarbc(jg)%ncount 
    WRITE(iultmp,'(a,i0)')              'npred=' , yvarbc(jg)%nparam
    WRITE(iultmp,'(a,999(i0,x))')       'predcs=', yvarbc(jg)%npredcs
    WRITE(iultmp,'(a,999(es10.3e2,x))') 'param0=', yvarbc(jg)%aparam0
    WRITE(iultmp,'(a,999(es10.3e2,x))') 'params=', yvarbc(jg)%aparams
    WRITE(iultmp,'(a,999(i0,x))')       'hstgrm=', yvarbc(jg)%nhstfgdep
    inparam = inparam + yvarbc(jg)%nparam
  ENDDO

  IF (nobparam /= inparam) CALL ABOR1(myname//': Inconsistent parameter count.')

! Predictor statistics
! --------------------
  WRITE(iultmp,'(a,i0)')              'numpreds=', SIZE(MPREDXCNT,1)
  DO jg = 1, nobgroup
    WRITE(iultmp,'(a,i0)')              'ix='      , jg 
    WRITE(iultmp,'(a,999(i0,x))')       'predxcnt=', MPREDXCNT(:,:,jg)
    WRITE(iultmp,'(a,999(es10.3e2,x))') 'predmean=', APREDMEAN(:,jg)
    WRITE(iultmp,'(a,999(es10.3e2,x))') 'predxcov=', APREDXCOV(:,:,jg)
  ENDDO
  
  CLOSE(iultmp)
  call free_lun(iultmp)

ENDIF

WRITE(nulout,'(a,i6,a,i6,a)') &
 & myname//': Wrote ', nobgroup, ' groups with ', nobparam, ' parameters'  
WRITE(nulout,'(a)') &
 & myname//': Wrote predictor statistics'  

IF (lhook) CALL dr_hook('VarBCsetup:dump_table',1,zhook_handle)

END SUBROUTINE dump_table
!-----------------------------------------------------------------------------

SUBROUTINE load_table (cdfilename)
!-----------------------------------------------------------------------
!   LOAD_TABLE - Read VarBC table from file

!   Purpose.
!   --------
!   Cycling of variational bias parameter information 

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Optional:  cdfilename  - Namel of VarBC file to be read

!   Modifications.
!   --------------
!   Original    2008/03/01
!   Guidard     2010/02/03  - Add optional intent
!   Hague       2014/11/26  - Only read VARBC.cycle file with task 1 - and broadcast 
!-----------------------------------------------------------------------

CHARACTER(LEN=*), OPTIONAL, INTENT(IN) :: cdfilename
INTEGER(KIND=JPIM)  :: ios, ig, jg, inparam, idate, itime, iversion
INTEGER(KIND=JPIM) :: ipred, incheck, icdtype
INTEGER(KIND=JPIM) :: iultmp
INTEGER(KIND=JPIM) :: is1, is2, is3
INTEGER(KIND=JPIM) :: mytag
CHARACTER(LEN=4)    :: clexpid
CHARACTER(LEN=80)   :: clheader
CHARACTER(LEN=80)   :: clfname
CHARACTER(LEN=20000):: cline
LOGICAL             :: llexist
REAL(KIND=JPRB)     :: zhook_handle

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (load_table)'

IF (lhook) CALL dr_hook('VarBCsetup:load_table',0,zhook_handle)

IF (PRESENT(cdfilename)) THEN
  clfname=cdfilename
ELSE
  clfname=cdfname
ENDIF

IF (.NOT.ALLOCATED(yvarbc)) ALLOCATE(yvarbc(jpmxngroup))

WRITE(nulout,'(/,a)') myname//': Reading bias information from file '//trim(clfname)  

if(myproc.eq.1) then
  INQUIRE(file=trim(clfname),exist=llexist)
endif

mytag=34500
call mpl_broadcast(llexist,ktag=mytag,cdstring="VarBCsetup:load_table")

IF (.NOT. llexist) THEN

  WRITE(nulout,'(a)') myname//': No such file '//trim(clfname)
  nobgroup = 0
  nobparam = 0

ELSE !  

  iultmp = reserve_lun()

  if(myproc.eq.1) then 
    OPEN(iultmp,file=trim(clfname),form='formatted',status='old',iostat=ios)

    IF (ios/=0) CALL ABOR1(myname//': Cannot open file '//trim(clfname))

! Read header information
! -----------------------
    READ(iultmp,'(a)') clheader
    IF(clheader(1:11) == 'VARBC_cycle') THEN
      READ(clheader,'(19x,i3)') iversion
      READ(iultmp,*) clexpid, idate, itime
    ELSE
      iversion = 0
      READ(clheader,*) clexpid, idate, itime
    ENDIF
    WRITE(nulout,'(a,a4,a,i8,a,i6,a,i3)') & 
   & myname//': expid = ', clexpid(1:4), &
   &          ' date = ', idate, &
   &          ' time = ', itime,&
   &          ' file version ',iversion
    IF (iversion /= jpversion) &
   &  WRITE(nulout,'(a,i3)') myname//': Current VarBC version is ', jpversion 
 
    READ(iultmp,*) nobgroup, nobparam
    IF (nobgroup>jpmxngroup) CALL ABOR1(myname//': Increase jpmxngroup')
  endif 
  mytag=mytag+1
  call mpl_broadcast(iversion,ktag=mytag,cdstring="VarBCsetup:load_table")
  mytag=mytag+1
  call mpl_broadcast(nobgroup,ktag=mytag,cdstring="VarBCsetup:load_table")
  mytag=mytag+1
  call mpl_broadcast(nobparam,ktag=mytag,cdstring="VarBCsetup:load_table")

! Read parameter information for each data group
! ----------------------------------------------
  incheck = 0
  DO jg = 1, nobgroup
    IF (iversion == jpversion .OR. iversion >= 4) THEN
  
      if(myproc.eq.1) then
        READ(iultmp,'(a)') cline
        READ(cline(4:),*) ig
  
        IF (jg /= ig) CALL ABOR1(myname//': Inconsistent group index.')

        READ(iultmp,'(a)') cline
        yvarbc(jg)%obsclass = cline(7:)

        READ(iultmp,'(a)') cline
        yvarbc(jg)%groupkey = cline(5:)

!LLL Extend group key for old format NEXRAD observations (ground-based radar composites),
        if (yvarbc(jg)%groupkey == '       125') then
         yvarbc(jg)%groupkey = '       125 STAGE IV'
          write(nulout,'(2a)') 'NEXRAD group key extended to ',yvarbc(jg)%groupkey
        endif
!LLL

        READ(iultmp,'(a)') cline               ! skip label

        READ(iultmp,'(a)') cline
        READ(cline(7:),*) yvarbc(jg)%ncount

        READ(iultmp,'(a)') cline
        READ(cline(7:),*) yvarbc(jg)%nparam

        inparam = yvarbc(jg)%nparam
        ALLOCATE(yvarbc(jg)%npredcs(inparam), yvarbc(jg)%aparam0(inparam), &
               & yvarbc(jg)%aparams(inparam), yvarbc(jg)%nhstfgdep(nhstbins))

        READ(iultmp,'(a)') cline
        READ(cline(8:),*) yvarbc(jg)%npredcs

        READ(iultmp,'(a)') cline
        READ(cline(8:),*) yvarbc(jg)%aparam0
        WHERE (ABS(yvarbc(jg)%aparam0/RMDI - 1.0)<0.01) yvarbc(jg)%aparam0 = RMDI
      
        READ(iultmp,'(a)') cline
        READ(cline(8:),*) yvarbc(jg)%aparams
        WHERE (ABS(yvarbc(jg)%aparams/RMDI - 1.0)<0.01) yvarbc(jg)%aparams = RMDI
      
        READ(iultmp,'(a)') cline
        READ(cline(8:),*) yvarbc(jg)%nhstfgdep
      endif
      
    ELSE ! older versions
      OPEN(iultmp,file=trim(clfname),form='formatted',status='old',iostat=ios)

      IF (ios/=0) CALL ABOR1(myname//': Cannot open file '//trim(clfname))

! Read header information
! -----------------------
      READ(iultmp,'(a)') clheader
      IF(clheader(1:11) == 'VARBC_cycle') THEN
        READ(clheader,'(19x,i3)') iversion
        READ(iultmp,*) clexpid, idate, itime
      ELSE
        iversion = 0
        READ(clheader,*) clexpid, idate, itime
      ENDIF
      WRITE(nulout,'(a,a4,a,i8,a,i6,a,i3)') & 
     & myname//': expid = ', clexpid(1:4), &
     &          ' date = ', idate, &
     &          ' time = ', itime,&
     &          ' file version ',iversion
      IF (iversion /= jpversion) &
     &  WRITE(nulout,'(a,i3)') myname//': Current VarBC version is ', jpversion 
 
      READ(iultmp,*) nobgroup, nobparam
      IF (nobgroup>jpmxngroup) CALL ABOR1(myname//': Increase jpmxngroup')

      CALL read_oldtables (iultmp, iversion, jg, inparam)
    ENDIF
    incheck = incheck + inparam
  ENDDO

  IF (iversion == jpversion .OR. iversion >= 4) THEN

    mytag=mytag+1
    call mpl_broadcast(yvarbc(1:nobgroup)%obsclass,ktag=mytag,cdstring="VarBCsetup:load_table")
    mytag=mytag+1
    call mpl_broadcast(yvarbc(1:nobgroup)%groupkey,ktag=mytag,cdstring="VarBCsetup:load_table")
    mytag=mytag+1
    call mpl_broadcast(yvarbc(1:nobgroup)%ncount,ktag=mytag,cdstring="VarBCsetup:load_table")
    mytag=mytag+1
    call mpl_broadcast(yvarbc(1:nobgroup)%nparam,ktag=mytag,cdstring="VarBCsetup:load_table")
    do jg=1,nobgroup
      inparam = yvarbc(jg)%nparam
      if(myproc.ne.1) then
        incheck=incheck+inparam
        ALLOCATE(yvarbc(jg)%npredcs(inparam), yvarbc(jg)%aparam0(inparam), &
               & yvarbc(jg)%aparams(inparam), yvarbc(jg)%nhstfgdep(nhstbins))
      endif
      mytag=mytag+1
      call mpl_broadcast(yvarbc(jg)%npredcs,ktag=mytag,cdstring="VARBC_SETUP:LOAD_TABLE")
      mytag=mytag+1
      call mpl_broadcast(yvarbc(jg)%aparam0,ktag=mytag,cdstring="VARBC_SETUP:LOAD_TABLE")
      mytag=mytag+1
      call mpl_broadcast(yvarbc(jg)%aparams,ktag=mytag,cdstring="VARBC_SETUP:LOAD_TABLE")
      mytag=mytag+1
      call mpl_broadcast(yvarbc(jg)%nhstfgdep,ktag=mytag,cdstring="VARBC_SETUP:LOAD_TABLE")
   enddo
    

  ENDIF
  WRITE(nulout,'(a,i6,a,i6,a)') &
     & myname//': Read ', nobgroup, ' groups with ', nobparam, ' parameters'  

  IF (nobparam /= incheck) CALL ABOR1(myname//': Inconsistent parameter count.')

! Read predictor statistics
! -------------------------

  IF (iversion==jpversion .or. iversion>=4) THEN
    if(myproc.eq.1) then
      READ(iultmp,FMT='(a)') cline
      READ(cline(10:),*) ipred
      IF (ipred-1>JPMXNPRED) CALL ABOR1(myname//': Increase JPMXNPRED.') 
    endif

    mytag=mytag+1
    call MPL_BROADCAST(ipred,ktag=mytag,cdstring="VarBCsetup:load_table")

    IF (iversion==4) THEN
      if(myproc.eq.1) then      

        READ(iultmp,'(a)') cline
        READ(cline(10:),*) mpredxcnt(0:ipred-1,0:ipred-1,1)
      
        READ(iultmp,'(a)') cline
        READ(cline(10:),*) apredmean(0:ipred-1,1)
      
        READ(iultmp,'(a)') cline
        READ(cline(10:),*) apredxcov(0:ipred-1,0:ipred-1,1)

        ! In old versions, predictor stats are global. As first approximation, copy this to all groups
        DO jg = 2, nobgroup
          mpredxcnt(0:ipred-1,0:ipred-1,jg) = mpredxcnt(0:ipred-1,0:ipred-1,1)
          apredmean(0:ipred-1,jg)           = apredmean(0:ipred-1,1)
          apredxcov(0:ipred-1,0:ipred-1,jg) = apredxcov(0:ipred-1,0:ipred-1,1)
        ENDDO
      endif

    ELSE
 
      IF (.NOT.PRESENT(cdfilename)) THEN
        IF (.NOT.ALLOCATED(mpredxcnt)) ALLOCATE(mpredxcnt(0:jpmxnpred,0:jpmxnpred,1:jpmxngroup))
        IF (.NOT.ALLOCATED(apredmean)) ALLOCATE(apredmean(0:jpmxnpred,1:jpmxngroup))
        IF (.NOT.ALLOCATED(apredxcov)) ALLOCATE(apredxcov(0:jpmxnpred,0:jpmxnpred,1:jpmxngroup))
      ENDIF

      is1=size(mpredxcnt,DIM=1)
      is2=size(mpredxcnt,DIM=2)
      is3=size(mpredxcnt,DIM=3)

      if(MYPROC.eq.1) then
        DO jg = 1, nobgroup
      
          READ(iultmp,'(a)') cline
          READ(cline(4:),*) ig
  
          IF (jg /= ig) CALL ABOR1(myname//': Inconsistent group index in predictor stats')
  
          READ(iultmp,'(a)') cline
          READ(cline(10:),*) mpredxcnt(0:ipred-1,0:ipred-1,jg)
      
          READ(iultmp,'(a)') cline
          READ(cline(10:),*) apredmean(0:ipred-1,jg)
        
          READ(iultmp,'(a)') cline
          READ(cline(10:),*) apredxcov(0:ipred-1,0:ipred-1,jg)

        ENDDO
      ENDIF

      CLOSE(iultmp)

      call free_lun(iultmp)

    ENDIF

    mytag=mytag+1
    call MPL_BROADCAST(mpredxcnt(0:is1-1,0:is2-1,1:is3),KTAG=mytag,CDSTRING='VARBC_SETUP:LOAD_TABLE')
    mytag=mytag+1
    call MPL_BROADCAST(apredmean(0:is1-1,1:is3),        KTAG=mytag,CDSTRING='VARBC_SETUP:LOAD_TABLE')
    mytag=mytag+1
    call MPL_BROADCAST(apredxcov(0:is1-1,0:is2-1,1:is3),KTAG=mytag,CDSTRING='VARBC_SETUP:LOAD_TABLE')

  ELSE ! older versions
    IF (iversion==0) THEN
      ipred = 10
    ELSEIF (iversion==1) THEN
      ipred=11
    ELSEIF (iversion==2 .or. iversion==3) THEN  
      READ(iultmp,*) ipred
    ENDIF
     
    READ(iultmp,*) mpredxcnt(0:ipred,0:ipred,1), apredmean(0:ipred,1), apredxcov(0:ipred,0:ipred,1)
    ! In old versions, predictor stats are global. As first approximation, copy this to all groups
    DO jg = 2, nobgroup
      mpredxcnt(0:ipred-1,0:ipred-1,jg) = mpredxcnt(0:ipred-1,0:ipred-1,1)
      apredmean(0:ipred-1,jg)           = apredmean(0:ipred-1,1)
      apredxcov(0:ipred-1,0:ipred-1,jg) = apredxcov(0:ipred-1,0:ipred-1,1)
    ENDDO

    CLOSE(iultmp)

    call free_lun(iultmp)

  ENDIF

  WRITE(nulout,'(a)') &
     & myname//': Read predictor statistics'  


ENDIF

IF (lhook) CALL dr_hook('VarBCsetup:load_table',1,zhook_handle)

END SUBROUTINE load_table
!-----------------------------------------------------------------------------

SUBROUTINE read_oldtables (kunit, kversion, kg, knparam)

! Deal with older versions of the VARBC.cycle file
! (radiance data only prior to version 3)
! ------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN)    :: kunit
INTEGER(KIND=JPIM), INTENT(IN)    :: kversion, kg 
INTEGER(KIND=JPIM), INTENT(OUT)   :: knparam

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (read_oldtables)'

INTEGER(KIND=JPIM)           :: iinfo(1:6), ig, icdtype
REAL(KIND=JPRB), ALLOCATABLE :: zdummy(:)
REAL(KIND=JPRB)              :: zhook_handle

IF (lhook) CALL dr_hook('VarBCsetup:read_oldtables',0,zhook_handle)

IF (kversion == 0) THEN

  READ(kunit,*) iinfo(1:5)
  yvarbc(kg)%obsclass = 'rad'   ! radiance data only
  yvarbc(kg)%nparam   = iinfo(4)         
  yvarbc(kg)%ncount   = iinfo(5)  
  WRITE(yvarbc(kg)%groupkey,'(3(i0,x))') iinfo(1:3)

ELSEIF (kversion <= 2) THEN

  READ(kunit,*) iinfo(1:6)
  yvarbc(kg)%obsclass = 'rad'   ! radiance data only
  yvarbc(kg)%nparam   = iinfo(5)         
  yvarbc(kg)%ncount   = iinfo(6)
  
  IF (iinfo(3)==210) THEN
    WRITE(yvarbc(kg)%groupkey,'(3(i0,x))') iinfo(1:2),iinfo(4)
  ELSE
    yvarbc(kg)%obsclass = 'none'     ! to be removed
  ENDIF

ELSEIF (kversion == 3) THEN

  READ(kunit,'(i6,x,i2,x,i7,x,i3,4x,a80)') ig,       &
               & yvarbc(kg)%nparam,  &
               & yvarbc(kg)%ncount,  & 
               & icdtype,           & 
               & yvarbc(kg)%groupkey
  IF (kg /= ig) CALL ABOR1(myname//': Inconsistent group index.')
  IF     (icdtype==210) THEN
    yvarbc(kg)%obsclass = 'rad'      ! radiance data
  ELSEIF (icdtype==215) THEN       
    yvarbc(kg)%obsclass = 'allsky'   ! allsky radiance data
  ELSEIF (icdtype==206) THEN       
    yvarbc(kg)%obsclass = 'to3'      ! ozone data
  ELSE
    yvarbc(kg)%obsclass = 'none'     ! to be removed
  ENDIF

ELSE

  CALL ABOR1(myname//': Cannot read this version.')

ENDIF

knparam = yvarbc(kg)%nparam
ALLOCATE(yvarbc(kg)%npredcs(knparam))
ALLOCATE(yvarbc(kg)%aparams(knparam))
ALLOCATE(yvarbc(kg)%aparam0(knparam))
ALLOCATE(yvarbc(kg)%nhstfgdep(nhstbins))

IF (kversion <= 2) THEN

  ALLOCATE(zdummy(knparam))
  READ(kunit,*) yvarbc(kg)%npredcs, yvarbc(kg)%aparams, yvarbc(kg)%aparam0, zdummy 
  yvarbc(kg)%nhstfgdep = 0  ! No histograms
  DEALLOCATE(zdummy)

ELSEIF (kversion == 3) THEN

  READ(kunit,*) yvarbc(kg)%npredcs
  READ(kunit,*) yvarbc(kg)%aparam0
  READ(kunit,*) yvarbc(kg)%aparams
  READ(kunit,*) yvarbc(kg)%nhstfgdep

ENDIF  

IF (lhook) CALL dr_hook('VarBCsetup:read_oldtables',1,zhook_handle)

END SUBROUTINE read_oldtables
!-----------------------------------------------------------------------------

SUBROUTINE print_table (ktable, ldverbose)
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

INTEGER(KIND=JPIM),INTENT(IN) :: ktable 
LOGICAL,INTENT(IN),OPTIONAL   :: ldverbose

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (print_table)'
INTEGER(KIND=JPIM) :: jg, jp, ip

CHARACTER(LEN=10)  :: clpred(0:jpmxnpred)
CHARACTER(LEN=22)  :: cldesc

CHARACTER(LEN=100) :: cldesc_long
REAL(KIND=JPRB)    :: zhook_handle
LOGICAL            :: llverbose

IF (lhook) CALL dr_hook('VarBCsetup:print_table',0,zhook_handle)

IF (PRESENT(LDVERBOSE)) THEN
  LLVERBOSE = LDVERBOSE
ELSE
  LLVERBOSE = .FALSE.
ENDIF

DO ip = 0, jpmxnpred
   
  IF (ip<10) THEN
    WRITE(clpred(ip),'(a1,i1,8x)') 'p', ip
  ELSE
    WRITE(clpred(ip),'(a1,i2,7x)') 'p', ip
  ENDIF
ENDDO

WRITE(nulout,'(a16,I3,X,a1)') '(begin varbc table',ktable,')'

SELECT CASE (ktable)

CASE (0) ! group definitions

  WRITE(nulout,'(/,a)') 'VarBC indices and group descriptions:'  
  DO jg = 1, nobgroup
    cldesc_long(:) = ' '
    IF (yvarbc(jg)%obsclass=='rad') &
        & CALL VARBC_RAD_GROUPDESCR (yvarbc(jg)%groupkey, cldesc_long)
    IF (yvarbc(jg)%obsclass=='allsky') &
        & CALL VARBC_ALLSKY_GROUPDESCR (yvarbc(jg)%groupkey, cldesc_long)
    IF (yvarbc(jg)%obsclass=='to3') &
        & CALL VARBC_TO3_GROUPDESCR (yvarbc(jg)%groupkey, cldesc_long)
    IF (yvarbc(jg)%obsclass=='tcwv') &
        & CALL VARBC_TCWV_GROUPDESCR (yvarbc(jg)%groupkey, cldesc_long)
    IF (yvarbc(jg)%obsclass=='airep') &
        & CALL VARBC_AIREP_GROUPDESCR (yvarbc(jg)%groupkey, cldesc_long)
    IF (yvarbc(jg)%obsclass=='gbrad') &
        & CALL VARBC_GBRAD_GROUPDESCR (yvarbc(jg)%groupkey, cldesc_long)
    IF (yvarbc(jg)%obsclass=='sfcobs') &
        & CALL VARBC_SFCOBS_GROUPDESCR (yvarbc(jg)%groupkey, cldesc_long)
    IF (yvarbc(jg)%obsclass/='airep' .or. llverbose) &
      & WRITE(nulout,'(a,i6,a,4x,a)') 'varbcix=', jg, ':', cldesc_long
  ENDDO

CASE (1) ! parameter values

  WRITE(nulout,'(/,a,31x,a)') 'Bias groups:','Bias parameters:'  
  WRITE(nulout,'(a,12x,99a10)') ' varbcix class (groupkey) count', clpred
  DO jg = 1, nobgroup
    clpred(0:jpmxnpred) = '   --       '
    DO jp = 1, yvarbc(jg)%nparam
      ip = yvarbc(jg)%npredcs(jp)
      IF (yvarbc(jg)%aparams(jp)==rmdi) THEN
              clpred(ip) = '  RMDI    '
      ELSE
        WRITE(clpred(ip),'(g10.2e2)') yvarbc(jg)%aparams(jp)
      ENDIF
    ENDDO
      cldesc = '('//yvarbc(jg)%groupkey(1:20)//')'
      IF (LEN_TRIM(yvarbc(jg)%groupkey)>20) cldesc(21:21)='>'
    IF (yvarbc(jg)%obsclass/='airep' .or. llverbose) &
     & WRITE(nulout,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                 & jg, yvarbc(jg)%obsclass, cldesc, yvarbc(jg)%ncount, clpred     
  ENDDO

CASE (2) ! active data, background errors

  WRITE(nulout,'(/,a,31x,a)') 'Bias groups:','Background errors:'  
  WRITE(nulout,'(a,12x,99a10)') ' varbcix class (groupkey) count', clpred
  DO jg = 1, nobgroup
    IF (yvarbc(jg)%ncount>0) THEN
      clpred(0:jpmxnpred) = '   --     '
      DO jp = 1, yvarbc(jg)%nparam
        ip = yvarbc(jg)%npredcs(jp)
        IF (yvarbc(jg)%bkgerr(jp)>=0) THEN
          WRITE(clpred(ip),'(g10.2e1)') yvarbc(jg)%bkgerr(jp)
        ELSE
          clpred(ip) = '  Inf     '
        ENDIF
      ENDDO
      cldesc = '('//yvarbc(jg)%groupkey(1:20)//')'
      IF (LEN_TRIM(yvarbc(jg)%groupkey)>20) cldesc(21:21)='>'
      IF (yvarbc(jg)%obsclass/='airep' .or. llverbose) &
       & WRITE(nulout,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                   & jg, yvarbc(jg)%obsclass, cldesc, yvarbc(jg)%ncount, clpred     
    ENDIF
  ENDDO

CASE (3) ! gradients

  WRITE(nulout,'(/,a,31x,a)') 'Bias groups:','Gradients:'  
  WRITE(nulout,'(a,12x,99a10)') ' varbcix class (groupkey) count', clpred
  DO jg = 1, nobgroup
    IF (yvarbc(jg)%ncount>0) THEN
      clpred(0:jpmxnpred) = '   --     '
      DO jp = 1, yvarbc(jg)%nparam
        ip = yvarbc(jg)%npredcs(jp)
        WRITE(clpred(ip),'(g10.2e2)') yvarbc(jg)%agrad(jp)
      ENDDO
      cldesc = '('//yvarbc(jg)%groupkey(1:20)//')'
      IF (LEN_TRIM(yvarbc(jg)%groupkey)>20) cldesc(21:21)='>'
      IF (yvarbc(jg)%obsclass/='airep' .or. llverbose) &
        & WRITE(nulout,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                   & jg, yvarbc(jg)%obsclass, cldesc, yvarbc(jg)%ncount, clpred     
    ENDIF
  ENDDO

CASE (4) ! gradient reductions

  WRITE(nulout,'(/,a,31x,a)') 'Bias groups:','Gradient reductions:'  
  WRITE(nulout,'(a,12x,99a10)') ' varbcix class (groupkey) count', clpred
  DO jg = 1, nobgroup
    IF (yvarbc(jg)%ncount>0) THEN
      clpred(0:jpmxnpred) = '   --     '
      DO jp = 1, yvarbc(jg)%nparam
        ip = yvarbc(jg)%npredcs(jp)
        IF (yvarbc(jg)%agrad0(jp)/=0.0_JPRB) THEN
          WRITE(clpred(ip),'(g10.2e2)') ABS(yvarbc(jg)%agrad(jp)/yvarbc(jg)%agrad0(jp))
        ELSE
          WRITE(clpred(ip),'(g10.2e2)') 0.0_JPRB
        ENDIF
      ENDDO
      cldesc = '('//yvarbc(jg)%groupkey(1:20)//')'
      IF (LEN_TRIM(yvarbc(jg)%groupkey)>20) cldesc(21:21)='>'
      IF (yvarbc(jg)%obsclass/='airep' .or. llverbose) &
        & WRITE(nulout,'(i6,1x,a8,1x,a22,2x,i8,1x,99a10)') &
                   & jg, yvarbc(jg)%obsclass, cldesc, yvarbc(jg)%ncount, clpred     
    ENDIF
  ENDDO

CASE (5) ! configuration options (traj)

  WRITE(nulout,'(/,a)') 'Bias group options (traj):'  
  DO jg = 1, nobgroup
    IF (yvarbc(jg)%obsclass/='airep' .or. llverbose) &
     & WRITE(nulout,'(2(a,i0),2(a,es6.1e1),(a,i0),(a,l1))') &
                 & 'varbcix=', jg, &
                 & ' ndata=', yvarbc(jg)%ncount, &
                 & ' obserr=', yvarbc(jg)%obserr, &
                 & ' dfgdep=', yvarbc(jg)%dfgdep, &
                 & ' ncstart=', yvarbc(jg)%ncstart, &
                 & ' lmode=',   yvarbc(jg)%llmode

  ENDDO

CASE (6) ! configuration options (min)

  WRITE(nulout,'(/,a)') 'Bias group options (min):'  
  DO jg = 1, nobgroup
    IF (yvarbc(jg)%obsclass/='airep' .or. llverbose) &
     & WRITE(nulout,'(2(a,i0),a,es6.1e1,a,i0,5(a,l1),a,99(l1,x))') &
                 & 'varbcix=', jg, &
                 & ' ndata=', yvarbc(jg)%ncount, &
                 & ' obserr=', yvarbc(jg)%obserr, &
                 & ' nparam=', yvarbc(jg)%nparam, &
                 & ' lbkgcon=', yvarbc(jg)%llbkgcon, &
                 & ' lmode=',   yvarbc(jg)%llmode, &
                 & ' lincr=',   yvarbc(jg)%llincr, &
                 & ' lmaskrs=', yvarbc(jg)%llmaskrs, &
                 & ' lmaskcld=', yvarbc(jg)%llmaskcld, &
                 & ' lconst=', yvarbc(jg)%llconst(:)
  ENDDO

END SELECT

IF (.not. llverbose) WRITE(nulout,*) 'For AIREP see the VARBC.cycle file'

WRITE(nulout,'(a16,I3,X,a1)') '(end varbc table',ktable,')'

IF (lhook) CALL dr_hook('VarBCsetup:print_table',1,zhook_handle)

END SUBROUTINE print_table
!-----------------------------------------------------------------------------

SUBROUTINE compile_statistics

! Finalise histograms of background departures collected in HOP

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (compile_statistics)'

INTEGER(KIND=JPIM) :: i, j, ii, iwork(nobgroup*nhstbins)
REAL(KIND=JPRB)    :: zhook_handle

IF (lhook) CALL dr_hook('VarBCsetup:compile_statistics',0,zhook_handle)

! Compile histograms of background departures collected in hop->taskob
! --------------------------------------------------------------------
IF (LSCREEN) THEN
  ii = 0
  DO i = 1, nobgroup
    DO j = 1, nhstbins
      ii = ii + 1
      iwork(ii)= yvarbc(i)%nhstfgdep(j)
    ENDDO
  ENDDO
  CALL GSTATS(309,0)
  CALL mpl_allreduce(iwork,'sum',ldreprod=.false.,CDSTRING='VARBC_SETUP:COMPILE_STATISTICS')
  CALL GSTATS(309,1)
  ii = 0
  DO i = 1, nobgroup
    DO j = 1, nhstbins
      ii = ii + 1
      yvarbc(i)%nhstfgdep(j) = iwork(ii)
    ENDDO
  ENDDO
ENDIF

! Compile predictor statistics collected in varbc_pred
! ----------------------------------------------------
CALL varbc_pred_stats

IF (lhook) CALL dr_hook('VarBCsetup:compile_statistics',1,zhook_handle)

END SUBROUTINE compile_statistics
!-----------------------------------------------------------------------------

SUBROUTINE mode_histogram

! Recompute histograms of background departures based on sample after
! screening. This is done for mode-based bias correction only.

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (mode_histogram)'

INTEGER(KIND=JPIM) :: jbin, jset, jbgrp, ithrmax
REAL(KIND=JPRB)    :: zbias, zfgdep, zomf
REAL(KIND=JPRB)    :: zhook_handle

#include "openmp_obs.h"

IF (lhook) CALL dr_hook('VarBCsetup:mode_histogram',0,zhook_handle)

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
CALL mode_obs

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
  

IF (lhook) CALL dr_hook('VarBCsetup:mode_histogram',1,zhook_handle)

#include "openmp_obs_undef.h"

END SUBROUTINE mode_histogram
!-----------------------------------------------------------------------------

SUBROUTINE mode_obs 

! Recompute histograms of background departures based on sample after
! screening.

CHARACTER(LEN=*), PARAMETER :: myname = modname//' (mode_obs)'

INTEGER(KIND=JPIM) :: jlev, ix, ib, itid, ilen, iret, info(1), jobs
REAL(KIND=JPRB)    :: zbias, zfgdep, zomf, zinfo(1)
REAL(KIND=JPRB)    :: zhook_handle

#include "openmp_obs.h"

IF (lhook) CALL dr_hook('VarBCsetup:mode_obs',0,zhook_handle)

itid = OML_MY_THREAD()

! AJGDB need to do parallelise this by kset / timeslot ???
CALL GETDB('VARBC_MODE_HIST', 0, iret, info, 0, zinfo, 0, -1, -1, -1, -1, -1, -1)  
ilen = iret

DO jobs = 1, ilen
  DO jlev = MLNKH2B(jobs), MLNKH2B(jobs+1)-1

    ix     = ROBODY(jlev,MDB_VARBC_IX_AT_BODY)
    zbias  = ROBODY(jlev,MDBTORB)
    zfgdep = ROBODY(jlev,MDBOMF)
    IF (ix>0 .AND. zbias/=RMDI .AND. zfgdep/=RMDI) THEN
      IF ( YVARBC(ix)%llmode ) THEN

        zomf = zfgdep + zbias 

        ib = NINT( NHSTBINS * ( 0.5 + zomf / YVARBC(ix)%DFGDEP ) )
        IF ((ib>0).AND.(ib<=NHSTBINS)) NHSTFGDEP_COMP(ix,ib,itid) = &
                                     & NHSTFGDEP_COMP(ix,ib,itid) + 1

      ENDIF
    ENDIF
  ENDDO
ENDDO

CALL PUTDB('VARBC_MODE_HIST',0,iret,info,0,zinfo,0)

IF (lhook) CALL dr_hook('VarBCsetup:mode_obs',1,zhook_handle)

#include "openmp_obs_undef.h"

END SUBROUTINE mode_obs
!-----------------------------------------------------------------------------

SUBROUTINE varbc_copy_table(ydvarbc)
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

  TYPE(type_varbc), INTENT(OUT) :: ydvarbc(:)
  INTEGER(KIND=JPIM) :: isizevarbc,ii

  CHARACTER(LEN=*), PARAMETER :: myname = modname//' (varbc_copy_table)'
  REAL(KIND=JPRB)    :: zhook_handle

  IF (lhook) CALL dr_hook('VarBCsetup:varbc_copy_table',0,zhook_handle)

  isizevarbc=SIZE(yvarbc)
  IF (SIZE(ydvarbc) /= SIZE(yvarbc)) THEN
    CALL ABOR1('varbc_copy_table: incompatible size of structures')
  ENDIF

  ydvarbc(1:isizevarbc)%nparam=yvarbc(1:isizevarbc)%nparam
  ydvarbc(1:isizevarbc)%ncount=yvarbc(1:isizevarbc)%ncount
  ydvarbc(1:isizevarbc)%obsclass=yvarbc(1:isizevarbc)%obsclass
  ydvarbc(1:isizevarbc)%groupkey=yvarbc(1:isizevarbc)%groupkey
  ydvarbc(1:isizevarbc)%dfgdep=yvarbc(1:isizevarbc)%dfgdep

  DO ii=1, isizevarbc
    ALLOCATE(ydvarbc(ii)%npredcs(SIZE(yvarbc(ii)%npredcs)))
    ydvarbc(ii)%npredcs(:)=yvarbc(ii)%npredcs(:)
    ALLOCATE(ydvarbc(ii)%aparams(SIZE(yvarbc(ii)%aparams)))
    ydvarbc(ii)%aparams(:)=yvarbc(ii)%aparams(:)
    ALLOCATE(ydvarbc(ii)%zparams(SIZE(yvarbc(ii)%zparams)))
    ydvarbc(ii)%zparams(:)=yvarbc(ii)%zparams(:)
    ALLOCATE(ydvarbc(ii)%aparam0(SIZE(yvarbc(ii)%aparam0)))
    ydvarbc(ii)%aparam0(:)=yvarbc(ii)%aparam0(:)
    ALLOCATE(ydvarbc(ii)%nhstfgdep(SIZE(yvarbc(ii)%nhstfgdep)))
    ydvarbc(ii)%nhstfgdep(:)=yvarbc(ii)%nhstfgdep(:)
    ydvarbc(ii)%qcparms(1:jpmxnqcparms)=yvarbc(ii)%qcparms(1:jpmxnqcparms)
  ENDDO

IF (lhook) CALL dr_hook('VarBCsetup:varbc_copy_table',1,zhook_handle)

END SUBROUTINE varbc_copy_table
!-----------------------------------------------------------------------------

END MODULE VARBC_setup
