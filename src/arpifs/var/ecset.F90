!OPTION! -Nfusion -O nounroll -O reorderrange=bblock
!OPTION! -pvctl noloopfusion -pvctl nocollapse -pvctl noouterunroll
SUBROUTINE ECSET(YDODB,KTSLOTNO,KOBTOT,KOFFTOT,KSETOT,KTYPOB,KLNSET,KMXBDY,KSUMBDY,KTSLSET,KMAPOMM,PZENITH,LDTHSAFE_REPLICATION)

!**** *ECSET* - PREPARATION OF THE NON-CORRELATED OBSERVATION SETS.
!****           IN THIS VERSION THE OBS SETS ARE PREPARED AND THEIR
!****           IDENTIFICATION STORED IN TABLES.

!     PURPOSE.
!     -------
!           PREPARE THE OBSERVATIONS SET  BY SET . ONE SET
!     CONTAINS UP TO NMXLEN OBSERVATIONS OF THE SAME TYPE. THE
!     PREPARATION INCLUDES THE EXTRACTION OF THE POSITION NUMBER
!     IN OBA FOR EACH OBSERVATION OF THE SET  AND STORAGE IN AN
!     AD HOC TABLE TO BE PASSED TO THE AD HOC ROUTINE TREATING THE
!     APPROPRIATE OBS TYPE ON THE APPROPRIATE PROCESSOR (DONE BY OBSV).

!     AUTHOR: JEAN PAILLEUX AND PATRICK MOLL
!     DATE  : 90-11-23

!     LANGUAGES
!     ---------

!     French and FORTRAN ; why not in Finnish, too ?

!     MODIFICATIONS
!     -------------

!     E.Andersson 010207 : Fully vectorized version.
!                          Sets defined according to SAT_data_groups
!        S. Saarinen   : 13-Jun-2002 KSETs cannot anymore span over timeslots
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        N.Bormann     23-Dec-2004 RARAD becomes LIMB; NLIMBGRP sets for LIMB
!        D.Tan         20-Mar-2007 Increase INGRP(7) for Aeolus
!        S. Saarinen   : 20-Sep-2007 KSETOT distribution across the MPL-tasks
!        S. Saarinen   : 28-Sep-2007 Sort GRPs within ITYPOB for better load balance
!        P. Lopez      : 09-Mar-2009 Added ground-based radar rain observations
!        M. Rennie     03-Jun-2011 Aeolus moved from PILOT to LIDAR
!        A. Inness     22-Sep-2011 Add new observation type ISAC
!        A. Geer       03-Jan-2012 Make all-sky radiances a separate obstype
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!        C. Lupu       19-Nov-2014  Updates to sensors and platform lists from rttov_consts
!        N. Bormann     2-Feb-2016  Make zenith available for radiances
!        A. Geer       23-Mar-2016 Merge ecset_thsafe back into this routine
!        F. Suzat      08-Apr-2018 Merge back 43t2bf to make canari running
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE MPL_MODULE,ONLY : MPL_GATHERV
USE YOMLUN   , ONLY : NULERR, NULOUT
USE YOMDIMO  , ONLY : NMXSET, NMXLEN, L_SPAN_KSETS_ACROSS_TSLOTS
USE YOMCMA   , ONLY : NMXOTP
<<<<<<< HEAD
USE YOMCT0   , ONLY : LELAM,LCANARI
USE YOMOBSET_THSAFE
USE YOMCOCTP , ONLY : NSYNOP, NAIREP, NSATOB, NDRIBU, NTEMP, NPILOT, NSATEM, &
=======
USE YOMCT0   , ONLY : LELAM
USE YOMCOCTP , ONLY : NSYNOP, NAIREP, NSATOB, NDRIBU, NTEMP, NPILOT, NSATEM, NGTHRB, &
>>>>>>> mf-CY46T1_bf.02
 & NPAOB, NSCATT, NRADAR, NLIMB, NGBRAD, NLIDAR, NRALT, NISAC, NALLSKY, NIMSIMS, NRAINGG
USE YOMANCS  , ONLY : RMDI
USE YOMDB
USE YOMCOSJO , ONLY : LTC
USE YOMSATS  , ONLY : SATGRP_TABLE, NSATGRP, &
 & SATOBGRP_TABLE,NSATOBGRP, CHMETHOD, MXMETHOD
USE RTTOV_CONST  , ONLY : NINST, INST_NAME
USE YOMLIMB  , ONLY : NLIMBGRP
USE YOMERSCA , ONLY : NSCATSNS
USE YOMMP0   , ONLY : NPROC, MYPROC
USE ECSORT_MIX,ONLY : KEYSORT
USE OML_MOD  , ONLY : OML_MAX_THREADS
<<<<<<< HEAD
USE QALORI   , ONLY : QCAOBSET
=======
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL
>>>>>>> mf-CY46T1_bf.02

IMPLICIT NONE

CLASS(DBASE), INTENT(INOUT)            :: YDODB
INTEGER(KIND=JPIM),INTENT(IN)          :: KTSLOTNO
INTEGER(KIND=JPIM),INTENT(IN)          :: KOBTOT 
INTEGER(KIND=JPIM),INTENT(IN)          :: KOFFTOT 
INTEGER(KIND=JPIM),INTENT(OUT)         :: KSETOT
INTEGER(KIND=JPIM),INTENT(OUT)         :: KTYPOB(:)
INTEGER(KIND=JPIM),INTENT(OUT)         :: KLNSET(:)
INTEGER(KIND=JPIM),INTENT(OUT)         :: KMXBDY(:)
INTEGER(KIND=JPIM),INTENT(OUT)         :: KSUMBDY(:)
INTEGER(KIND=JPIM),INTENT(OUT)         :: KTSLSET(:)
INTEGER(KIND=JPIM),INTENT(OUT),POINTER :: KMAPOMM(:,:)
REAL(KIND=JPRB),   INTENT(OUT),POINTER :: PZENITH(:,:)
LOGICAL, OPTIONAL, INTENT(IN)          :: LDTHSAFE_REPLICATION ! replicates behaviour of old ecset_thsafe, used in screen.f90

LOGICAL :: LL_BE_THSAFE, LL_EXTRA_LOAD_BALANCE, LL_SPAN_ACROSS_TSLOTS, LL_PRINT
INTEGER(KIND=JPIM) :: ITYPLIST(NMXOTP),IOTP_GRP(KOBTOT),INGRP(NMXOTP)
CHARACTER(LEN=8)   :: CLTYPNAME(NMXOTP)
LOGICAL   :: LLDONE(KOBTOT), LLNEWGRP
INTEGER(KIND=JPIM) :: ILISTLEN,ISET,IOTP
INTEGER(KIND=JPIM) :: IBINTAG,ICOUNT,IREST,INSET,ISTASET,IENDSET
INTEGER(KIND=JPIM) :: IGRP,IKSETOT,IC
INTEGER(KIND=JPIM) :: IGRPTOT,IGRPSCALE
INTEGER(KIND=JPIM) :: ISENSOR,IMETHOD,IMETHODGRP,ICODETYPE,ITYPOB,ISATID
INTEGER(KIND=JPIM) :: JOTP,JGRP,JOBS,JSET,JOBS2
INTEGER(KIND=JPIM) :: I_IN_SET
INTEGER(KIND=JPIM) :: IRET, IKEY, IMULTIKEY(2)
INTEGER(KIND=JPIM) :: IKSETOT_RECV(NPROC), IKSETOT_SEND(1)
INTEGER(KIND=JPIM) :: IRECVCOUNTS(NPROC), IKSETOT_SUM, JROC
REAL(KIND=JPRB)    :: ZSUMMA, ZSUMSQR, ZAVG, ZSTDEV, ZTMP
INTEGER(KIND=JPIM) :: INUMTSL, JT, ITSLOFF, I1, I2
INTEGER(KIND=JPIM), ALLOCATABLE :: JSTA(:), JEND(:), ISETIDX(:), IREVIDX(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSUMBDY(:), ZSETWT(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ISORTSETS(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ISORTSEQNO(:,:)
INTEGER(KIND=JPIM) :: INUMSETS, IMAX, ISTA_SATEM, IEND_SATEM
INTEGER(KIND=JPIM) :: IWT, IOBS, ISTAJOBS, IENDJOBS, ILOC(1)
REAL(KIND=JPRB)    :: ZLNSETS, ZAVGFILL, ZFILL, ZWT
CHARACTER(LEN=25)  :: CLOBSGRP
CHARACTER(LEN=100)  :: CLFORM(2)  
TYPE(IFS_DBASE_VIEW)   :: ROBSU
TYPE(LL)           :: WHERE_CONDS
INTEGER(KIND=JPIM) :: IDX
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "abortdb.intfb.h"
#include "abor1.intfb.h"
#include "settc.intfb.h"

!     -------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECSET',0,ZHOOK_HANDLE)
!     -------------------------------------------------------------
!*       1. INITIALIZE
!*          ----------

! Once upon a time, someone took a copy of ecset, hacked it for use in screening, called 
! it ecset_thsafe, and in a comment politely requested people to "Please keep this routine 
! always consistent with ecset.F90". Needless to say, 15 years later the two routines had 
! diverged and set construction was quite different in the observation operator and in 
! the screening. In a triumph of hope over experience, the OOPS refactoring tried to merge 
! back the hacked ecset_thsafe into ecset while preserving the historical differences to 
! maintain bit-reproducible results. Someone with time to spare in the future could experiment 
! with removing these distinctions completely. Note that all sets are threadsafe now. 
! These switches control the two approaches:
LL_BE_THSAFE=.FALSE.
IF(PRESENT(LDTHSAFE_REPLICATION)) LL_BE_THSAFE=LDTHSAFE_REPLICATION
IF(LL_BE_THSAFE) THEN
  ! Screening behaviour (e.g. screen/decis/black)
  LL_SPAN_ACROSS_TSLOTS=.FALSE.
  LL_EXTRA_LOAD_BALANCE=.FALSE.
  LL_PRINT=.FALSE.
ELSE
  ! Normal behaviour (e.g. TASKOB/HOP)
  LL_SPAN_ACROSS_TSLOTS=L_SPAN_KSETS_ACROSS_TSLOTS
  LL_EXTRA_LOAD_BALANCE=OML_MAX_THREADS()>1
  LL_PRINT=.TRUE.
ENDIF


!*          1.1   Initialize ODB

CALL GSTATS(1761,0)

CALL WHERE_CONDS%APPEND('$tslot',    REAL(KTSLOTNO,JPRB))
IRET = YDODB%SELECT('ecset', ROBSU, PARAMS_LL=WHERE_CONDS)
CALL ROBSU%SETUP_COL_POINTERS()

IF (IRET /= KOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*) 'For timeslot=',KTSLOTNO,' expecting =',KOBTOT, &
   & ', but got =',IRET  
  CALL ABORTDB('ECSET','INCONSISTENCIES FROM GETDB',IRET)
ENDIF

!*          1.1.1 Define parameters for TSLOT-loop to enforce only one TSLOT per KSET
!                 Needed for multipool approach of ODB
!                 Note: We assume that the 'ecset.sql' has been sorted w.r.t. TSLOT-parameter

IF (KTSLOTNO > 0) THEN
  INUMTSL = 1
  ALLOCATE(JSTA(INUMTSL))
  ALLOCATE(JEND(INUMTSL))
  JSTA(1) = 1
  JEND(1) = KOBTOT
  ITSLOFF = KTSLOTNO - 1 ! Used to offset the JT
ELSE
  IF(KOBTOT > 0) THEN
    INUMTSL = MAXVAL(ROBSU%INDEX%TIMESLOT(1:KOBTOT))
  ELSE
    INUMTSL = 0
  ENDIF
  ALLOCATE(JSTA(INUMTSL))
  ALLOCATE(JEND(INUMTSL))
  ITSLOFF = 0 ! Used to offset the JT
  JOBS=0
  DO JT=1,INUMTSL
!=== Note: We assume that the 'ecset.sql' has been sorted w.r.t. TSLOT-parameter
    IF (JT == 1) THEN
      IF (KOBTOT>0) THEN
        IC = COUNT(ROBSU%INDEX%TIMESLOT(1:KOBTOT) == JT+ITSLOFF)
      ELSE
        IC = 0
      ENDIF
    ELSE ! JT > 1
      IF (KOBTOT>0) THEN
        IC = COUNT(ROBSU%INDEX%TIMESLOT(JEND(JT-1)+1:KOBTOT) == JT+ITSLOFF)
      ELSE
        IC = 0
      ENDIF
    ENDIF
    JSTA(JT) = JOBS + 1
    JEND(JT) = JOBS + IC
    JOBS = JOBS + IC
  ENDDO
  IF (JOBS /= KOBTOT) THEN
    WRITE(NULERR,*) '*** ERROR IN ECSET: JOBS /= KOBTOT'
    WRITE(NULERR,*) '    JOBS, KOBTOT=',JOBS, KOBTOT
    WRITE(NULERR,*) '    In ecset.sql, dada possibly not sorted w.r.t. TSLOT-parameter'
    CALL ABORTDB('ECSET','FATAL PROGRAMMING ERROR',JOBS)
  ENDIF
ENDIF

WRITE(NULOUT,'(1x,a,2i6,i12)')'ECSET: KTSLOTNO, INUMTSL, KOBTOT=',KTSLOTNO, INUMTSL, KOBTOT
DO JT=1,INUMTSL
  WRITE(NULOUT,'(1x,a,2i6,2i12)')'>> JT, TIMESLOT#,  JSTA(JT), JEND(JT)=',&
   & JT, JT+ITSLOFF, JSTA(JT), JEND(JT)  
ENDDO
!CALL FLUSH(NULOUT)

!*          1.2   Define the order of processing

!     This list defines the reverse order in which the sets are 
!     processed in TASKOB.
!     We want the cheapest (scat) done last and the dearest (radiances) first.
!     For some observation types the obs_operators require that certain
!     subgroups are treated separately.
!     RTTOV for example, can only do one SatID at a time.

ITYPLIST( 1)=NIMSIMS  ; INGRP( 1)=1
ITYPLIST( 2)=NRALT    ; INGRP( 2)=1
ITYPLIST( 3)=NSCATT   ; INGRP( 3)=NSCATSNS
ITYPLIST( 4)=NAIREP   ; INGRP( 4)=1
ITYPLIST( 5)=NDRIBU   ; INGRP( 5)=1
ITYPLIST( 6)=NPAOB    ; INGRP( 6)=1
ITYPLIST( 7)=NSYNOP   ; INGRP( 7)=1
ITYPLIST( 8)=NGBRAD   ; INGRP( 8)=1
ITYPLIST( 9)=NSATOB   ; INGRP( 9)=NSATOBGRP
ITYPLIST(10)=NPILOT   ; INGRP(10)=1
ITYPLIST(11)=NLIDAR   ; INGRP(11)=1
ITYPLIST(12)=NTEMP    ; INGRP(12)=1
ITYPLIST(13)=NLIMB    ; INGRP(13)=NLIMBGRP
ITYPLIST(14)=NRADAR   ; INGRP(14)=1
ITYPLIST(15)=NISAC    ; INGRP(15)=1
ITYPLIST(16)=NSATEM   ; INGRP(16)=NSATGRP
ITYPLIST(17)=NALLSKY  ; INGRP(17)=NSATGRP
ITYPLIST(18)=NRAINGG  ; INGRP(18)=1
ILISTLEN=18

CLTYPNAME(NIMSIMS)='   IMSIMS'
CLTYPNAME(NRALT  )='    RALT'
CLTYPNAME(NSCATT )='   SCATT'
CLTYPNAME(NAIREP )='   AIREP'
CLTYPNAME(NDRIBU )='   DRIBU'
CLTYPNAME(NPAOB  )='    PAOB'
CLTYPNAME(NSYNOP )='   SYNOP'
CLTYPNAME(NGBRAD )='   GBRAD'
CLTYPNAME(NSATOB )='   SATOB'
CLTYPNAME(NPILOT )='   PILOT'
CLTYPNAME(NLIDAR )='   LIDAR'
CLTYPNAME(NTEMP ) ='    TEMP'
CLTYPNAME(NLIMB ) ='    LIMB'
CLTYPNAME(NRADAR )='   RADAR'
CLTYPNAME(NISAC)  ='    ISAC'
CLTYPNAME(NSATEM )='   SATEM'
CLTYPNAME(NALLSKY)='  ALLSKY'
CLTYPNAME(NRAINGG)='  RAINGG'

!*          1.3   The bins are charaterized by their ObsType/Group combination
!                 These will be called BinTags in the following

DO JOBS=1,KOBTOT
  IGRP    = ROBSU%HDR%AREATYPE(JOBS)
  IOTP_GRP(JOBS) = IGRP*100 + ROBSU%HDR%OBSTYPE(JOBS)
  LLDONE(JOBS)=.FALSE.
ENDDO

!*          1.4   LELAM does not want some data to belong to sets.

IF(LELAM) THEN
  IDX = ROBSU%GET_COLUMN_INDEX("trlat@hdr")
  IF (UBOUND (ROBSU%DATA, 2) >= IDX) THEN
  WHERE(ROBSU%HDR%TRLAT(1:KOBTOT) == RMDI)
    IOTP_GRP(1:KOBTOT) = RMDI
    LLDONE(1:KOBTOT)=.TRUE.
  ENDWHERE
ENDIF
ENDIF

!     -------------------------------------------------------------
!*       2. Divide into bins. Divide bins into sets. Vectorized.
!*          ----------------------------------------------------

KLNSET(:)=NMXLEN
KTSLSET(:) = -1
IKSETOT=0

!*          2.1   Loop ObsTypes and Groups
!                 Count bins and numbe of data in each bin.
!                 If bin contains more than NMXLEN data it is subdivided

IF (LL_SPAN_ACROSS_TSLOTS) INUMTSL = 1

DO JOTP=1,ILISTLEN
  IOTP=ITYPLIST(JOTP)
  DO JT=1,INUMTSL
    IF (LL_SPAN_ACROSS_TSLOTS) THEN
      I1 = 1
      I2 = KOBTOT
    ELSE
      I1 = JSTA(JT)
      I2 = JEND(JT)
    ENDIF
    IF (I2 - I1 + 1 <= 0) CYCLE ! DO JT=1,INUMTSL -loop
    DO JGRP=1,INGRP(JOTP)
      IBINTAG = JGRP*100 + IOTP

      ICOUNT=COUNT(IOTP_GRP(I1:I2) == IBINTAG)
      IF(ICOUNT == 0) CYCLE ! DO JGRP=1,INGRP(JOTP) -loop

      IF(ICOUNT <= NMXLEN) THEN
        INSET=1
        IREST=ICOUNT
      ELSE
        INSET=ICOUNT/NMXLEN
        IREST=MOD(ICOUNT,NMXLEN)
        IF(IREST /= 0) INSET=INSET+1
      ENDIF

!*          2.2   Start set number and
!                 and end set number

      ISTASET=IKSETOT+1
      IENDSET=IKSETOT+INSET
      IKSETOT=IENDSET
      IF(IKSETOT > NMXSET) THEN
        WRITE(NULERR,'(A,I10)')&
         & ' TOO MANY OBSERVATION SETS, INCREASE NMXSET IN YOMOBSET',NMXSET  
        CALL ABOR1('ECSET: NMXSET TOO SMALL')
      ENDIF

!*          2.3   Length of set, Type of observation in set, and a timeslot the set belongs to

      IF(IREST /= 0) KLNSET(IENDSET) = IREST
      KTYPOB(ISTASET:IENDSET) = IBINTAG
      IF (.NOT.LL_SPAN_ACROSS_TSLOTS) THEN
        KTSLSET(ISTASET:IENDSET) = JT+ITSLOFF
      ENDIF

!*          2.4   Record in ODB which set each obs belongs to.
!                 Create the so_called 'absolute obs number'.

      IC=0
      DO JOBS=I1,I2
        IF(IOTP_GRP(JOBS) == IBINTAG) THEN
          ISET=ISTASET+IC/NMXLEN
          ROBSU%INDEX%KSET(JOBS) = ISET
          LLDONE(JOBS)=.TRUE.
          IC=IC+1
        ENDIF
      ENDDO ! DO JOBS=I1,I2
    ENDDO ! DO JGRP=1,INGRP(JOTP)
  ENDDO ! DO JT=1,INUMTSL
ENDDO ! DO JOTP=1,ILISTLEN

DEALLOCATE(JSTA,JEND)

!     -------------------------------------------------------------
!*       3. NOT YET FINISHED
!*          ----------------

!*          3.1   Total number of sets created.

KSETOT = IKSETOT
KLNSET(KSETOT+1:NMXSET)=0

!*          3.2   Check that no obs have slipped through the net.
!                 If this happens, go and check the group-definitions in
!                 suobarea.F90, and the INGRP-list above.
ICOUNT = COUNT(LLDONE)
IF(ICOUNT /= KOBTOT) THEN
  WRITE(NULERR,*)'***Error in ECSET: NOT ALL DATA ASSIGNED TO A SET : KTSLOTNO,KOBTOT,KOFFTOT,ICOUNT=',&
   & KTSLOTNO,KOBTOT,KOFFTOT,ICOUNT  
  CALL ABOR1('ECSET: NOT ALL DATA ASSIGNED TO A SET')
ENDIF

ALLOCATE(ZSUMBDY(KSETOT))

IF(LL_EXTRA_LOAD_BALANCE) THEN

<<<<<<< HEAD
INUMT = OML_MAX_THREADS()
!IF (INUMT <= 1) GOTO 3000
=======
  ! Calculate total number of bodies in each set (ZSUMBDY). Used as weight within each KTYPOB (GRP) to 
  ! create better load balance within a GRP. All this hassle will be skipped if # of OpenMP threads is not > 1.
>>>>>>> mf-CY46T1_bf.02

IDX = ROBSU%GET_COLUMN_INDEX("LINKLEN(body)@hdr")
DO JSET=1,KSETOT
  ZSUMBDY(JSET)= SUM(ROBSU%DATA(1:KOBTOT,IDX),   &
   & MASK=ROBSU%INDEX%KSET(1:KOBTOT) == JSET)
ENDDO

ALLOCATE(ZSETWT(KSETOT,4))

DO JSET = 1,KSETOT
  ZSETWT(JSET,1) = JSET
  ZSETWT(JSET,2) = ZSUMBDY(JSET)
  ZSETWT(JSET,3) = KTYPOB(JSET)
ENDDO

ISTA_SATEM = 0
IEND_SATEM = 0

LLNEWGRP = .TRUE.
INUMSETS = 0
I1 = 1
I2 = 0
IGRP = 0

IKEY = 2
DO JSET = 1,KSETOT
  ITYPOB = MOD(KTYPOB(JSET),100)
  IF (ITYPOB == NSATEM) THEN
    IF (ISTA_SATEM == 0) ISTA_SATEM = JSET
    IEND_SATEM = JSET
  ENDIF
  IF (LLNEWGRP) THEN
    LLNEWGRP = .FALSE.
    I1 = JSET
    IGRP = IGRP + 1
  ENDIF
  ZSETWT(JSET,4) = IGRP
  INUMSETS = INUMSETS + 1
  IF (JSET < KSETOT) THEN
    IF (KTYPOB(JSET) /= KTYPOB(JSET+1)) THEN
      I2 = I1 + INUMSETS - 1
      IF (INUMSETS > 1) CALL KEYSORT(IRET,ZSETWT(I1:I2,:),INUMSETS,KEY=IKEY)
      LLNEWGRP = .TRUE.
      INUMSETS = 0
    ENDIF
  ENDIF
ENDDO

IF (INUMSETS > 0) THEN
  I2 = I1 + INUMSETS - 1
  IF (INUMSETS > 1) CALL KEYSORT(IRET,ZSETWT(I1:I2,:),INUMSETS,KEY=IKEY)
ENDIF

!*          3.7   Continue to re-arrange SATEMs so that most expensive SATEM-groups come last.
!                 This is done because cost of SATEMs dominate in TASKOB/TASKOBTL/TASKOBAD -routines.
!                 For simplicity we assume that cost of each body-entry (i.e. unit weight) is the same
!                 -- regardless of sensor/codetype within SATEMs; in reality this is of course not true.

IF (ISTA_SATEM < IEND_SATEM) THEN

  IGRPTOT = IGRP
  IGRPSCALE = LOG10(DBLE(MAX(1,IGRPTOT))) + 1
  IGRPSCALE = 10**IGRPSCALE ! the next highest power of ten for scaling

  LLNEWGRP = .TRUE.
  INUMSETS = 0
  I1 = 1
  I2 = 0

  DO JSET = ISTA_SATEM, IEND_SATEM
    IF (LLNEWGRP) THEN
      LLNEWGRP = .FALSE.
      I1 = JSET
    ENDIF
    INUMSETS = INUMSETS + 1
    IF (JSET < IEND_SATEM) THEN
      IF (ZSETWT(JSET,4) /= ZSETWT(JSET+1,4)) THEN
        I2 = I1 + INUMSETS - 1
        ZWT = INT(SUM(ZSUMBDY(I1:I2)))
        ZSETWT(I1:I2,4) = ZWT + ZSETWT(I1:I2,4)/IGRPSCALE
        LLNEWGRP = .TRUE.
        INUMSETS = 0
      ENDIF
    ENDIF
  ENDDO

  IF (INUMSETS > 0) THEN
    I2 = I1 + INUMSETS - 1
    ZWT = INT(SUM(ZSUMBDY(I1:I2)))
    ZSETWT(I1:I2,4) = ZWT + ZSETWT(I1:I2,4)/IGRPSCALE
  ENDIF

  I1 = ISTA_SATEM
  I2 = IEND_SATEM
  INUMSETS = I2 - I1 + 1
  IMULTIKEY(1) = 4 ! A decimal number : group_weight.grp_number
  IMULTIKEY(2) = 2 ! Actual weight of a given set
  CALL KEYSORT(IRET,ZSETWT(I1:I2,:),INUMSETS,MULTIKEY=IMULTIKEY(1:2))

ENDIF ! IF (ISTA_SATEM < IEND_SATEM) THEN

!*          3.6   Update KSET-lists, ROBSU's @ MDB_KSET_AT_INDEX and close ODB.
!                 After this we should have reasonably better load balance
!                 in TASKOB/TASKOBTL/TASKOBAD OpenMP-loop than before.

ALLOCATE(ISETIDX(KSETOT))
ISETIDX(1:KSETOT) = ZSETWT(1:KSETOT,1)

KTYPOB(1:KSETOT) = KTYPOB(ISETIDX(1:KSETOT))
KLNSET(1:KSETOT) = KLNSET(ISETIDX(1:KSETOT))
ZSUMBDY(1:KSETOT) = ZSUMBDY(ISETIDX(1:KSETOT))
  IF (.NOT.LL_SPAN_ACROSS_TSLOTS) THEN
  KTSLSET(1:KSETOT) = KTSLSET(ISETIDX(1:KSETOT))
ENDIF

ALLOCATE(IREVIDX(KSETOT)) ; IREVIDX(:) = 0

!OCL NOVREC
DO JSET = 1,KSETOT
  ISET = ISETIDX(JSET)
  IREVIDX(ISET) = JSET
ENDDO

DO JOBS=1,KOBTOT
  ISET = ROBSU%INDEX%KSET(JOBS)
  IF (ISET >= 1 .AND. ISET <= KSETOT) THEN
    ROBSU%INDEX%KSET(JOBS) = IREVIDX(ISET)
  ENDIF
ENDDO

DEALLOCATE(ZSETWT,ISETIDX,IREVIDX)

IMAX = 5
  IF (.NOT.LL_SPAN_ACROSS_TSLOTS) IMAX = IMAX + 1
ALLOCATE(ISORTSETS(KOBTOT,IMAX))

IDX = ROBSU%GET_COLUMN_INDEX("LINKLEN(body)@hdr")
DO JOBS=1,KOBTOT
  ISET = ROBSU%INDEX%KSET(JOBS)
  IWT = ROBSU%DATA(JOBS,IDX)
  ISORTSETS(JOBS,1) = JOBS ! Pointer to ROBSU
  ISORTSETS(JOBS,2) = ISET ! Current set number
  ISORTSETS(JOBS,3) = ISET ! New set number (the hassle below)
  ISORTSETS(JOBS,4) = IWT  ! weight i.e. body.length of this (lat,lon)
  ISORTSETS(JOBS,5) = KTYPOB(ISET) ! Save obsgrp
    IF (.NOT.LL_SPAN_ACROSS_TSLOTS) THEN
    ISORTSETS(JOBS,6) = KTSLSET(ISET) ! Save timeslot
  ENDIF
ENDDO

IMULTIKEY(1) =  2 ! W.r.t. current set number
IMULTIKEY(2) =  1 ! JOBS
CALL KEYSORT(IRET,ISORTSETS(1:KOBTOT,:),KOBTOT,MULTIKEY=IMULTIKEY(1:2))

LLNEWGRP = .TRUE.
INUMSETS = 0
I1 = 1
I2 = 0

ISTAJOBS = 1
IENDJOBS = 0

IMULTIKEY(1) = -4 ! Largest weight first ; within a GRP of course
IMULTIKEY(2) =  1 ! JOBS

DO JSET = 1,KSETOT
  IF (LLNEWGRP) THEN
    LLNEWGRP = .FALSE.
    I1 = JSET
  ENDIF
  INUMSETS = INUMSETS + 1
  IF (JSET < KSETOT) THEN
    IF (KTYPOB(JSET) /= KTYPOB(JSET+1)) THEN
      I2 = I1 + INUMSETS - 1
      IENDJOBS = ISTAJOBS + SUM(KLNSET(I1:I2)) - 1
      IF (INUMSETS > 1) THEN
        ICOUNT = IENDJOBS - ISTAJOBS + 1
        CALL KEYSORT(IRET,ISORTSETS(ISTAJOBS:IENDJOBS,:),ICOUNT,MULTIKEY=IMULTIKEY(1:2))
      ENDIF
      !-- Shuffle sets in a round robin fashion (note: the largest weight is now first)
      DO JOBS=ISTAJOBS,IENDJOBS
        ISET = I1 + MOD(JOBS - ISTAJOBS, INUMSETS) ! New set number
        ISORTSETS(JOBS,3) = ISET
      ENDDO
      ISTAJOBS = IENDJOBS + 1
      LLNEWGRP = .TRUE.
      INUMSETS = 0
    ENDIF
  ENDIF
ENDDO

IF (INUMSETS > 0) THEN
  I2 = I1 + INUMSETS - 1
  IENDJOBS = ISTAJOBS + SUM(KLNSET(I1:I2)) - 1
  IF (INUMSETS > 1) THEN
    ICOUNT = IENDJOBS - ISTAJOBS + 1
    CALL KEYSORT(IRET,ISORTSETS(ISTAJOBS:IENDJOBS,:),ICOUNT,MULTIKEY=IMULTIKEY(1:2))
  ENDIF
  !-- Shuffle sets in a round robin fashion (note: the largest weight is now first)
  DO JOBS=ISTAJOBS,IENDJOBS
    ISET = I1 + MOD(JOBS - ISTAJOBS, INUMSETS) ! New set number
    ISORTSETS(JOBS,3) = ISET
  ENDDO
ENDIF

!-- Update ROBSU's KSET again

!OCL NOVREC
DO JOBS=1,KOBTOT
  IOBS = ISORTSETS(JOBS,1)
  ISET = ISORTSETS(JOBS,3) ! New set number
  ROBSU%INDEX%KSET(IOBS) = ISET
ENDDO

!-- Update MNLSET & KTYPOB and -- if necessary -- KTSLSET 
DO JSET=1,KSETOT
  ICOUNT = COUNT(ISORTSETS(1:KOBTOT,3) == JSET)
  KLNSET(JSET) = ICOUNT
  IF (ICOUNT > 0) THEN
    ILOC = MINLOC(ISORTSETS(1:KOBTOT,3),ISORTSETS(1:KOBTOT,3) == JSET)
    IOBS = ILOC(1)
    KTYPOB(JSET) = ISORTSETS(IOBS,5)
      IF (.NOT.LL_SPAN_ACROSS_TSLOTS) THEN
      KTSLSET(JSET) = ISORTSETS(IOBS,6)
    ENDIF
  ELSE ! Should be impossible to enter here ...
    KTYPOB(JSET) = 0
      IF (.NOT.LL_SPAN_ACROSS_TSLOTS) THEN
      KTSLSET(JSET) = 0
    ENDIF
  ENDIF
ENDDO

  DEALLOCATE(ISORTSETS)

ENDIF

IDX = ROBSU%GET_COLUMN_INDEX("LINKLEN(body)@hdr")
DO JSET=1,KSETOT
  KMXBDY(JSET) = MAXVAL(ROBSU%DATA(1:KOBTOT,IDX), &
  & MASK=ROBSU%INDEX%KSET(1:KOBTOT) == JSET)
  KSUMBDY(JSET)= SUM(ROBSU%DATA(1:KOBTOT,IDX),   &
  & MASK=ROBSU%INDEX%KSET(1:KOBTOT) == JSET)
  ZSUMBDY(JSET) = KSUMBDY(JSET)
ENDDO

IF(.NOT.ASSOCIATED(KMAPOMM) .OR. .NOT.ASSOCIATED(PZENITH)) THEN
  ALLOCATE(KMAPOMM(MAXVAL(KLNSET),KSETOT))
<<<<<<< HEAD
  ALLOCATE(ISORTSEQNO(MAXVAL(KLNSET),3))
  IF(LCANARI .AND. .NOT.ALLOCATED(QCAOBSET)) ALLOCATE(QCAOBSET(NMXSET,NMXLEN))
=======
  ALLOCATE(PZENITH(MAXVAL(KLNSET),KSETOT))
  ALLOCATE(ISORTSEQNO(MAXVAL(KLNSET),3))
>>>>>>> mf-CY46T1_bf.02

  ! AJGDB KSETOT by kobtot scaling - but hopefully it doesn't matter.
  DO ISET=1,KSETOT
    I_IN_SET=0
    DO JOBS=1,KOBTOT 
      IF(I_IN_SET >= KLNSET(ISET)) EXIT ! full set already
      IF(ISET == ROBSU%INDEX%KSET(JOBS)) THEN 
        I_IN_SET=I_IN_SET+1
<<<<<<< HEAD
        IOBS = ISORTSETS(JOBS,1)
        ISORTSEQNO(I_IN_SET,1) = ROBSU(IOBS,MDBONM)        
        ISORTSEQNO(I_IN_SET,2) = ROBSU(IOBS,MDB_MAPOMM_AT_INDEX)
        ISORTSEQNO(I_IN_SET,3) = JOBS
!        IF(LCANARI) QCAOBSET(ISET,I_IN_SET)=JOBS
=======
        ISORTSEQNO(I_IN_SET,1) = ROBSU%HDR%SEQNO(JOBS)        
        ISORTSEQNO(I_IN_SET,2) = ROBSU%INDEX%MAPOMM(JOBS)
        ISORTSEQNO(I_IN_SET,3) = JOBS
>>>>>>> mf-CY46T1_bf.02
      ENDIF
    ENDDO
    
    ! Ensure ordering by SEQNO to replicate the ordering in hop
    CALL KEYSORT(IRET,ISORTSEQNO(1:KLNSET(ISET),:),KLNSET(ISET))
    KMAPOMM(1:KLNSET(ISET),ISET) = ISORTSEQNO(1:KLNSET(ISET),2)
    IF(LCANARI) QCAOBSET(ISET,1:KLNSET(ISET)) = ISORTSEQNO(1:KLNSET(ISET),3)

  ENDDO
  
  DEALLOCATE(ISORTSEQNO)
<<<<<<< HEAD
!ELSE
=======
ELSE
!  The abort below has to be commented/avoided e.g. in MF EDA (AEARP)
!  (according to previous tests in cy43)
>>>>>>> mf-CY46T1_bf.02
!  CALL ABOR1('ECSET AJGDB: no worries, but this is not how things are supposed to work!')
ENDIF

IF(ALLOCATED(ROBSU%DATA))   IRET = YDODB%PUT(ROBSU)

CALL GSTATS(1761,1)



!*          Fill zenith angle for obstype NSATEM

DO JSET=1,KSETOT
  PZENITH(1:KLNSET(JSET),JSET) = RMDI
  ITYPOB = MOD(KTYPOB(JSET),100)
  IF(ITYPOB == NSATEM)THEN
    IGRP = KTYPOB(JSET)/100

    IF(SATGRP_TABLE(IGRP)%CODETYPE == NGTHRB)THEN

      CALL WHERE_CONDS%APPEND('$kset', REAL(JSET,JPRB))
      IRET = YDODB%SELECT('ecset_sat', ROBSU, PARAMS_LL=WHERE_CONDS)
      CALL ROBSU%SETUP_COL_POINTERS()

      IF (IRET /= KLNSET(JSET)) THEN
        WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
        WRITE(NULERR,*) 'For timeslot=',KTSLOTNO,' and set =',JSET,&
          & ', expecting =',KLNSET(JSET), ', but got =',IRET  
        CALL ABORTDB('ECSET','INCONSISTENCIES FROM GETDB FOR SATEM',IRET)
      ENDIF

      IOBS = 0
      DO JOBS=1, KLNSET(JSET)
        DO JOBS2=1, KLNSET(JSET)
          IOBS = IOBS + 1
          IF(IOBS > KLNSET(JSET)) IOBS = 1
          IF(NINT(ROBSU%INDEX%MAPOMM(IOBS)) == KMAPOMM(JOBS,JSET))THEN
            PZENITH(JOBS,JSET) = ROBSU%SAT%ZENITH(IOBS)
            EXIT
          ENDIF
        ENDDO
      ENDDO

      IF(ALLOCATED(ROBSU%DATA))   IRET = YDODB%PUT(ROBSU)
    ENDIF
  ENDIF  
ENDDO

!*          3.7   Print (more comprehensive output)

IF(LL_PRINT) THEN

 WRITE(NULOUT,*) '  '
 WRITE(NULOUT,*) ' KSET DEFINITION: KSETOT, NMXLEN=',KSETOT,NMXLEN
 WRITE(NULOUT,*) '  '

CLOBSGRP = ' '
INUMSETS = 0
ZLNSETS = 0
ZAVGFILL = 0
IMAX = 0
ZWT = 0

WRITE(NULOUT,"('   KSET# TYPE# TYPENAME',20X,'OBSGRP KTYPOB KLNSET FILL-% KMXBDY',7X,'WEIGHT')")
CLFORM(1)="(A2,I6,1X,I5,1X,A8,1X,A25,1X,I6,1X,I6,1X,F6.1,1X,I6,1X,I12)"
CLFORM(2)="(A,':',I5.5,'.',I3.3,'.',I3.3,'.',I2.2)"

DO JSET = 1,KSETOT
  ITYPOB = MOD(KTYPOB(JSET),100)

  IF (CLOBSGRP == ' ') THEN
    IF (ITYPOB == 7) THEN ! ATOVS
      IGRP = KTYPOB(JSET)/100
      ISENSOR = SATGRP_TABLE(IGRP)%SENSOR
      ICODETYPE = SATGRP_TABLE(IGRP)%CODETYPE
      ISATID = SATGRP_TABLE(IGRP)%BUFRID
      IF (ISENSOR >= 0 .AND. ISENSOR <= NINST-1) THEN
        WRITE(CLOBSGRP,CLFORM(2)) &
             & TRIM(INST_NAME(ISENSOR)),ISATID,ISENSOR,ICODETYPE,ITYPOB
      ELSE
        WRITE(CLOBSGRP,CLFORM(2)) &
             & '<UNDEF>',ISATID,ISENSOR,ICODETYPE,ITYPOB
      ENDIF
    ELSEIF (ITYPOB == 3) THEN ! SATOB
      IGRP = KTYPOB(JSET)/100
      IMETHOD = SATOBGRP_TABLE(IGRP)%METHOD
      IMETHODGRP = MOD(IMETHOD,100)
      ICODETYPE = SATOBGRP_TABLE(IGRP)%CODETYPE
      ISATID = SATOBGRP_TABLE(IGRP)%BUFRID
      IF (IMETHOD >= 0 .AND. IMETHODGRP <= MXMETHOD) THEN
        WRITE(CLOBSGRP,CLFORM(2)) &
             & TRIM(CHMETHOD(IMETHODGRP)),ISATID,IMETHOD,ICODETYPE,ITYPOB
      ELSE
        WRITE(CLOBSGRP,CLFORM(2)) &
             & '<UNDEF>',ISATID,IMETHOD,ICODETYPE,ITYPOB
      ENDIF
    ELSE ! ANY OTHER OBS.TYPE
      WRITE(CLOBSGRP,'(I2.2)') ITYPOB
    ENDIF
  ENDIF

  ZFILL = (KLNSET(JSET) * 100.0_JPRB)/NMXLEN
  WRITE(NULOUT,CLFORM(1)) '  ',JSET, ITYPOB, CLTYPNAME(ITYPOB), TRIM(CLOBSGRP), &
        & KTYPOB(JSET), KLNSET(JSET), ZFILL, KMXBDY(JSET), KSUMBDY(JSET)

  INUMSETS = INUMSETS + 1
  ZLNSETS = ZLNSETS + KLNSET(JSET)
  ZAVGFILL = ZAVGFILL + ZFILL
  IMAX = MAX(IMAX, KMXBDY(JSET))
  ZWT = ZWT + ZSUMBDY(JSET)

  IF (JSET < KSETOT) THEN
    IF (KTYPOB(JSET) /= KTYPOB(JSET+1)) THEN
      ZAVGFILL = ZAVGFILL / INUMSETS
      WRITE(NULOUT,CLFORM(1)) '=>',INUMSETS, ITYPOB, CLTYPNAME(ITYPOB), TRIM(CLOBSGRP), &
           & KTYPOB(JSET), INT(ZLNSETS), ZAVGFILL, IMAX, INT(ZWT)
      CLOBSGRP = ' '
      INUMSETS = 0
      ZLNSETS = 0
      ZAVGFILL = 0
      IMAX = 0
      ZWT = 0
    ENDIF
  ENDIF
ENDDO

IF (INUMSETS > 0) THEN
  JSET = KSETOT
  ZAVGFILL = ZAVGFILL / INUMSETS
  WRITE(NULOUT,CLFORM(1)) '=>',INUMSETS, ITYPOB, CLTYPNAME(ITYPOB), TRIM(CLOBSGRP), &
       & KTYPOB(JSET), INT(ZLNSETS), ZAVGFILL, IMAX, INT(ZWT)
ENDIF

!*          3.8   Print out KSETOT distribution across the MPL-tasks
IF (NPROC > 1) THEN
  IKSETOT_SEND(1) = KSETOT
  IRECVCOUNTS(:) = SIZE(IKSETOT_SEND) 
  IKSETOT_RECV(:) = 0

  CALL GSTATS(638,0)
  CALL MPL_GATHERV(IKSETOT_SEND(:),KROOT=1, &
       & KRECVBUF=IKSETOT_RECV(:),KRECVCOUNTS=IRECVCOUNTS(:), &
       & CDSTRING='ECSET')
  CALL GSTATS(638,1)

  IF (MYPROC == 1) THEN
    IKSETOT_SUM = SUM(IKSETOT_RECV(:))
    ZSUMMA = 0
    ZSUMSQR = 0
    DO JROC=1,NPROC
      ZTMP = IKSETOT_RECV(JROC)
      ZSUMMA = ZSUMMA + ZTMP
      ZSUMSQR = ZSUMSQR + ZTMP * ZTMP
    ENDDO
    ZAVG = ZSUMMA/NPROC
    ZSTDEV = ZSUMSQR - (ZSUMMA * (ZSUMMA/NPROC))
    ZSTDEV = SQRT(ZSTDEV/(NPROC-1))
    WRITE(NULOUT,*) '*** KSETOT distribution across the MPL-tasks : NPROC=',NPROC
    DO JROC=1,NPROC
      WRITE(NULOUT,'(1X,A,I5,A,I12)') 'PE#',JROC,' : KSETOT =',IKSETOT_RECV(JROC)
    ENDDO
    WRITE(NULOUT,'(1X,A,I12)') '>sum(KSETOT)   =',IKSETOT_SUM
    WRITE(NULOUT,'(1X,A,I12)') '>avg(KSETOT)   =',NINT(ZAVG)
    WRITE(NULOUT,'(1X,A,I12)') '>stdev(KSETOT) =',NINT(ZSTDEV)
  ENDIF ! IF (MYPROC == 1) THEN
ENDIF ! IF (NPROC > 1) THEN

ENDIF

CALL WHERE_CONDS%DESTROY()
DEALLOCATE(ZSUMBDY)

!     -------------------------------------------------------------
!*       4. PREPARE FOR TIME CORRELATION
!*          ----------------------------

!-- This is always safe to call, since ABNOBs are now set 
!   once per execution in SUOBSADDR for all timeslots
IF (LTC) CALL SETTC

IF (LHOOK) CALL DR_HOOK('ECSET',1,ZHOOK_HANDLE)

END SUBROUTINE ECSET
