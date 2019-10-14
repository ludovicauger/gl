SUBROUTINE SUAMV(YDJOT)
!**** *SUAMV - Sets up additional parameters for AMV/SATOBs
!              AMVs/SATOBs

!     Niels Bormann     ECMWF        22/06/2001

!     PURPOSE
!     -------
!     Set up
!     1) SATOBGRP_TABLE for SATOB/AMV observation sets.
!     2) Set up other info, e.g., regarding AMV/SATOB bias correction.

!**   INTERFACE
!     ---------
!     *CALL* *SUAMV*

!     suamv is called by suobs.

!     METHOD
!     ------
!     The SATOBRGP_TABLE is set up based on an ODB request, providing
!     sets of computational method, type, and satellite.

!     An AMV/SATOB info file is read (if provided) which allows
!     the control of the AMV/SATOB height reassignment, the
!     observation operator, and other parameters, for each
!     AMV/SATOB group. This info file is an ASCII file,
!     and it consists of subsequent blocks of the following,
!     one for each correction model: 

!     A suite of parameters is set between "&amv_pcor_in" and "/",
!     in the usual FORTRAN-90 namelist way. These parameters are:
!     isat_id            : The (BUFR) satellite ID of the group affected.
!     icomp_method_number: The "computational method" for the group affected.
!     clobs_oper:          A string describing the observation operator 
!                          to be used. Valid options are: 
!                          "Single level" (default), "Gauss average"
!                          "RT average"
!     zsigma:              The sigma [Pa] to be used in the "Gauss average"
!                          Default: 5000.0 Pa
!     zsat_lon:            Longitude of the sub-satellite point
!     ipreds:              Number of predictors used for height reassignment
!                          for this group. Default: 0 (= height reassignment
!                          is switched off, but predictor calculation is
!                          switched on)
!     clpred_names:        Names of the predictors used (e.g., 'tb','shear'...
!                          see routine amv_reassign for the implemented 
!                          predictors)
!     (For testing purposes:)
!     zrejmod_factor:      FG check limits factor (default: 1.)
!     zoerr_factor:        Obs error tuning factor (default: 1.)

!     The regression coefficients for the height reassignment are given 
!     after the keyword BEGIN REGRESSIONS. The date interval (2 integers 
!     yyyymmdd) for which the coefficients are valid is given first, 
!     then the intercept, then the coefficients for the predictors, 
!     in the order of their names given in clpred_names above.

!     Things outside "&amv_pcor_in" and "/" and before "BEGIN REGRESSIONS"
!     will be ignored.

!     EXTERNALS
!     ---------
!     getdb - get data from ODB
!     putdb - put data back to ODB

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        N.Bormann     14-Nov-2007 Adjustments for AVHRR winds 
!        Y.Tremolet    29-May-2008 Print Jo table by bins
!        N.Bormann     1-Nov-2010  Activate slow speed check for MODIS AMVs
!        A.Geer        29-Nov-2010 Event and status summary in JO diag table
!        K.Salonen     1-Apr-2011 Call to amv_read_oberror
!        C Payan         Sep 2014 *GEOSATN variables renamed *AMV_VC, base 40_op2.03
!   definitions revision cleaner and more logical?
!---------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARDIMO  , ONLY : JPXVAR
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_AMV_REASSIGN, ONLY : TPC_INFO, NPC_INFO, &
 & JPMAX_NAM_LEN, JPMAX_NPREDS, AMV_PC_INFO, JPMAX_REGFILES
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMANA   , ONLY : NANDAT
USE YOMANCS  , ONLY : NMDI
USE YOMVAR   , ONLY : LAMV_REASSIGN_PASSIVE
USE YOMSATS  , ONLY : SATOBGRP_TABLE, NSATOBGRP, MXAMV_VC, CHAMV_VC, CHMETHOD,&
 & MXMETHOD  
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCOCTP , ONLY : NSATOB, CCMOOTP
USE YOMNMEV  , ONLY : NODEV1
USE YOMDB

IMPLICIT NONE

TYPE(JO_TABLE), INTENT(INOUT)     :: YDJOT

! Local parameters
CHARACTER(LEN=13) :: CLAMV_REASSIGN_INFO='amv_bias_info'
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77

! Local variables
TYPE(AMV_PC_INFO), ALLOCATABLE, DIMENSION(:)   :: YL_TMP_PC_INFO ! Temporary 
!                                           storage for reassignment info
INTEGER(KIND=JPIM)             :: ISTAT                    ! I/O status
INTEGER(KIND=JPIM)             :: IDATE_ST, IDATE_END      ! YYYYMMDD read in
INTEGER(KIND=JPIM)             :: JCOR
CHARACTER(LEN=256)     :: CLDUM
LOGICAL, ALLOCATABLE, DIMENSION(:)   :: LLGOOD_PC_INFO
LOGICAL               :: LLFILEOK
INTEGER(KIND=JPIM)    :: IDCHANNEL_PER_METHOD
CHARACTER(LEN=8)      :: CLIDCHANNEL_PER_METHOD

INTEGER(KIND=JPIM) :: IRET_SATOB,IMETHOD,INFO(1),ILEN,ICDTYP,ICDTYP_LAST,J
INTEGER(KIND=JPIM) :: IAMV_VC,ISATPOLORGEO

! Namelist variables
INTEGER(KIND=JPIM)                   :: ISAT_ID          ! SATID for which cor. is valid
INTEGER(KIND=JPIM)                   :: ICOMP_METHOD_NUMBER! Comp. method number
INTEGER(KIND=JPIM)                   :: IPREDS             ! Number of predictors used
CHARACTER(LEN=JPMAX_NAM_LEN),       &
 & DIMENSION(JPMAX_NPREDS)           :: CLPRED_NAMES       ! Names of predictors used  
REAL(KIND=JPRB)                      :: ZSAT_LON           ! Longitude of satellite
LOGICAL                              :: LLOW_SPD_CHECK     ! Exclude low wind speeds on/off
CHARACTER(LEN=32)                    :: CLOBS_OPER         ! Obs operator method
REAL(KIND=JPRB)                      :: ZSIGMA             ! Sigma used for obs operator
REAL(KIND=JPRB)                      :: ZREJMOD_FACTOR     ! Factor for fg check tuning
REAL(KIND=JPRB)                      :: ZOERR_FACTOR       ! Factor for obs error tuning
REAL(KIND=JPRB) :: ZHOOK_HANDLE

NAMELIST  /AMV_PCOR_IN/  ISAT_ID, ICOMP_METHOD_NUMBER, IPREDS,&
 & CLPRED_NAMES, ZSAT_LON, CLOBS_OPER, ZSIGMA,LLOW_SPD_CHECK,ZREJMOD_FACTOR,&
 & ZOERR_FACTOR  

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "abortdb.intfb.h"
#include "abor1.intfb.h"
#include "amv_read_oberror.intfb.h"


#include "openmp_obs.h"


!========================================================

!*       1. SET UP LOGISTIC PARAMETERS FOR SATOB COMPUTATIONS
!           -------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUAMV',0,ZHOOK_HANDLE)
IRET_SATOB = 0
NSATOBGRP=0
YDJOT%JOT(NSATOB)%SIZE=0

!     1.1.1 ODB is asked to deliver a unique list of
!           satid, codetype and comp_method, for obstype=satob.

CALL GSTATS(1785,0)
CALL GETDB('GETSATOBID', 0, IRET_SATOB, INFO, 0, -1,-1,-1,-1,-1,-1)
CALL GSTATS(1785,1)

!     1.1.2 The ROBSU-array may contain duplicates; one per PE
!           The duplicates are removed in this loop.
ILEN=0
IF(IRET_SATOB > 0) THEN
  ICDTYP_LAST=ROBSU(1,MDB_CODETYPE_AT_HDR)
  ILEN=1
ENDIF
DO J=2,IRET_SATOB
  ICDTYP=ROBSU(J,MDB_CODETYPE_AT_HDR)
  IF(ROBSU(J,MDB_SATID_AT_SAT) /= ROBSU(ILEN,MDB_SATID_AT_SAT) .OR. &
     & ICDTYP                    /= ICDTYP_LAST .OR. &
     & ROBSU(J,MDBSBCMM)         /= ROBSU(ILEN,MDBSBCMM) ) THEN  
    ILEN=ILEN+1
    ROBSU(ILEN,MDB_SATID_AT_SAT)   =ROBSU(J,MDB_SATID_AT_SAT)
    ROBSU(ILEN,MDB_CODETYPE_AT_HDR)=ROBSU(J,MDB_CODETYPE_AT_HDR)
    ROBSU(ILEN,MDBSBCMM)           =ROBSU(J,MDBSBCMM)
    ICDTYP_LAST=ROBSU(ILEN,MDB_CODETYPE_AT_HDR)
  ENDIF
ENDDO
NSATOBGRP=ILEN

WRITE(NULOUT,*) 'SUAMV: NSATOBGRP=',NSATOBGRP
IF(NSATOBGRP > 99)THEN
  WRITE(NULERR,*)'***PROGRAMMING ERROR IN SUAMV: NSATOBGRP > 99'
  CALL ABORTDB('SUAMV','NSATOBGRP > 99',NSATOBGRP)
ENDIF

ALLOCATE(SATOBGRP_TABLE(NSATOBGRP))
ALLOCATE(YDJOT%JOT(NSATOB)%JOST(NSATOBGRP))
YDJOT%JOT(NSATOB)%SIZE=NSATOBGRP
YDJOT%JOT(NSATOB)%NAME=CCMOOTP(NSATOB)
YDJOT%NJOTTSZ = YDJOT%NJOTTSZ + NSATOBGRP*YDJOT%NJOTISZ

DO J=1,NSATOBGRP
  ICDTYP=ROBSU(J,MDB_CODETYPE_AT_HDR)
  IMETHOD=ROBSU(J,MDBSBCMM)

  SATOBGRP_TABLE(J)%BUFRID   = ROBSU(J,MDB_SATID_AT_SAT)
  SATOBGRP_TABLE(J)%CODETYPE = ICDTYP
  SATOBGRP_TABLE(J)%METHOD   = IMETHOD
  SATOBGRP_TABLE(J)%SATGROUP = J
  SATOBGRP_TABLE(J)%OBS_OPER = 'Single level'
! Boxcar average implemeted, but remains passive
!  SATOBGRP_TABLE(J)%obs_oper = 'Boxcar average'
  SATOBGRP_TABLE(J)%LOW_SPD_CHECK = .FALSE.
  SATOBGRP_TABLE(J)%SIGMA    = 0.0_JPRB
  SATOBGRP_TABLE(J)%ZREJMOD_FACTOR = 1.0_JPRB
  SATOBGRP_TABLE(J)%OERR_FACTOR = 1.0_JPRB
  SATOBGRP_TABLE(J)%IPCOR = 0

  SATOBGRP_TABLE(J)%RTID         = -9
  SATOBGRP_TABLE(J)%RTSERIES     = -9
  SATOBGRP_TABLE(J)%RTCOEF_POS   = -9

  ALLOCATE(YDJOT%JOT(NSATOB)%JOST(J)%COST (JPXVAR,YDJOT%NPRTBINS))
  ALLOCATE(YDJOT%JOT(NSATOB)%JOST(J)%COUNT(JPXVAR,YDJOT%NPRTBINS))
  ALLOCATE(YDJOT%JOT(NSATOB)%JOST(J)%COUNTALL(JPXVAR,YDJOT%NPRTBINS))
  ALLOCATE(YDJOT%JOT(NSATOB)%JOST(J)%EVENT1(JPXVAR,NODEV1))
  ALLOCATE(YDJOT%JOT(NSATOB)%JOST(J)%OBIMPACT(JPXVAR,YDJOT%NPRTBINS))

  YDJOT%JOT(NSATOB)%JOST(J)%CODETYPE    = ICDTYP
  YDJOT%JOT(NSATOB)%JOST(J)%COST(:,:)   = 0.0_JPRB
  YDJOT%JOT(NSATOB)%JOST(J)%OBSERR(:)   = 0.0_JPRB
  YDJOT%JOT(NSATOB)%JOST(J)%BGERR(:)    = 0.0_JPRB
  YDJOT%JOT(NSATOB)%JOST(J)%OBIMPACT(:,:) = 0.0_JPRB
  YDJOT%JOT(NSATOB)%JOST(J)%COUNT(:,:)    = 0
  YDJOT%JOT(NSATOB)%JOST(J)%COUNTALL(:,:) = 0
  YDJOT%JOT(NSATOB)%JOST(J)%STATUS(:,:)   = 0
  YDJOT%JOT(NSATOB)%JOST(J)%EVENT1(:,:)   = 0
  YDJOT%JOT(NSATOB)%JOST(J)%SNAME(1:32) = '                                '
  WRITE(YDJOT%JOT(NSATOB)%JOST(J)%SNAME(10:14),'(I5)') &
         &    SATOBGRP_TABLE(J)%BUFRID

! Coding hereafter is based on COMMON CODE TABLES TO BINARY AND ALPHANUMERIC CODES
! http://www.wmo.int/pages/prog/www/WMOCodes/WMO306_vI2/LatestVERSION/WMO306_vI2_CommonTable_en.pdf
! probably not enough flexible for identifying satellites properly, actually identification rule 
! is based here on WMO satid allocation by countries (IAMV_VC), which is partially generic.
  IF(MXAMV_VC>=10_JPIM) THEN !10-threshold comes from case 852
    SELECT CASE (SATOBGRP_TABLE(J)%BUFRID)
    CASE (0:849,870:998) 
      IAMV_VC=MOD(SATOBGRP_TABLE(J)%BUFRID/100,10) !hundred digits=>country (more or less)
      ISATPOLORGEO=MOD(SATOBGRP_TABLE(J)%BUFRID/10,2) !decils even/odd=>pol/geo
      YDJOT%JOT(NSATOB)%JOST(J)%SNAME(1:9)=CHAMV_VC(IAMV_VC,ISATPOLORGEO)(1:9)
    CASE (852) !dual-MTOP
      YDJOT%JOT(NSATOB)%JOST(J)%SNAME(1:9)=CHAMV_VC(10,0)(1:9)
    CASE DEFAULT
      YDJOT%JOT(NSATOB)%JOST(J)%SNAME(1:9)=YDJOT%JOT(NSATOB)%JOST(J)%SNAME(10:14)//' TBD'
    ENDSELECT
  ENDIF
    
  YDJOT%JOT(NSATOB)%JOST(J)%SNAME(16:22) = 'METHOD='


  IF(ABS(IMETHOD) /= NMDI) THEN
      IDCHANNEL_PER_METHOD=IMETHOD/100
      IMETHOD=MOD(IMETHOD,100)
      IF(IMETHOD >= 0 .AND. IMETHOD <= MXMETHOD) THEN
         CLIDCHANNEL_PER_METHOD='        '
         IF(IDCHANNEL_PER_METHOD > 0 .AND. IDCHANNEL_PER_METHOD <= 9) THEN
            WRITE(CLIDCHANNEL_PER_METHOD,'(I1)') IDCHANNEL_PER_METHOD
         ELSEIF(IDCHANNEL_PER_METHOD >= 10 .AND. IDCHANNEL_PER_METHOD <= 99) THEN
            WRITE(CLIDCHANNEL_PER_METHOD,'(I2)') IDCHANNEL_PER_METHOD
         ELSEIF(IDCHANNEL_PER_METHOD >= 100 .AND. IDCHANNEL_PER_METHOD <= 999) THEN
            WRITE(CLIDCHANNEL_PER_METHOD,'(I3)') IDCHANNEL_PER_METHOD
         ENDIF
         YDJOT%JOT(NSATOB)%JOST(J)%SNAME(23:32) = TRIM(CHMETHOD(IMETHOD))//TRIM(CLIDCHANNEL_PER_METHOD)
      ELSE
         YDJOT%JOT(NSATOB)%JOST(J)%SNAME(23:32) = 'UNKNOWN'
         WRITE(NULERR,*) '***WARNING IN SUAMV: IMETHOD=',IMETHOD,' OUT OF RANGE', &
    &                   'CHECK IS NEEDED !'
!         CALL ABORTDB('SUAMV','IMETHOD OUT OF RANGE', IMETHOD)
      ENDIF
  ENDIF

  IF(      SATOBGRP_TABLE(J)%BUFRID == 783 &
   &  .OR. SATOBGRP_TABLE(J)%BUFRID == 784 ) THEN
    SATOBGRP_TABLE(J)%LOW_SPD_CHECK = .TRUE.
  ENDIF 
ENDDO
CALL GSTATS(1785,0)
CALL PUTDB('GETSATOBID', 0, IRET_SATOB, INFO, 0)
CALL GSTATS(1785,1)

!     ------------------------------------------------------------------

!*      2.  READ FILE FOR OBSERVATION ERROR SPECIFICATION
!       -------------------------------------------------

CALL AMV_READ_OBERROR


!     ------------------------------------------------------------------

!*      3.  READ HEIGHT REASSIGNMENT FILE
!       ---------------------------------

!       3.1 Open file and set up
   
IF(.NOT. LAMV_REASSIGN_PASSIVE) THEN
  WRITE(NULOUT,*) 'suamv: No additional info for AMV/SATOBs.'
  WRITE(NULOUT,*) '  No height reassignment.'
  NPC_INFO = 0
  WRITE(NULOUT,*) 'SATOBGRPs:'
  WRITE(NULOUT,*) '=========='
  DO J=1,NSATOBGRP
    WRITE(NULOUT,*) 'Satellite ID: ', SATOBGRP_TABLE(J)%BUFRID
    WRITE(NULOUT,*) 'Computational method: '//     &
     & TRIM(CHMETHOD(MOD(SATOBGRP_TABLE(J)%METHOD,100)))
    WRITE(NULOUT,*) '  (',SATOBGRP_TABLE(J)%METHOD,')'
    WRITE(NULOUT,*) 'Obs operator method: ',SATOBGRP_TABLE(J)%OBS_OPER
    IF(TRIM(SATOBGRP_TABLE(J)%OBS_OPER) == 'Gauss average' .OR.&
      & TRIM(SATOBGRP_TABLE(J)%OBS_OPER) == 'Boxcar average')THEN
      WRITE(NULOUT,*) '  Sigma: ',SATOBGRP_TABLE(J)%SIGMA
    ENDIF
    WRITE(NULOUT,*) '-----------------------------------------------------'
  ENDDO
  IF (LHOOK) CALL DR_HOOK('SUAMV',1,ZHOOK_HANDLE)
  RETURN
ENDIF

INQUIRE(FILE=TRIM(CLAMV_REASSIGN_INFO),EXIST=LLFILEOK )

IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR suamv: Cannot read file '//TRIM(CLAMV_REASSIGN_INFO) 
  WRITE(NULOUT,*) 'No pressure corrections applied.'
  NPC_INFO = 0
  IF (LHOOK) CALL DR_HOOK('SUAMV',1,ZHOOK_HANDLE)
  RETURN
ELSE
  WRITE(NULOUT,*) 'INFO suamv: Opening '//TRIM(CLAMV_REASSIGN_INFO)
  OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   & FILE=TRIM(CLAMV_REASSIGN_INFO))  
ENDIF

NPC_INFO =  JPMAX_REGFILES   ! Maximum number of correction models
ALLOCATE(YL_TMP_PC_INFO(NPC_INFO))
ALLOCATE(LLGOOD_PC_INFO(NPC_INFO))
LLGOOD_PC_INFO = .FALSE.

WRITE(NULOUT,*) 'INFO suamv: Reading correction info for ',NANDAT

!       3.2   Read the correction file

DO JCOR = 1,NPC_INFO 
  ICOMP_METHOD_NUMBER = 1
  IPREDS = 0
  ISAT_ID = -1
  LLOW_SPD_CHECK = .FALSE.
  CLOBS_OPER = 'Single level'
  ZSIGMA = 5000._JPRB
  ZREJMOD_FACTOR = 1.0_JPRB
  ZOERR_FACTOR = 1.0_JPRB

!       3.2.1  Read the namelist part 

  READ(UNIT = IUTMP, NML = AMV_PCOR_IN, IOSTAT = ISTAT)
  IF (ISTAT /= 0) THEN
    EXIT
  ENDIF

!       3.2.2  Check that this satob group actually exists
  
  LLGOOD_PC_INFO(JCOR) = ANY(ICOMP_METHOD_NUMBER == SATOBGRP_TABLE%METHOD    &
   & .AND. ISAT_ID       == SATOBGRP_TABLE%BUFRID)  
 
!       3.2.3 Store values

  IF(ZSIGMA < 1._JPRB)THEN
    WRITE(NULOUT,*) 'ERROR suamv: zsigma too small :',ZSIGMA
    WRITE(NULOUT,*) ' satid, comp_method',ISAT_ID,ICOMP_METHOD_NUMBER 
    CALL ABOR1('Check corrections file '//TRIM(clamv_reassign_info))
  ENDIF
  WHERE(ICOMP_METHOD_NUMBER == SATOBGRP_TABLE%METHOD    &
     & .AND. ISAT_ID       == SATOBGRP_TABLE%BUFRID)  
    SATOBGRP_TABLE%OBS_OPER     = CLOBS_OPER
    SATOBGRP_TABLE%SIGMA        = ZSIGMA
    SATOBGRP_TABLE%LOW_SPD_CHECK  = LLOW_SPD_CHECK
    SATOBGRP_TABLE%ZREJMOD_FACTOR = ZREJMOD_FACTOR
    SATOBGRP_TABLE%OERR_FACTOR    = ZOERR_FACTOR
  ENDWHERE

  YL_TMP_PC_INFO(JCOR)%SAT_ID      = ISAT_ID
  YL_TMP_PC_INFO(JCOR)%COMP_METHOD = ICOMP_METHOD_NUMBER
  IF( IPREDS > JPMAX_NPREDS ) THEN
    WRITE(NULOUT,*) 'ERROR suamv: Too many predictors used: ipreds, max:', &
     & IPREDS, JPMAX_NPREDS  
    WRITE(NULOUT,*) 'No corrections for comp_method, satid',  &
     & ICOMP_METHOD_NUMBER,ISAT_ID  
    LLGOOD_PC_INFO(JCOR) = .FALSE.
    CYCLE
  ENDIF
  YL_TMP_PC_INFO(JCOR)%NPREDS       = IPREDS
  YL_TMP_PC_INFO(JCOR)%PRED_NAME(1:IPREDS) = CLPRED_NAMES(1:IPREDS)
  YL_TMP_PC_INFO(JCOR)%SAT_LON      = ZSAT_LON

  IF (IPREDS > 0) THEN
!       3.2.4  Search for next "REGRESSIONS" keyword

    DO 
      READ(UNIT = IUTMP,FMT='(A20)',IOSTAT = ISTAT) CLDUM
      IF(ISTAT < 0) THEN
        WRITE(NULOUT,*) 'ERROR suamv: Missing BEGIN REGRESSIONS.'
        WRITE(NULOUT,*) 'No corrections for comp_method, satid',  &
         & ICOMP_METHOD_NUMBER,ISAT_ID        
        LLGOOD_PC_INFO(JCOR) = .FALSE.
        EXIT
      ENDIF
      IF(TRIM(CLDUM) == 'BEGIN REGRESSIONS') EXIT
      IF(TRIM(CLDUM) == 'END REGRESSIONS') THEN
        ISTAT = 1
        EXIT
      ENDIF
    ENDDO

    IF(ISTAT < 0) THEN
      EXIT
    ENDIF
    IF(ISTAT == 1) THEN
      WRITE(NULOUT,*) 'INFO suamv: END REGRESSIONS before BEGIN REGRESSIONS.'
      WRITE(NULOUT,*) 'No corrections for comp_method, satid',  &
       & ICOMP_METHOD_NUMBER,ISAT_ID  
      LLGOOD_PC_INFO(JCOR) = .FALSE.
      CYCLE
    ENDIF

!       3.2.5  Read the coefficients and pick the one requested

    DO 
      READ(UNIT = IUTMP,FMT='(A256)',IOSTAT = ISTAT) CLDUM
      IF(TRIM(CLDUM) == 'END REGRESSIONS' .OR. ISTAT < 0) THEN
        WRITE(NULOUT,*) 'INFO suamv: No coefficients for ',NANDAT
        WRITE(NULOUT,*) 'No corrections for comp_method, satid',  &
         & ICOMP_METHOD_NUMBER,ISAT_ID  
        LLGOOD_PC_INFO(JCOR) = .FALSE.
        EXIT
      ENDIF
      READ(CLDUM,FMT=*) IDATE_ST, IDATE_END, &
       & YL_TMP_PC_INFO(JCOR)%COEF(0:IPREDS)  
      IF( IDATE_ST < NANDAT .AND. IDATE_END >= NANDAT) EXIT
    ENDDO
  ENDIF
ENDDO
CLOSE(IUTMP)

!       3.3   Throw out unsuccessful or superflous correction models
!             Store reassignment info in final place

NPC_INFO = COUNT(LLGOOD_PC_INFO)

IF( NPC_INFO == 0 )THEN
  WRITE(NULOUT,*) 'INFO suamv: No correction models provided'
  IF (LHOOK) CALL DR_HOOK('SUAMV',1,ZHOOK_HANDLE)
  RETURN
ENDIF

ALLOCATE(TPC_INFO(NPC_INFO))
TPC_INFO = PACK(YL_TMP_PC_INFO, MASK = LLGOOD_PC_INFO)
DEALLOCATE(YL_TMP_PC_INFO,LLGOOD_PC_INFO)

!       3.4   Match up satobgrp_table and correction models

DO JCOR=1,NPC_INFO
  WHERE(TPC_INFO(JCOR)%COMP_METHOD == SATOBGRP_TABLE%METHOD   &
     & .AND.TPC_INFO(JCOR)%SAT_ID == SATOBGRP_TABLE%BUFRID)  
    SATOBGRP_TABLE%IPCOR = JCOR
  ENDWHERE
ENDDO

!       3.5   Give overview of information read

WRITE(NULOUT,*) 'Correction/obs operator information'
WRITE(NULOUT,*) '==================================='

DO J=1,NSATOBGRP
  WRITE(NULOUT,*) 'Satellite ID: ', SATOBGRP_TABLE(J)%BUFRID
  WRITE(NULOUT,*) 'Computational method: '//     &
   & TRIM(CHMETHOD(MOD(SATOBGRP_TABLE(J)%METHOD,100)))  
  WRITE(NULOUT,*) '  (',SATOBGRP_TABLE(J)%METHOD,')'
  WRITE(NULOUT,*) 'Low speed check: ',SATOBGRP_TABLE(J)%LOW_SPD_CHECK
  WRITE(NULOUT,*) 'Obs operator method: ',SATOBGRP_TABLE(J)%OBS_OPER
  IF(TRIM(SATOBGRP_TABLE(J)%OBS_OPER) == 'Gauss average' .OR.&
    & TRIM(SATOBGRP_TABLE(J)%OBS_OPER) == 'Boxcar average')THEN
    WRITE(NULOUT,*) '  Sigma: ',SATOBGRP_TABLE(J)%SIGMA
  ENDIF
  WRITE(NULOUT,*) 'zrejmod_factor: ',SATOBGRP_TABLE(J)%ZREJMOD_FACTOR
  WRITE(NULOUT,*) 'oerr_factor: ',SATOBGRP_TABLE(J)%OERR_FACTOR
  IF(SATOBGRP_TABLE(J)%IPCOR > 0)THEN
    JCOR = SATOBGRP_TABLE(J)%IPCOR
    WRITE(NULOUT,*) 'Satellite longitude: ', TPC_INFO(JCOR)%SAT_LON
    IF(TPC_INFO(JCOR)%NPREDS > 0)THEN
      WRITE(NULOUT,FMT='(10(A10,1x))') ' Intercept',     &
       & ADJUSTR(TPC_INFO(JCOR)%PRED_NAME(1:TPC_INFO(JCOR)%NPREDS))  
      WRITE(NULOUT,FMT='(10(F10.6,1x))') &
       & TPC_INFO(JCOR)%COEF(0:TPC_INFO(JCOR)%NPREDS)  
    ENDIF
  ENDIF
  WRITE(NULOUT,*) '-----------------------------------------------------'
ENDDO

IF (LHOOK) CALL DR_HOOK('SUAMV',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SUAMV
