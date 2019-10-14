SUBROUTINE SUREO3
!**** *SUREO3 - Sets up additional parameters for REO3 bias correction
!               and thinning of REO3 data

!     Antje Dethof      ECMWF        24/04/2003

!     PURPOSE
!     -------
!     Set up info for reo3 bias correction and reo3 thinning

!**   INTERFACE
!     ---------
!     *CALL* *SUREO3*

!     sureo3 is called by suobs. It has to be called after surad, because it
!     uses satgr_table which gets filled in surad.

!     METHOD
!     ------

!     Bias correction:
!     ----------------
!     A bcor_reo3 info file is read (if provided) which contains
!     the parameter for the bias correction.
!     This info file is an ASCII file,
!     and it consists of subsequent blocks of the following,
!     one for each satellite/sensor. 

!     A suite of parameters is set between "&reo3_bcor_in" and "/",
!     in the usual FORTRAN-90 namelist way. These parameters are:
!     isat_id            : The (BUFR) satellite ID of the data affected.
!     isensor            : The (BUFR) sensor ID of the data affected.
!     ivarno             : The variable number of the data affected.
!     ipreds:              Number of predictors used for these data.
!                          Default: 0 (= bias correction is switched off)
!                          Only other implemented option: 1 (with solar
!                          elevation (soe) as predictor)
!     clpred_names:        Names of the predictors used (e.g., 'soe')
!     clbcor_inst:         Names of the independent instrument type
!                          used (e.g., 'BREWER','DOBSON')

!     The regression coefficients for the bias correction are given 
!     after the keyword BEGIN REGRESSIONS. The date interval (2 integers 
!     yyyymmdd) for which the coefficients are valid is given first, 
!     then the intercept, then the coefficients for the predictors, 
!     in the order of their names given in clpred_names above.

!     Things outside "&reo3_bcor_in" and "/" and before "BEGIN REGRESSIONS"
!     will be ignored.

!     Thinning:
!     ---------
!     A thin_reo3 info file is read (if provided) which contains
!     the parameters for the thinning. This info file is an ASCII file,
!     and it consists of subsequent blocks of the following,
!     one for each sensor that is to be thinned.

!     A suite of parameters is set between "&reo3_thin_in" and "/",
!     in the usual FORTRAN-90 namelist way. These parameters are:
!     isensor            : The (BUFR) sensor ID of the data affected.
!     ivarno             : The (ODB) varno ID of the data affected.
!     zmind              : Size of first (small) thinning box (in degrees)
!     zrind              : Size of second (bigger) thinning box (in degrees)

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Dethof      06-Aug-2004 Introduce reo thinning
!        R. Dragani    20 Feb 2009 Fill a SATREO3GRP_TABLE (defined in yomsats.F90)  
!        A. Inness     19-Aug-2009 Add varno to SATREO3GRP_TABLE
!---------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_REO3_BCOR, ONLY : REO3_BC_INFO, O3BC_INFO, CH4BC_INFO, NBC_INFO, &
&  NCH4BC_INFO, JPMAX_NAM_LEN, JPMAX_NPREDS
USE YOM_REO3_THIN, ONLY : REO3_THIN_INFO, O3THIN_INFO, N_REO3_THIN_INFO
USE YOMSATS  , ONLY : SATGRP_TABLE, SATREO3GRP_TABLE, NSATREO3GRP
USE YOMCOCTP , ONLY : NSTRESAT
USE YOMLUN   , ONLY : NULOUT
USE YOMANA   , ONLY : NANDAT
USE YOMVAR   , ONLY : LREO3_BCOR, LCH4_BCOR
USE YOMOBS   , ONLY : LREO3THIN_NO_SQ
USE YOMDB
USE YOMMP0   , ONLY : MYPROC
USE MPL_MODULE , ONLY : MPL_BROADCAST

IMPLICIT NONE

! Local parameters
INTEGER(KIND=JPIM), PARAMETER  :: IUTMP=77
CHARACTER(LEN=9) :: CLREO3_BCOR='bcor_reo3',CLREO3_THIN='thin_reo3'
CHARACTER(LEN=8) :: CLCH4_BCOR='bcor_ch4'

! Local variables
TYPE(REO3_BC_INFO), ALLOCATABLE, DIMENSION(:)   :: YL_TMP_O3BC_INFO ! Temporary 
!                                                         storage for bcor info
TYPE(REO3_THIN_INFO), ALLOCATABLE, DIMENSION(:) :: YL_TMP_O3THIN_INFO ! Temporary 
!                                                         storage for thinning info
TYPE(REO3_BC_INFO), ALLOCATABLE, DIMENSION(:)   :: YL_TMP_CH4BC_INFO ! Temporary 
!                                                         storage for bcor info
INTEGER(KIND=JPIM)           :: ISTAT                   ! I/O status
INTEGER(KIND=JPIM)           :: IDATE_START, IDATE_END  ! YYYYMMDD read in
INTEGER(KIND=JPIM)           :: JCOR, JTHIN             ! counter
INTEGER(KIND=JPIM)           :: KTAG
CHARACTER(LEN=256)           :: CLDUM
LOGICAL                      :: LLFILEOK
LOGICAL, ALLOCATABLE, DIMENSION(:)   :: LLGOOD_REO3_INFO
LOGICAL, ALLOCATABLE, DIMENSION(:)   :: LLGOOD_O3THIN_INFO
LOGICAL, ALLOCATABLE, DIMENSION(:)   :: LLGOOD_CH4_INFO

! Namelist variables
INTEGER(KIND=JPIM)           :: IRET,INFO(1), J, ILEN
INTEGER(KIND=JPIM)           :: ISENSOR       ! SENSOR for which bcor is valid
INTEGER(KIND=JPIM)           :: IVARNO        ! variable number
INTEGER(KIND=JPIM)           :: ISAT_ID       ! SATID for which bcor is valid
INTEGER(KIND=JPIM)           :: IPREDS        ! Number of predictors
CHARACTER(LEN=JPMAX_NAM_LEN),&
 & DIMENSION(JPMAX_NPREDS)   :: CLPRED_NAMES  ! Names of predictors  
CHARACTER(LEN=JPMAX_NAM_LEN) :: CLBCOR_INST   ! Name of indep. instrument used 
REAL(KIND=JPRB),&
 & DIMENSION(JPMAX_NAM_LEN)  :: ZPRED_MIN     ! Min pred value to use  
REAL(KIND=JPRB),&
 & DIMENSION(JPMAX_NAM_LEN)  :: ZPRED_MAX     ! Max pred value to use  
!INTEGER(KIND=JPIM)           :: ivarno        ! varno ID for which thinning is valid
REAL(KIND=JPRB)              :: ZMIND         ! size of first thinning box in degrees    
REAL(KIND=JPRB)              :: ZFIND         ! size of 2nd thinning box in degrees
REAL(KIND=JPRB)              :: ZHOOK_HANDLE
!                                                for bcor


NAMELIST  /REO3_BCOR_IN/  ISAT_ID,ISENSOR,IPREDS,CLPRED_NAMES, &
 & ZPRED_MIN,ZPRED_MAX,CLBCOR_INST  

NAMELIST  /REO3_THIN_IN/  ISENSOR,IVARNO,ZMIND,ZFIND

NAMELIST  /CH4_BCOR_IN/  ISAT_ID,ISENSOR,IVARNO,IPREDS,CLPRED_NAMES, &
 & ZPRED_MIN,ZPRED_MAX,CLBCOR_INST  

#include "getdb.intfb.h"
#include "putdb.intfb.h"

#include "openmp_obs.h"

!========================================================

!*      1.  READ file with reo3 bias correction information
!       ---------------------------------------------------

!       1.1 Open file and set up
   
IF (LHOOK) CALL DR_HOOK('SUREO3',0,ZHOOK_HANDLE)

! ===========================
!  Fill SATREO3GRP_TABLE: 
IRET = 0
NSATREO3GRP=0

!     1.1.1 ODB is asked to deliver a unique list of
!           satid, codetype, sensor, varno, and retrtype for obstype=satem.

CALL GSTATS(1796,0)
CALL GETDB('GETSATID_RESAT', 0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)  
CALL GSTATS(1796,1)


!     1.1.2 The ROBSU-array may contain duplicates; one per PE
!           The duplicates are removed in this loop.
ILEN=0
IF(IRET > 0) ILEN=1
DO J=2,IRET
    IF(ROBSU(J,MDB_SATID_AT_SAT) /= ROBSU(ILEN,MDB_SATID_AT_SAT) .OR.&
       & ROBSU(J,MDBSSIA)        /= ROBSU(ILEN,MDBSSIA) .OR.&
       & ROBSU(J,MDB_RETRTYPE_AT_HDR) /= ROBSU(ILEN,MDB_RETRTYPE_AT_HDR)) THEN
      ILEN=ILEN+1
      ROBSU(ILEN,MDB_SATID_AT_SAT)=ROBSU(J,MDB_SATID_AT_SAT)
      ROBSU(ILEN,MDB_RETRTYPE_AT_HDR)    =ROBSU(J,MDB_RETRTYPE_AT_HDR)
      ROBSU(ILEN,MDBSSIA)         =ROBSU(J,MDBSSIA)
      ROBSU(ILEN,MDBVNM)         =ROBSU(J,MDBVNM)
      ROBSU(ILEN,MDBRESATPT)        =ROBSU(J,MDBRESATPT) 
    ENDIF
ENDDO
NSATREO3GRP=ILEN

ALLOCATE(SATREO3GRP_TABLE(NSATREO3GRP))

DO J=1,NSATREO3GRP
   SATREO3GRP_TABLE(J)%RETRTYPE = ROBSU(J,MDB_RETRTYPE_AT_HDR)
   SATREO3GRP_TABLE(J)%PRODTYPE = ROBSU(J,MDBRESATPT)
   SATREO3GRP_TABLE(J)%BUFRID   = ROBSU(J,MDB_SATID_AT_SAT) 
   SATREO3GRP_TABLE(J)%SENSOR   = ROBSU(J,MDBSSIA)
   SATREO3GRP_TABLE(J)%VARNO    = ROBSU(J,MDBVNM)
   SATREO3GRP_TABLE(J)%SATGROUP = J
ENDDO

CALL GSTATS(1796,0)
CALL PUTDB('GETSATID_RESAT', 0, IRET, INFO, 0)
CALL GSTATS(1796,1)

! ===========================

IF(.NOT. LREO3_BCOR) THEN
  WRITE(NULOUT,*) 'INFO SUREO3: No bias correction for REO3.'
  NBC_INFO = 0
  GO TO 2
ENDIF

INQUIRE(FILE=TRIM(CLREO3_BCOR),EXIST=LLFILEOK )

IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR SUREO3: Cannot read file '//TRIM(CLREO3_BCOR) 
  WRITE(NULOUT,*) 'No bias correction applied for REO3.'
  NBC_INFO = 0
  GO TO 2
ELSE
  WRITE(NULOUT,*) 'INFO SUREO3: Opening '//TRIM(CLREO3_BCOR)
  OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',&
   & FILE=TRIM(CLREO3_BCOR))  
ENDIF

NBC_INFO = 100     ! Maximum number of satellite/sensor combinations 
      ! with bias correction
ALLOCATE(YL_TMP_O3BC_INFO(NBC_INFO))
ALLOCATE(LLGOOD_REO3_INFO(NBC_INFO))
LLGOOD_REO3_INFO = .FALSE.

WRITE(NULOUT,*) 'INFO SUREO3: Reading REO3 bias correction info for ',NANDAT

!       1.2   Read the correction file

DO JCOR = 1,NBC_INFO 
  IPREDS = 0
  ISAT_ID = -1

!       1.2.1  Read the namelist part 

  ISTAT=0
  READ(UNIT=IUTMP, NML=REO3_BCOR_IN, IOSTAT=ISTAT)
  IF (ISTAT /= 0) THEN
    EXIT
  ENDIF

!       1.2.2  Check that ozone data from this satellite actually exist
  
  LLGOOD_REO3_INFO(JCOR) = ANY(SATGRP_TABLE%CODETYPE == NSTRESAT  .AND.&
   & SATGRP_TABLE%BUFRID   == ISAT_ID .AND.&
   & SATGRP_TABLE%SENSOR   == ISENSOR)   

!       1.2.3 Store values

  YL_TMP_O3BC_INFO(JCOR)%SAT_ID      = ISAT_ID
  YL_TMP_O3BC_INFO(JCOR)%SENSOR      = ISENSOR
  IF( IPREDS > JPMAX_NPREDS ) THEN
    WRITE(NULOUT,*) 'ERROR SUREO3: Too many predictors used: ipreds, max:',&
     & IPREDS, JPMAX_NPREDS  
    WRITE(NULOUT,*) 'No REO3 bias correction done for sensor, satid',&
     & ISENSOR,ISAT_ID  
    LLGOOD_REO3_INFO(JCOR) = .FALSE.
    CYCLE
  ENDIF
  YL_TMP_O3BC_INFO(JCOR)%NPREDS                = IPREDS 
  YL_TMP_O3BC_INFO(JCOR)%PRED_NAME(1:IPREDS)   = CLPRED_NAMES(1:IPREDS)
  YL_TMP_O3BC_INFO(JCOR)%PRED_MIN(1:IPREDS)    = ZPRED_MIN(1:IPREDS)
  YL_TMP_O3BC_INFO(JCOR)%PRED_MAX(1:IPREDS)    = ZPRED_MAX(1:IPREDS)
  YL_TMP_O3BC_INFO(JCOR)%BCOR_INST             = CLBCOR_INST

  IF (IPREDS > 0) THEN
!       1.2.4  Search for next "REGRESSIONS" keyword

    DO 
      READ(UNIT = IUTMP,FMT='(A20)',IOSTAT = ISTAT) CLDUM
      IF(ISTAT < 0) THEN
        WRITE(NULOUT,*) 'ERROR SUREO3: Missing BEGIN REGRESSIONS.'
        WRITE(NULOUT,*) 'No REO3 bias correction done for sensor, satid',&
         & ISENSOR,ISAT_ID        
        LLGOOD_REO3_INFO(JCOR) = .FALSE.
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
      WRITE(NULOUT,*) 'INFO SUREO3: END REGRESSIONS before BEGIN REGRESSIONS.'
      WRITE(NULOUT,*) 'No REO3 bias correction done for isensor, satid',&
       & ISENSOR,ISAT_ID  
      LLGOOD_REO3_INFO(JCOR) = .FALSE.
      CYCLE
    ENDIF

!       1.2.5  Read the coefficients

    DO 
      READ(UNIT = IUTMP,FMT='(A256)',IOSTAT = ISTAT) CLDUM
      IF(TRIM(CLDUM) == 'END REGRESSIONS' .OR. ISTAT < 0) THEN
        WRITE(NULOUT,*) 'INFO SUREO3: No coefficients for ',NANDAT
        WRITE(NULOUT,*) 'No REO3 bias correction done for sensor, satid',&
         & ISENSOR,ISAT_ID  
        LLGOOD_REO3_INFO(JCOR) = .FALSE.
        EXIT
      ENDIF
      READ(CLDUM,FMT=*) IDATE_START, IDATE_END,&
       & YL_TMP_O3BC_INFO(JCOR)%COEF(0:IPREDS)  
      IF( IDATE_START < NANDAT .AND. IDATE_END >= NANDAT)  EXIT
    ENDDO
  ENDIF
ENDDO
CLOSE(IUTMP)

!       1.3   Throw out unsuccessful or superflous date
!             Store reo3 bias correction info in final place

NBC_INFO = COUNT(LLGOOD_REO3_INFO)

IF( NBC_INFO == 0 )THEN
  WRITE(NULOUT,*) 'INFO SUREO3: No bias correction provided for currently used satellites and sensors'
  GO TO 2 
ENDIF

ALLOCATE(O3BC_INFO(NBC_INFO))
O3BC_INFO = PACK(YL_TMP_O3BC_INFO, MASK = LLGOOD_REO3_INFO)
DEALLOCATE(YL_TMP_O3BC_INFO,LLGOOD_REO3_INFO)

!       1.5   Give overview of information read

WRITE(NULOUT,*) 'REO3 bias correction information'
WRITE(NULOUT,*) '================================'

DO JCOR=1,NBC_INFO
  WRITE(NULOUT,*) 'Satellite ID: ', O3BC_INFO(JCOR)%SAT_ID
  WRITE(NULOUT,*) 'Sensor      : ', O3BC_INFO(JCOR)%SENSOR
  WRITE(NULOUT,*) 'Number of predictors: ', O3BC_INFO(JCOR)%NPREDS
  WRITE(NULOUT,*) 'Name of predictors: ', O3BC_INFO(JCOR)%PRED_NAME
  WRITE(NULOUT,*) 'Min val. of pred.   ', O3BC_INFO(JCOR)%PRED_MIN
  WRITE(NULOUT,*) 'Max val. of pred.   ', O3BC_INFO(JCOR)%PRED_MAX
  WRITE(NULOUT,*) 'Name of indep. inst: ', O3BC_INFO(JCOR)%BCOR_INST

  IF(O3BC_INFO(JCOR)%NPREDS > 0)THEN
    WRITE(NULOUT,FMT='(10(A12,1x))') ' Intercept',&
     & ADJUSTR(O3BC_INFO(JCOR)%PRED_NAME(1:O3BC_INFO(JCOR)%NPREDS))  
    WRITE(NULOUT,FMT='(10(F12.6,1x))')&
     & O3BC_INFO(JCOR)%COEF(0:O3BC_INFO(JCOR)%NPREDS)  
  ENDIF
  WRITE(NULOUT,*) '-----------------------------------------------------'
ENDDO

!*      2.  READ file with reo3 thinning information
!       ---------------------------------------------------

2 CONTINUE

!       2.1 Open file and set up

IF(.NOT.LREO3THIN_NO_SQ ) THEN
  WRITE(NULOUT,*) 'INFO SUREO3: No thinning for REO3.'
  N_REO3_THIN_INFO = 0
  IF (LHOOK) CALL DR_HOOK('SUREO3',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF(MYPROC.EQ.1) THEN
  INQUIRE(FILE=TRIM(CLREO3_THIN),EXIST=LLFILEOK )
ENDIF

CALL MPL_BROADCAST(LLFILEOK,KTAG=23457,CDSTRING="SUREO3")

IF(.NOT. LLFILEOK)THEN
  WRITE(NULOUT,*) 'ERROR SUREO3: Cannot read file '//TRIM(CLREO3_THIN) 
  WRITE(NULOUT,*) 'No thinning applied for REO3.'
  N_REO3_THIN_INFO = 0
  IF (LHOOK) CALL DR_HOOK('SUREO3',1,ZHOOK_HANDLE)
  RETURN
ELSE
  IF(MYPROC.EQ.1) THEN
    WRITE(NULOUT,*) 'INFO SUREO3: Opening '//TRIM(CLREO3_THIN)
    OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',&
     & FILE=TRIM(CLREO3_THIN))  
  ENDIF
ENDIF

N_REO3_THIN_INFO = 100   ! Maximum number of satellite/sensor combinations 
                        ! for thinning 
ALLOCATE(YL_TMP_O3THIN_INFO(N_REO3_THIN_INFO))
ALLOCATE(LLGOOD_O3THIN_INFO(N_REO3_THIN_INFO))
LLGOOD_O3THIN_INFO = .FALSE.

WRITE(NULOUT,*) 'INFO SUREO3: Reading REO3 thinning info'

!       2.2   Read the thinning info file

DO JTHIN = 1,N_REO3_THIN_INFO 
  ISENSOR=-1

!       2.2.1  Read the namelist part 

  ISTAT=0
  IF(MYPROC.EQ.1) THEN
    READ(UNIT=IUTMP, NML=REO3_THIN_IN, IOSTAT=ISTAT)
  ENDIF
  CALL MPL_BROADCAST(ISTAT,KTAG=KTAG+1,CDSTRING="SUREO3")
  IF (ISTAT /= 0) THEN
    EXIT
  ENDIF
  CALL MPL_BROADCAST(ISENSOR,KTAG=KTAG+1,CDSTRING="SUREO3")
  CALL MPL_BROADCAST(IVARNO,KTAG=KTAG+1,CDSTRING="SUREO3")
  CALL MPL_BROADCAST(ZMIND,KTAG=KTAG+1,CDSTRING="SUREO3")
  CALL MPL_BROADCAST(ZFIND,KTAG=KTAG+1,CDSTRING="SUREO3")

!       2.2.2  Check that ozone data from this sensor actually exist
  
  LLGOOD_O3THIN_INFO(JTHIN) = ANY(SATGRP_TABLE%CODETYPE == NSTRESAT  .AND.&
   & SATGRP_TABLE%SENSOR   == ISENSOR)   

!       2.2.3 Store values

  YL_TMP_O3THIN_INFO(JTHIN)%SENSOR  = ISENSOR
  YL_TMP_O3THIN_INFO(JTHIN)%VARNO   = IVARNO
  YL_TMP_O3THIN_INFO(JTHIN)%RMIND   = ZMIND
  YL_TMP_O3THIN_INFO(JTHIN)%RFIND   = ZFIND

ENDDO
IF(MYPROC.EQ.1) THEN
  CLOSE(IUTMP)
ENDIF

!       2.3   Store reo3 thinning info in final place

IF(COUNT(LLGOOD_O3THIN_INFO) > N_REO3_THIN_INFO )THEN
    WRITE(NULOUT,*) 'ERROR SUREO3: n_reo3_thin_info too small, = ',N_REO3_THIN_INFO
    WRITE(NULOUT,*) 'ERROR SUREO3: Increase value of n_reo3_thin_info in sureo3.'
    CALL ABOR1('SUREO3: n_reo3_thin_info too small.')
ENDIF

N_REO3_THIN_INFO = COUNT(LLGOOD_O3THIN_INFO)

IF( N_REO3_THIN_INFO == 0 )THEN
  WRITE(NULOUT,*) 'INFO SUREO3: No thinning info provided for currently used satellites and sensors'
  IF (LHOOK) CALL DR_HOOK('SUREO3',1,ZHOOK_HANDLE)
  RETURN
ENDIF

ALLOCATE(O3THIN_INFO(N_REO3_THIN_INFO))
O3THIN_INFO = PACK(YL_TMP_O3THIN_INFO, MASK = LLGOOD_O3THIN_INFO)
DEALLOCATE(YL_TMP_O3THIN_INFO,LLGOOD_O3THIN_INFO)

!       2.4   Give overview of information read

WRITE(NULOUT,*) 'REO3 thinning information'
WRITE(NULOUT,*) '================================'

DO JTHIN=1,N_REO3_THIN_INFO
  WRITE(NULOUT,*) 'Sensor      : ', O3THIN_INFO(JTHIN)%SENSOR
  WRITE(NULOUT,*) 'Varno       : ', O3THIN_INFO(JTHIN)%VARNO
  WRITE(NULOUT,*) 'First thinning box size: ', O3THIN_INFO(JTHIN)%RMIND
  WRITE(NULOUT,*) 'Second thinning box size: ', O3THIN_INFO(JTHIN)%RFIND

  WRITE(NULOUT,*) '-----------------------------------------------------'
ENDDO

!*      4.  READ file with reo3 bias correction information for methane
!       ---------------------------------------------------------------

!       4.1 Open file and set up
   

IF(LCH4_BCOR) THEN

  INQUIRE(FILE=TRIM(CLCH4_BCOR),EXIST=LLFILEOK )

  IF(.NOT. LLFILEOK)THEN
    WRITE(NULOUT,*) 'ERROR SUREO3: Cannot read file '//TRIM(CLCH4_BCOR) 
    WRITE(NULOUT,*) 'No bias correction applied for CH4.'
    NCH4BC_INFO = 0
    GO TO 3
  ELSE
    WRITE(NULOUT,*) 'INFO SUREO3: Opening '//TRIM(CLCH4_BCOR)
    OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',&
     & FILE=TRIM(CLCH4_BCOR))  
  ENDIF

  NCH4BC_INFO = 10     ! Maximum number of satellite/sensor combinations 
      ! with bias correction
  ALLOCATE(YL_TMP_CH4BC_INFO(NCH4BC_INFO))
  ALLOCATE(LLGOOD_CH4_INFO(NCH4BC_INFO))
  LLGOOD_CH4_INFO = .FALSE.

  WRITE(NULOUT,*) 'INFO SUREO3: Reading CH4 bias correction info for ',NANDAT

!       4.2   Read the correction file

  DO JCOR = 1,NCH4BC_INFO 
    IPREDS = 0
    ISAT_ID = -1

!       4.2.1  Read the namelist part 

    ISTAT=0
    READ(UNIT=IUTMP, NML=CH4_BCOR_IN, IOSTAT=ISTAT)
    IF (ISTAT /= 0) THEN
      EXIT
    ENDIF

!       4.2.2  Check that methane data from this satellite actually exist
  
    LLGOOD_CH4_INFO(JCOR) = ANY(SATGRP_TABLE%CODETYPE == NSTRESAT  .AND.&
     & SATGRP_TABLE%BUFRID   == ISAT_ID .AND.&
     & SATGRP_TABLE%SENSOR   == ISENSOR)   

!       4.2.3 Store values

    YL_TMP_CH4BC_INFO(JCOR)%SAT_ID      = ISAT_ID
    YL_TMP_CH4BC_INFO(JCOR)%SENSOR      = ISENSOR
    YL_TMP_CH4BC_INFO(JCOR)%VARNO       = IVARNO
    IF( IPREDS > JPMAX_NPREDS ) THEN
      WRITE(NULOUT,*) 'ERROR SUREO3: Too many predictors used: ipreds, max:',&
       & IPREDS, JPMAX_NPREDS  
      WRITE(NULOUT,*) 'No CH4 bias correction done for sensor, satid',&
       & ISENSOR,ISAT_ID  
      LLGOOD_CH4_INFO(JCOR) = .FALSE.
      CYCLE
    ENDIF
    YL_TMP_CH4BC_INFO(JCOR)%NPREDS                = IPREDS 
    YL_TMP_CH4BC_INFO(JCOR)%PRED_NAME(1:IPREDS)   = CLPRED_NAMES(1:IPREDS)
    YL_TMP_CH4BC_INFO(JCOR)%PRED_MIN(1:IPREDS)    = ZPRED_MIN(1:IPREDS)
    YL_TMP_CH4BC_INFO(JCOR)%PRED_MAX(1:IPREDS)    = ZPRED_MAX(1:IPREDS)
    YL_TMP_CH4BC_INFO(JCOR)%BCOR_INST             = CLBCOR_INST

    IF (IPREDS > 0) THEN
!       4.2.4  Search for next "REGRESSIONS" keyword

      DO 
        READ(UNIT = IUTMP,FMT='(A20)',IOSTAT = ISTAT) CLDUM
        IF(ISTAT < 0) THEN
          WRITE(NULOUT,*) 'ERROR SUREO3: Missing BEGIN REGRESSIONS.'
          WRITE(NULOUT,*) 'No CH4 bias correction done for sensor, satid',&
           & ISENSOR,ISAT_ID        
          LLGOOD_CH4_INFO(JCOR) = .FALSE.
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
        WRITE(NULOUT,*) 'INFO SUREO3: END REGRESSIONS before BEGIN REGRESSIONS.'
        WRITE(NULOUT,*) 'No CH4 bias correction done for isensor, satid',&
         & ISENSOR,ISAT_ID  
        LLGOOD_CH4_INFO(JCOR) = .FALSE.
        CYCLE
      ENDIF

!       4.2.5  Read the coefficients

      DO 
        READ(UNIT = IUTMP,FMT='(A256)',IOSTAT = ISTAT) CLDUM
        IF(TRIM(CLDUM) == 'END REGRESSIONS' .OR. ISTAT < 0) THEN
          WRITE(NULOUT,*) 'INFO SUREO3: No coefficients for ',NANDAT
          WRITE(NULOUT,*) 'No CH4 bias correction done for sensor, satid',&
           & ISENSOR,ISAT_ID  
          LLGOOD_CH4_INFO(JCOR) = .FALSE.
          EXIT
        ENDIF
        READ(CLDUM,FMT=*) IDATE_START, IDATE_END,&
         & YL_TMP_CH4BC_INFO(JCOR)%COEF(0:IPREDS)  
        IF( IDATE_START < NANDAT .AND. IDATE_END >= NANDAT)  EXIT
      ENDDO
    ENDIF
  ENDDO
  CLOSE(IUTMP)

!       4.3   Throw out unsuccessful or superflous date
!             Store ch4 bias correction info in final place

  NCH4BC_INFO = COUNT(LLGOOD_CH4_INFO)

  IF( NCH4BC_INFO == 0 )THEN
    WRITE(NULOUT,*) 'INFO SUREO3: No bias correction provided for currently used satellites and sensors'
    GO TO 3 
  ENDIF

  ALLOCATE(CH4BC_INFO(NCH4BC_INFO))
  CH4BC_INFO = PACK(YL_TMP_CH4BC_INFO, MASK = LLGOOD_CH4_INFO)
  DEALLOCATE(YL_TMP_CH4BC_INFO,LLGOOD_CH4_INFO)

!       4.5   Give overview of information read

  WRITE(NULOUT,*) 'CH4 bias correction information'
  WRITE(NULOUT,*) '================================'

  DO JCOR=1,NCH4BC_INFO
    WRITE(NULOUT,*) 'Satellite ID: ', CH4BC_INFO(JCOR)%SAT_ID
    WRITE(NULOUT,*) 'Sensor      : ', CH4BC_INFO(JCOR)%SENSOR
    WRITE(NULOUT,*) 'Varno       : ', CH4BC_INFO(JCOR)%VARNO
    WRITE(NULOUT,*) 'Number of predictors: ', CH4BC_INFO(JCOR)%NPREDS
    WRITE(NULOUT,*) 'Name of predictors: ', CH4BC_INFO(JCOR)%PRED_NAME
    WRITE(NULOUT,*) 'Min val. of pred.   ', CH4BC_INFO(JCOR)%PRED_MIN
    WRITE(NULOUT,*) 'Max val. of pred.   ', CH4BC_INFO(JCOR)%PRED_MAX
    WRITE(NULOUT,*) 'Name of indep. inst: ', CH4BC_INFO(JCOR)%BCOR_INST

    IF(CH4BC_INFO(JCOR)%NPREDS > 0)THEN
      WRITE(NULOUT,FMT='(10(A12,1x))') ' Intercept',&
       & ADJUSTR(CH4BC_INFO(JCOR)%PRED_NAME(1:CH4BC_INFO(JCOR)%NPREDS))  
      WRITE(NULOUT,FMT='(10(F12.6,1x))')&
       & CH4BC_INFO(JCOR)%COEF(0:CH4BC_INFO(JCOR)%NPREDS)  
    ENDIF
    WRITE(NULOUT,*) '-----------------------------------------------------'
  ENDDO
ELSE
  WRITE(NULOUT,*) 'INFO SUREO3: No bias correction for CH4.'
  NCH4BC_INFO = 0
ENDIF
3 CONTINUE

IF (LHOOK) CALL DR_HOOK('SUREO3',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SUREO3
