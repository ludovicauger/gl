SUBROUTINE SUREO3
!**** *SUREO3 - Sets up additional parameters for REO3 bias correction
!
!     Antje Dethof      ECMWF        24/04/2003
!
!     PURPOSE
!     -------
!     Set up info for reo3 bias correction
!
!**   INTERFACE
!     ---------
!     *CALL* *SUREO3*
!
!     sureo3 is called by suobs. It has to be called after surad, because it
!     uses satgr_table which gets filled in surad.
!
!     METHOD
!     ------
!
!     An REO3_BCOR info file is read (if provided) which contains
!     the parameter for the bias correction.
!     This info file is an ASCII file,
!     and it consists of subsequent blocks of the following,
!     one for each satellite/sensor. 
!
!     A suite of parameters is set between "&reo3_bcor_in" and "/",
!     in the usual FORTRAN-90 namelist way. These parameters are:
!     isat_id            : The (BUFR) satellite ID of the data affected.
!     isensor            : The (BUFR) sensor ID of the data affected.
!     ipreds:              Number of predictors used for these data.
!                          Default: 0 (= bias correction is switched off)
!                          Only other implemented option: 1 (with solar
!                          elevation (soe) as predictor)
!     clpred_names:        Names of the predictors used (e.g., 'soe')
!     clbcor_inst:         Names of the independent instrument type
!                          used (e.g., 'BREWER','DOBSON')
!     
!     The regression coefficients for the bias correction are given 
!     after the keyword BEGIN REGRESSIONS. The date interval (2 integers 
!     yyyymmdd) for which the coefficients are valid is given first, 
!     then the intercept, then the coefficients for the predictors, 
!     in the order of their names given in clpred_names above.
!
!     Things outside "&reo3_bcor_in" and "/" and before "BEGIN REGRESSIONS"
!     will be ignored.
! 
!     EXTERNALS
!     ---------
!
!     MODIFICATIONS
!     -------------
!---------------------------------------------------------

#include "tsmbkind.h"

USE yom_reo3_bcor, ONLY : reo3_bc_info,o3bc_info,nbc_info,&
  &                       jpmax_regfile_len,jpmax_nam_len, jpmax_npreds
USE YOMTVRAD , ONLY : SATGRP_TABLE
USE YOMCOCTP , ONLY : NSTRO3
USE yomlun   , ONLY : nulout, nulerr
USE yomana   , ONLY : nandat
USE YOMVAR   , ONLY : lreo3_bcor
USE YOMANCS  , ONLY : NMDI
USE YOMDB

IMPLICIT NONE

! Local parameters
INTEGER, PARAMETER  :: iutmp=77
CHARACTER(LEN=9) :: clreo3_bcor='bcor_reo3'

! Local variables
TYPE(reo3_bc_info), ALLOCATABLE, DIMENSION(:)   :: tmp_o3bc_info ! Temporary 
!                                                         storage for bcor info
INTEGER             :: istat                   ! I/O status
INTEGER             :: idate_start, idate_end  ! YYYYMMDD read in
INTEGER             :: jcor                    ! counter
CHARACTER(LEN=256)     :: cldum
LOGICAL, ALLOCATABLE, DIMENSION(:)   :: llgood_reo3_info
LOGICAL               :: llfileok

! Namelist variables
INTEGER                   :: isensor           ! SENSOR for which bcor is valid
INTEGER                   :: isat_id           ! SATID for which bcor is valid
INTEGER                   :: ipreds            ! Number of predictors
CHARACTER(LEN=jpmax_nam_len),       &
  & DIMENSION(jpmax_npreds)   :: clpred_names  ! Names of predictors
REAL, &
  & DIMENSION(jpmax_nam_len) ::zpred_min       ! Min pred value to use
REAL, &
  & DIMENSION(jpmax_nam_len) ::zpred_max       ! Max pred value to use
CHARACTER(LEN=jpmax_nam_len):: clbcor_inst     ! Name of indep. instrument used 
!                                                for bcor

NAMELIST  /reo3_bcor_in/  isat_id,isensor,ipreds,clpred_names, &
 & zpred_min,zpred_max,clbcor_inst

#include "openmp_obs.h"

!========================================================

!*      1.  READ file with reo3 bias correction information
!       ---------------------------------------------------

!       1.1 Open file and set up
   
IF(.NOT. lreo3_bcor) THEN
  WRITE(nulout,*) 'INFO SUREO3: No bias correction for REO3.'
  nbc_info = 0
  RETURN
ENDIF

INQUIRE(FILE=TRIM(clreo3_bcor),EXIST=llfileok )

IF(.NOT. llfileok)THEN
  WRITE(nulout,*) 'ERROR SUREO3: Cannot read file '//TRIM(clreo3_bcor) 
  WRITE(nulout,*) 'No bias correction applied for REO3.'
  nbc_info = 0
  RETURN
ELSE
  WRITE(nulout,*) 'INFO SUREO3: Opening '//TRIM(clreo3_bcor)
  OPEN(iutmp,FORM='FORMATTED',ACTION='READ',STATUS='OLD',   &
   &     FILE=TRIM(clreo3_bcor))
ENDIF

nbc_info = 10     ! Maximum number of satellite/sensor combinations 
      ! with bias correction
ALLOCATE(tmp_o3bc_info(nbc_info))
ALLOCATE(llgood_reo3_info(nbc_info))
llgood_reo3_info = .FALSE.

WRITE(nulout,*) 'INFO SUREO3: Reading REO3 bias correction info for ',nandat

!       1.2   Read the correction file

DO jcor = 1,nbc_info 
  ipreds = 0
  isat_id = -1

!       1.2.1  Read the namelist part 

  istat=0
  READ(UNIT=iutmp, NML=reo3_bcor_in, IOSTAT=istat)
  IF (istat /= 0) THEN
    EXIT
  ENDIF

!       1.2.2  Check that ozone data from this satellite actually exist
  
  llgood_reo3_info(jcor) = ANY(satgrp_table%codetype == NSTRO3  .AND.  &
    &                          satgrp_table%bufrid   == isat_id .AND.  &
    &                          satgrp_table%sensor   == isensor) 

!       1.2.3 Store values

  tmp_o3bc_info(jcor)%sat_id      = isat_id
  tmp_o3bc_info(jcor)%sensor      = isensor
  IF( ipreds > jpmax_npreds ) THEN
    WRITE(nulout,*) 'ERROR SUREO3: Too many predictors used: ipreds, max:', &
     & ipreds, jpmax_npreds
    WRITE(nulout,*) 'No REO3 bias correction done for sensor, satid',  &
     &  isensor,isat_id
    llgood_reo3_info(jcor) = .FALSE.
    CYCLE
  ENDIF
  tmp_o3bc_info(jcor)%npreds                = ipreds 
  tmp_o3bc_info(jcor)%pred_name(1:ipreds)   = clpred_names(1:ipreds)
  tmp_o3bc_info(jcor)%pred_min(1:ipreds)    = zpred_min(1:ipreds)
  tmp_o3bc_info(jcor)%pred_max(1:ipreds)    = zpred_max(1:ipreds)
  tmp_o3bc_info(jcor)%bcor_inst             = clbcor_inst

  IF (ipreds > 0) THEN
!       1.2.4  Search for next "REGRESSIONS" keyword

    DO 
      READ(UNIT = iutmp,FMT='(A20)',IOSTAT = istat) cldum
      IF(istat < 0) THEN
        WRITE(nulout,*) 'ERROR SUREO3: Missing BEGIN REGRESSIONS.'
        WRITE(nulout,*) 'No REO3 bias correction done for sensor, satid',  &
     &    isensor,isat_id      
        llgood_reo3_info(jcor) = .FALSE.
        EXIT
      ENDIF
      IF(TRIM(cldum) == 'BEGIN REGRESSIONS') EXIT
      IF(TRIM(cldum) == 'END REGRESSIONS') THEN
        istat = 1
        EXIT
      ENDIF
    END DO

    IF(istat < 0) THEN
      EXIT
    ENDIF
    IF(istat == 1) THEN
      WRITE(nulout,*) 'INFO SUREO3: END REGRESSIONS before BEGIN REGRESSIONS.'
      WRITE(nulout,*) 'No REO3 bias correction done for isensor, satid',  &
       &  isensor,isat_id
      llgood_reo3_info(jcor) = .FALSE.
      CYCLE
    ENDIF

!       1.2.5  Read the coefficients

    DO 
      READ(UNIT = iutmp,FMT='(A256)',IOSTAT = istat) cldum
      IF(TRIM(cldum) == 'END REGRESSIONS' .OR. istat < 0) THEN
        WRITE(nulout,*) 'INFO SUREO3: No coefficients for ',nandat
        WRITE(nulout,*) 'No REO3 bias correction done for sensor, satid',  &
         &  isensor,isat_id
        llgood_reo3_info(jcor) = .FALSE.
        EXIT
      ENDIF
      READ(cldum,FMT=*) idate_start, idate_end, &
       &       tmp_o3bc_info(jcor)%coef(0:ipreds)
      IF( idate_start < nandat .AND. idate_end >= nandat)  EXIT
    END DO
  END IF
END DO
CLOSE(iutmp)

!       1.3   Throw out unsuccessful or superflous date
!             Store reo3 bias correction info in final place

nbc_info = COUNT(llgood_reo3_info)

IF( nbc_info == 0 )THEN
  WRITE(nulout,*) 'INFO SUREO3: No bias correction provided for currently used satellites and sensors'
  RETURN
ENDIF

ALLOCATE(o3bc_info(nbc_info))
o3bc_info = PACK(tmp_o3bc_info, MASK = llgood_reo3_info)
DEALLOCATE(tmp_o3bc_info,llgood_reo3_info)

!       1.5   Give overview of information read

WRITE(nulout,*) 'REO3 bias correction information'
WRITE(nulout,*) '================================'

DO jcor=1,nbc_info
  WRITE(nulout,*) 'Satellite ID: ', o3bc_info(jcor)%sat_id
  WRITE(nulout,*) 'Sensor      : ', o3bc_info(jcor)%sensor
  WRITE(nulout,*) 'Number of predictors: ', o3bc_info(jcor)%npreds
  WRITE(nulout,*) 'Name of predictors: ', o3bc_info(jcor)%pred_name
  WRITE(nulout,*) 'Min val. of pred.   ', o3bc_info(jcor)%pred_min
  WRITE(nulout,*) 'Max val. of pred.   ', o3bc_info(jcor)%pred_max
  WRITE(nulout,*) 'Name of indep. inst: ', o3bc_info(jcor)%bcor_inst

  IF(o3bc_info(jcor)%npreds > 0)THEN
    WRITE(nulout,FMT='(10(A12,1x))') ' Intercept',     &
      ADJUSTR(o3bc_info(jcor)%pred_name(1:o3bc_info(jcor)%npreds))
    WRITE(nulout,FMT='(10(F12.6,1x))') &
     &    o3bc_info(jcor)%coef(0:o3bc_info(jcor)%npreds)
  ENDIF
  WRITE(nulout,*) '-----------------------------------------------------'
END DO

RETURN

END SUBROUTINE SUREO3
