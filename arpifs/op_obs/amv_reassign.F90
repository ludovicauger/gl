SUBROUTINE AMV_REASSIGN(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                      & KDLEN,KLEN,KGRP,PLAT,PLON,PDP)  

!**** *AMV_REASSIGN - Performs the pressure reassignment for AMV/SATOBs

!     Niels Bormann    ECMWF     22/06/2001

!     PURPOSE
!     -------
!     Routine to calculate the pressure reassignment for AMVs/SATOBs, based 
!     on the regression information from tpc_info. tpc_info is set up by
!     suamv.F90. 

!**   ARGUMENTS/INTERFACE
!     -------------------
!     kdlen     = First dimension: Max number of observations, this set
!     klen      = Actual number of obs, this set
!     kgrp      = Number of satob group 
!     plat,plon = Latitude/longitude of obs points [deg]
!     pu,pv     = u, v wind component of AMV [m/s]
!     pdp       = Originally assigned pressure of AMV [Pa]

!     amv_reassign is called by hretr.

!**   METHOD
!     ------
!     amc_reassign selects the requested predictors (given by their names 
!     in tpc_info) and calculates the reassignment based on these.
!     amv_reassign can deal with multiple observations, but it assumes that all
!     AMVs provided use the same reassignment model given by 
!     SATOBGRP_TABLE(KGRP)%ipcor.

!**   MODIFICATIONS
!     -------------
!----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMSATS  , ONLY : SATOBGRP_TABLE
USE YOM_AMV_REASSIGN, ONLY : TPC_INFO, NPC_INFO
USE YOMLUN   , ONLY : NULOUT
USE ODB_INTERFACE, ONLY: AVIEW
USE YOMANCS  , ONLY : RMDI

!----------------------------------------------------------------------

IMPLICIT NONE

TYPE(AVIEW), INTENT(INOUT)       :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN ! Number of obs
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN ! Number of obs in set
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRP ! Correction model to be used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KDLEN) ! Latitude of profile/obs
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KDLEN) ! Longitude of profile/obs
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDP(KDLEN) ! Assigned/reassigned pressure of obs [Pa]

!----------------------------------------------------------------------


REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:)   :: ZPREDS    ! Predictors needed
REAL(KIND=JPRB), DIMENSION(KDLEN)              :: ZP        ! Original pressure
REAL(KIND=JPRB), DIMENSION(KDLEN)              :: ZEXPARG

INTEGER(KIND=JPIM)                             :: JPRED, JCOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------


!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AMV_REASSIGN',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!====================================================

!*       1   Preparations
!            ------------

IF(NPC_INFO <= 0 .AND. LHOOK) CALL DR_HOOK('AMV_REASSIGN',1,ZHOOK_HANDLE)
IF(NPC_INFO <= 0) RETURN

WHERE ( PDP(1:KLEN) < 10000._JPRB) PDP(1:KLEN) = 10000._JPRB

! Avoid problems if re-assignment has been done (e.g., in case of 
! re-run of 4dvar job after crash)
IF(ANY(SATHDR%DATA(1:KLEN,SATHDR%P_OLD_AT_SATOB) /= RMDI ))THEN
  SATOBGRP_TABLE(KGRP)%OERR_FACTOR = 1._JPRB
  WRITE(NULOUT,*) 'WARNING amv_reassign: Detected rerun of amv_reassign.'
  WRITE(NULOUT,*) '  No obs error adjustments will be applied to avoid '
  WRITE(NULOUT,*) '  potential problems.'
ENDIF

WHERE ( SATHDR%DATA(1:KLEN,SATHDR%P_OLD_AT_SATOB) /= RMDI )
  ZP(1:KLEN) = SATHDR%DATA(1:KLEN,SATHDR%P_OLD_AT_SATOB)
ELSEWHERE
  ZP(1:KLEN) = PDP(1:KLEN)
ENDWHERE

JCOR = SATOBGRP_TABLE(KGRP)%IPCOR

!*       3   Select predictors needed
!            ------------------------

IF(TPC_INFO(JCOR)%NPREDS > 0)THEN
  ALLOCATE(ZPREDS(KDLEN,TPC_INFO(JCOR)%NPREDS))

  DO JPRED = 1, TPC_INFO(JCOR)%NPREDS
    SELECT CASE (TRIM(TPC_INFO(JCOR)%PRED_NAME(JPRED)))
    CASE ('tb')
      IF( ALL(SATHDR%DATA(1:KLEN,SATHDR%TB_AT_SATOB) /= RMDI) )THEN
        ZPREDS(1:KLEN,JPRED) = SATHDR%DATA(1:KLEN,SATHDR%TB_AT_SATOB)
      ELSE
        WRITE(NULOUT,*) 'ERROR amv_reassign: tb not avail. for these AMVs.'
        WRITE(NULOUT,*) ' satid,comp_method',TPC_INFO(JCOR)%SAT_ID,&
         & TPC_INFO(JCOR)%COMP_METHOD  
        WRITE(NULOUT,*) ' No corrections calculated.'
        DEALLOCATE(ZPREDS)
        IF (LHOOK) CALL DR_HOOK('AMV_REASSIGN',1,ZHOOK_HANDLE)
        RETURN
      ENDIF
    CASE ('t')
      ZPREDS(1:KLEN,JPRED) = SATHDR%DATA(1:KLEN,SATHDR%T_AT_SATOB)
    CASE ('t200')
      ZPREDS(1:KLEN,JPRED) = SATHDR%DATA(1:KLEN,SATHDR%T200_AT_SATOB)
    CASE ('t500')
      ZPREDS(1:KLEN,JPRED) = SATHDR%DATA(1:KLEN,SATHDR%T500_AT_SATOB)
    CASE ('dt_by_dp')
      ZPREDS(1:KLEN,JPRED) = SATHDR%DATA(1:KLEN,SATHDR%DT_BY_DP_AT_SATOB)
    CASE ('top_mean_t')
      ZPREDS(1:KLEN,JPRED) = SATHDR%DATA(1:KLEN,SATHDR%TOP_MEAN_T_AT_SATOB)
    CASE ('top_wv')
      ZPREDS(1:KLEN,JPRED) = SATHDR%DATA(1:KLEN,SATHDR%TOP_WV_AT_SATOB)
    CASE ('|shear+4|')
      ZPREDS(1:KLEN,JPRED) = ABS(SATHDR%DATA(1:KLEN,SATHDR%SHEAR_AT_SATOB) &
       & + 4._JPRB)  
    CASE ('|shear|')
      ZPREDS(1:KLEN,JPRED) = ABS(SATHDR%DATA(1:KLEN,SATHDR%SHEAR_AT_SATOB))
    CASE ('shear')
      ZPREDS(1:KLEN,JPRED) = SATHDR%DATA(1:KLEN,SATHDR%SHEAR_AT_SATOB)
    CASE ('zenith')
      ZPREDS(1:KLEN,JPRED) = SATHDR%DATA(1:KLEN,SATHDR%ZENITH_AT_SAT)
    CASE DEFAULT
      WRITE(NULOUT,*) 'ERROR amv_reassign: Unimplemented predictor name: '//&
       & TRIM(TPC_INFO(JCOR)%PRED_NAME(JPRED))  
      WRITE(NULOUT,*) ' No corrections calculated.'
      DEALLOCATE(ZPREDS)
      IF (LHOOK) CALL DR_HOOK('AMV_REASSIGN',1,ZHOOK_HANDLE)
      RETURN
    END SELECT

  ENDDO

!*       4   Apply corrections
!            -----------------
  ZEXPARG(1:KLEN) = LOG(0.1_JPRB) - 1.0_JPRB
  
  WHERE ( ZP(1:KLEN) <= 60000.0_JPRB .AND. ABS(PLAT(1:KLEN)) >= 20.0_JPRB )
    ZEXPARG(1:KLEN) = LOG(ZP(1:KLEN)) + TPC_INFO(JCOR)%COEF(0)     &
     & + MATMUL(ZPREDS(1:KLEN,:),TPC_INFO(JCOR)%COEF(1:TPC_INFO(JCOR)%NPREDS))  
  ENDWHERE
  WHERE  ( ZEXPARG(1:KLEN) > LOG(0.1_JPRB) &
     & .AND. ZEXPARG(1:KLEN) < LOG(110000._JPRB) )  
    PDP(1:KLEN) = EXP(ZEXPARG(1:KLEN))
  ELSEWHERE
    PDP(1:KLEN) = RMDI
  ENDWHERE

!*       4   Tidy up
!            -------

  DEALLOCATE(ZPREDS)
ELSE
  WRITE(NULOUT,*) 'AMV_REASSIGN: No corrections applied'
ENDIF

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AMV_REASSIGN',1,ZHOOK_HANDLE)


END SUBROUTINE AMV_REASSIGN
