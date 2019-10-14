SUBROUTINE AMV_REASSIGN(SATHDR, & 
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
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMANCS  , ONLY : RMDI

!----------------------------------------------------------------------

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: SATHDR 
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
IF(ANY(SATHDR%SATOB%P_OLD(1:KLEN) /= RMDI ))THEN
  SATOBGRP_TABLE(KGRP)%OERR_FACTOR = 1._JPRB
  WRITE(NULOUT,*) 'WARNING amv_reassign: Detected rerun of amv_reassign.'
  WRITE(NULOUT,*) '  No obs error adjustments will be applied to avoid '
  WRITE(NULOUT,*) '  potential problems.'
ENDIF

WHERE ( SATHDR%SATOB%P_OLD(1:KLEN) /= RMDI )
  ZP(1:KLEN) = SATHDR%SATOB%P_OLD(1:KLEN)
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
      IF( ALL(SATHDR%SATOB%TB(1:KLEN) /= RMDI) )THEN
        ZPREDS(1:KLEN,JPRED) = SATHDR%SATOB%TB(1:KLEN)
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
      ZPREDS(1:KLEN,JPRED) = SATHDR%SATOB%T(1:KLEN)
    CASE ('t200')
      ZPREDS(1:KLEN,JPRED) = SATHDR%SATOB%T200(1:KLEN)
    CASE ('t500')
      ZPREDS(1:KLEN,JPRED) = SATHDR%SATOB%T500(1:KLEN)
    CASE ('dt_by_dp')
      ZPREDS(1:KLEN,JPRED) = SATHDR%SATOB%DT_BY_DP(1:KLEN)
    CASE ('top_mean_t')
      ZPREDS(1:KLEN,JPRED) = SATHDR%SATOB%TOP_MEAN_T(1:KLEN)
    CASE ('top_wv')
      ZPREDS(1:KLEN,JPRED) = SATHDR%SATOB%TOP_WV(1:KLEN)
    CASE ('|shear+4|')
      ZPREDS(1:KLEN,JPRED) = ABS(SATHDR%SATOB%SHEAR(1:KLEN) &
       & + 4._JPRB)  
    CASE ('|shear|')
      ZPREDS(1:KLEN,JPRED) = ABS(SATHDR%SATOB%SHEAR(1:KLEN))
    CASE ('shear')
      ZPREDS(1:KLEN,JPRED) = SATHDR%SATOB%SHEAR(1:KLEN)
    CASE ('zenith')
      ZPREDS(1:KLEN,JPRED) = SATHDR%SAT%ZENITH(1:KLEN)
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
