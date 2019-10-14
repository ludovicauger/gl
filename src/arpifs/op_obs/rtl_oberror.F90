SUBROUTINE RTL_OBERROR(ROBODY, & 
                     & KLEN,KSENSOR)

!**** *rtl_oberror* - Assigns observation errors for limb radiances

!     N. Bormann             ECMWF          2004/11/22

!     PURPOSE
!     -------
!     Assign observation errors for limb radiances

!**   INTERFACE
!     ---------

!    CALL rtl_oberror(klen,ksensor) 
!     WHERE KLEN      = Number of observations for this set
!           KSENSOR   = Sensor number for this set

!     rtl_oberror is called from HRETR

!**   METHOD
!     ------
!     Uncorrelated observation errors are set up based on the values read 
!     into ROERR_LRAD in defrun. Constant channels bias corrections are
!     also assigned.

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Niels Bormann      2004/11/22 : Original
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLIMB   ,ONLY : MSENSOR_MIPAS, MSENSOR_MIPASSQ, ROERR_LRAD, ROBIAS_LRAD
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMVAR    ,ONLY : LMONITOR_OBSTATFC
IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBODY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR

! local variables           
           
INTEGER(KIND=JPIM) :: JBODY, JOBS            ! loops
INTEGER(KIND=JPIM) :: ICHAN, ISENSOR

REAL(KIND=JPRB) :: ZHOOK_HANDLE


!=============================================

! loop through each observation

IF (LHOOK) CALL DR_HOOK('RTL_OBERROR',0,ZHOOK_HANDLE)

IF(KSENSOR == MSENSOR_MIPAS)THEN
  ISENSOR = MSENSOR_MIPASSQ
ELSE
  ISENSOR = 0
ENDIF

DO JOBS = 1, KLEN

  DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)
           
    ICHAN = NINT(ROBODY%BODY%VERTCO_REFERENCE_1(JBODY)) 

    ROBODY%ERRSTAT%OBS_ERROR(JBODY) = ROERR_LRAD(ISENSOR,ICHAN)   ! Obs error
    ROBODY%ERRSTAT%FINAL_OBS_ERROR(JBODY) = ROERR_LRAD(ISENSOR,ICHAN)   ! Final error 
    IF (.NOT. LMONITOR_OBSTATFC) THEN    
    ROBODY%BODY%BIASCORR(JBODY) = ROBIAS_LRAD(ISENSOR,ICHAN)   ! Bias estimate
    ENDIF
  ENDDO
              
ENDDO

IF (LHOOK) CALL DR_HOOK('RTL_OBERROR',1,ZHOOK_HANDLE)


END SUBROUTINE RTL_OBERROR
