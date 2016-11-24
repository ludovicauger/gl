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
USE DBASE_VIEW_MOD, ONLY: DBASE_VIEW
USE YOMVAR    ,ONLY : LMONITOR_OBSTATFC
IMPLICIT NONE

TYPE(DBASE_VIEW), INTENT(INOUT)  :: ROBODY 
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

  DO JBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1) - 1
           
    ICHAN = NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)) 

    ROBODY%DATA(JBODY,ROBODY%OBS_ERROR_AT_ERRSTAT) = ROERR_LRAD(ISENSOR,ICHAN)   ! Obs error
    ROBODY%DATA(JBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT) = ROERR_LRAD(ISENSOR,ICHAN)   ! Final error 
    IF (.NOT. LMONITOR_OBSTATFC) THEN    
    ROBODY%DATA(JBODY,ROBODY%BIASCORR_AT_BODY) = ROBIAS_LRAD(ISENSOR,ICHAN)   ! Bias estimate
    ENDIF
  ENDDO
              
ENDDO

IF (LHOOK) CALL DR_HOOK('RTL_OBERROR',1,ZHOOK_HANDLE)


END SUBROUTINE RTL_OBERROR
