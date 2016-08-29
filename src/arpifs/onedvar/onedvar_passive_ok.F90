LOGICAL FUNCTION ONEDVAR_PASSIVE_OK( KFAIL)

!**** 1D-Var in clouds/precipitation for SSM/I radiances

! Checks a 1DVar failure code bitfield to see if it corresponds
! to an observation which is OK, or else is to be passively monitored 
! (clear sky or passive monitoring bits set) but is otherwise OK 
! (no other bits set).

! 19-Mar-2007  A Geer  First implementation

USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK, ONLY: LHOOK, DR_HOOK
USE YOMONEDVAR, ONLY: IFAIL_PASSIVE, IFAIL_CLEAR

IMPLICIT NONE                         

INTEGER (KIND=JPIM), INTENT (IN) :: KFAIL   

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('onedvar_passive_ok',0,ZHOOK_HANDLE)
      
ONEDVAR_PASSIVE_OK = &
 & (KFAIL == 0) .OR. &  ! Cloudy, OK
 & (kfail == ibset(0,ifail_clear)) .or. & ! Clear, OK otherwise
 & (kfail == ibset(0,ifail_passive)) .or. & ! Passive, cloudy, OK otherwise
 & (kfail == ibset(ibset(0,ifail_passive),ifail_clear)) ! Passive, clear, OK otherwise 
 
IF (LHOOK) CALL DR_HOOK('onedvar_passive_ok',1,ZHOOK_HANDLE)

END FUNCTION ONEDVAR_PASSIVE_OK
