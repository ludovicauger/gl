SUBROUTINE AERO_INIT( KDIM, GEMSL)

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : NACTAERO
USE YOMPHYDER ,ONLY : DIMENSION_TYPE, GEMS_LOCAL_TYPE

!-----------------------------------------------------------------------
! ****  AERO_INIT - Initialization for aerosols
!
!   F. Vana  (ECMWF)
!
!     MODIFICATIONS.
!     -------------
!    Original 18-May-2012
!
!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AERO_INIT',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

ALLOCATE( GEMSL%ZCAERO (KDIM%KLON,KDIM%KLEV,NACTAERO) )
ALLOCATE( GEMSL%ZAEROP (KDIM%KLON,KDIM%KLEV,NACTAERO) )
GEMSL%ZCAERO (:,:,:)=0._JPRB
GEMSL%ZAEROP (:,:,:)=0._JPRB

!-- diagnostic fluxes
ALLOCATE( GEMSL%ZAERSRC(KDIM%KLON,NACTAERO) )
ALLOCATE( GEMSL%ZAERDDP(KDIM%KLON,NACTAERO) )
ALLOCATE( GEMSL%ZAERSDM(KDIM%KLON,NACTAERO) )
GEMSL%ZAERSRC(:,:)=0._JPRB
GEMSL%ZAERDDP(:,:)=0._JPRB
GEMSL%ZAERSDM(:,:)=0._JPRB

! Extra arrays for aerosol 
ALLOCATE( GEMSL%ZAERFLX(KDIM%KLON,12,9))
ALLOCATE( GEMSL%ZAERLIF(KDIM%KLON,9)   )
ALLOCATE( GEMSL%ZTAUAER(KDIM%KLON,KDIM%KLEV,6) )
ALLOCATE( GEMSL%ZAERLISI(KDIM%KLON,KDIM%KLEV,6) )
GEMSL%ZAERFLX(:,:,:)=0._JPRB
GEMSL%ZAERLIF(:,:)=0._JPRB
GEMSL%ZTAUAER(:,:,:)=0._JPRB
GEMSL%ZAERLISI(:,:,:)=0._JPRB

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AERO_INIT',1,ZHOOK_HANDLE)
END SUBROUTINE AERO_INIT
