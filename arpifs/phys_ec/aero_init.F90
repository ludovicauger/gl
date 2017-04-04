SUBROUTINE AERO_INIT(YGFL,KDIM,GEMSL)

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOMPHYDER, ONLY : DIMENSION_TYPE, GEMS_LOCAL_TYPE

!-----------------------------------------------------------------------
! ****  AERO_INIT - Initialization for aerosols
!
!   F. Vana  (ECMWF)
!
!     MODIFICATIONS.
!     -------------
!    Original 18-May-2012
!    JJMorcrette 20131001 MACC-related diagnostics
!
!-----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TYPE_GFLD)                 ,INTENT(INOUT) :: YGFL
TYPE (DIMENSION_TYPE)          , INTENT (IN)   :: KDIM
TYPE (GEMS_LOCAL_TYPE)         , INTENT(INOUT) :: GEMSL

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AERO_INIT',0,ZHOOK_HANDLE)
ASSOCIATE(NACTAERO=>YGFL%NACTAERO)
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
ALLOCATE( GEMSL%ZTAUAER(KDIM%KLON,KDIM%KLEV,7) )
ALLOCATE( GEMSL%ZAERLISI(KDIM%KLON,KDIM%KLEV,6) )
GEMSL%ZAERFLX(:,:,:)=0._JPRB
GEMSL%ZAERLIF(:,:)=0._JPRB
GEMSL%ZTAUAER(:,:,:)=0._JPRB
GEMSL%ZAERLISI(:,:,:)=0._JPRB

ALLOCATE( GEMSL%ZAERTAULT(KDIM%KLON,KDIM%KLEV,2) )
ALLOCATE( GEMSL%ZAERTAULB(KDIM%KLON,KDIM%KLEV,2) )
ALLOCATE( GEMSL%ZAERASYL(KDIM%KLON,KDIM%KLEV,2) )
GEMSL%ZAERTAULT(:,:,:)=0._JPRB
GEMSL%ZAERTAULB(:,:,:)=0._JPRB
GEMSL%ZAERASYL(:,:,:)=0._JPRB

!ALLOCATE( PAERFLX(KLON,12,9))
!ALLOCATE( PAERLIF(KLON,9)   )
!ALLOCATE( PTAUAER(KLON,KLEV,7) )
!ALLOCATE( PAERLISI(KLON,KLEV,6) )
!PAERFLX(:,:,:)=0._JPRB
!PAERLIF(:,:)=0._JPRB
!PTAUAER(:,:,:)=0._JPRB
!PAERLISI(:,:,:)=0._JPRB

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AERO_INIT',1,ZHOOK_HANDLE)
END SUBROUTINE AERO_INIT
