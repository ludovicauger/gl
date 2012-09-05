SUBROUTINE AERO_INIT( KLON, KLEV, &
   & PCAERO, PAEROP, PAERSRC, PAERDDP, PAERSDM, &
   & PAERFLX, PAERLIF, PTAUAER, PAERLISI)

!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : NACTAERO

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

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
REAL(KIND=JPRB), POINTER         :: PCAERO(:,:,:)
REAL(KIND=JPRB), POINTER         :: PAEROP(:,:,:)
REAL(KIND=JPRB), POINTER         :: PAERSRC(:,:)
REAL(KIND=JPRB), POINTER         :: PAERDDP(:,:)
REAL(KIND=JPRB), POINTER         :: PAERSDM(:,:)
REAL(KIND=JPRB), POINTER         :: PAERFLX(:,:,:)
REAL(KIND=JPRB), POINTER         :: PAERLIF(:,:)
REAL(KIND=JPRB), POINTER         :: PTAUAER(:,:,:)
REAL(KIND=JPRB), POINTER         :: PAERLISI(:,:,:)

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AERO_INIT',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

ALLOCATE( PCAERO (KLON,KLEV,NACTAERO) )
ALLOCATE( PAEROP (KLON,KLEV,NACTAERO) )
PCAERO (:,:,:)=0._JPRB
PAEROP (:,:,:)=0._JPRB

!-- diagnostic fluxes
ALLOCATE( PAERSRC(KLON,NACTAERO) )
ALLOCATE( PAERDDP(KLON,NACTAERO) )
ALLOCATE( PAERSDM(KLON,NACTAERO) )
PAERSRC(:,:)=0._JPRB
PAERDDP(:,:)=0._JPRB
PAERSDM(:,:)=0._JPRB

! Extra arrays for aerosol 
ALLOCATE( PAERFLX(KLON,12,9))
ALLOCATE( PAERLIF(KLON,9)   )
ALLOCATE( PTAUAER(KLON,KLEV,6) )
ALLOCATE( PAERLISI(KLON,KLEV,6) )
PAERFLX(:,:,:)=0._JPRB
PAERLIF(:,:)=0._JPRB
PTAUAER(:,:,:)=0._JPRB
PAERLISI(:,:,:)=0._JPRB

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AERO_INIT',1,ZHOOK_HANDLE)
END SUBROUTINE AERO_INIT


