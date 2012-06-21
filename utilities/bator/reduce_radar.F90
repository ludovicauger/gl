!########################################
SUBROUTINE REDUCE_RADAR(kobs,nx,ny,ifreq)
!########################################
!
! Routine effectuant un sous echantillonage des donnees radar
!
!  Th. Montmerle (CNRM/GMAP) : fevrier 2007

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

IMPLICIT NONE

! Declarations
!--------------
INTEGER(KIND=JPIM), INTENT(IN) :: kobs
INTEGER(KIND=JPIM), INTENT(IN) :: nx,ny,ifreq

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) ::  i,j,iobs0
!------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('REDUCE_RADAR',0,ZHOOK_HANDLE)

WRITE(NULOUT,*) '===>> REDUCE_RADAR'
WRITE(NULOUT,*) '  1 profil sur ',ifreq,' elimine'

DO i=1,nx
   DO j=1,ny
      iobs0 = i + (j-1)*nx
      IF ((MODULO(j,ifreq) /= 0).OR.(MODULO(i,ifreq) /= 0)) THEN
         ZENT(kobs+iobs0,NCINLV) = 0
      ENDIF
   ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('REDUCE_RADAR',1,ZHOOK_HANDLE)

END SUBROUTINE REDUCE_RADAR

