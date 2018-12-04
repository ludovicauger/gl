      MODULE mod_jb
!
      use glkind, only : jpim,jprb
      use mod_kons, only : missing

      implicit none

      REAL(KIND=JPRB) :: REDNMC 

      REAL(KIND=JPRB), ALLOCATABLE :: ZFCOVD(:,:,:), ZFCOVP(:,:,:), ZFCOVQ(:,:,:), ZFCOVTPS(:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZFGEVECS_P(:,:,:), ZFGEVECS_D(:,:,:), ZFGEVALS_P(:,:), ZFGEVALS_D(:,:)
      REAL(KIND=JPRB), ALLOCATABLE :: ZFGEHCOR_P(:,:), ZFGEHCOR_D(:,:), ZFGESTD_P(:), ZFGESTD_D(:) 

      END MODULE mod_jb 
