MODULE cadre

#ifdef ALADIN

 !
 ! FA file header definitions
 ! 
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpib,jpim,jprb

 IMPLICIT NONE

 SAVE

 LOGICAL :: lfainfo         = .FALSE.
 LOGICAL :: use_saved_cadre = .FALSE.

 INTEGER(KIND=JPIB), ALLOCATABLE :: icad1(:),icad3(:),icad6(:),icad7(:)
    REAL(KIND=JPRB), ALLOCATABLE :: zcad(:),zcad2(:),zcad4(:),zcad5(:)
    REAL(KIND=JPRB), ALLOCATABLE :: saved_zcad4(:)

 CONTAINS

 SUBROUTINE clear_cadre
 
  IMPLICIT NONE

  IF ( ALLOCATED(zcad ) ) DEALLOCATE(zcad )
  IF ( ALLOCATED(icad1) ) DEALLOCATE(icad1)
  IF ( ALLOCATED(zcad2) ) DEALLOCATE(zcad2)
  IF ( ALLOCATED(icad3) ) DEALLOCATE(icad3)
  IF ( ALLOCATED(zcad4) ) DEALLOCATE(zcad4)
  IF ( ALLOCATED(zcad5) ) DEALLOCATE(zcad5)
  IF ( ALLOCATED(icad6) ) DEALLOCATE(icad6)
  IF ( ALLOCATED(icad7) ) DEALLOCATE(icad7)

  RETURN

 END SUBROUTINE clear_cadre


#endif


END MODULE cadre

