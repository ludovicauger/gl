MODULE cadre

#ifdef ALADIN

 !
 ! FA/LFI file header definitions
 ! 
 ! Ulf Andrae, SMHI, 2005-2017
 !

 USE glkind, ONLY: jpib,jpim,jprb,jprd

 IMPLICIT NONE

 SAVE

 LOGICAL :: lfainfo         = .FALSE.
 LOGICAL :: do_clear_cadre  = .TRUE.
 LOGICAL :: lxundef_is_set  = .FALSE.
 LOGICAL :: issurfex        = .FALSE.

 INTEGER(KIND=JPIB), ALLOCATABLE :: icad1(:),icad3(:), &
                                    icad6(:),icad7(:), &
                                    icad8(:)
    REAL(KIND=JPRD), ALLOCATABLE :: zcad2(:), &
                                    zcad4(:),zcad5(:)
    REAL(KIND=JPRD), ALLOCATABLE :: saved_zcad4(:)

 REAL(KIND=jprb) :: xundef

 INTEGER(KIND=jpim ) :: lfi_version

 CONTAINS

 !------------------------------------------------------------------------
 !------------------------------------------------------------------------
 !------------------------------------------------------------------------

 SUBROUTINE clear_cadre
 
  IMPLICIT NONE

  IF ( ALLOCATED(icad1) ) DEALLOCATE(icad1)
  IF ( ALLOCATED(icad3) ) DEALLOCATE(icad3)
  IF ( ALLOCATED(icad6) ) DEALLOCATE(icad6)
  IF ( ALLOCATED(icad7) ) DEALLOCATE(icad7)
  IF ( ALLOCATED(icad8) ) DEALLOCATE(icad8)

  IF ( ALLOCATED(zcad2) ) DEALLOCATE(zcad2)
  IF ( ALLOCATED(zcad4) ) DEALLOCATE(zcad4)
  IF ( ALLOCATED(zcad5) ) DEALLOCATE(zcad5)

  xundef      = 1.e20_jprb
  lfi_version = 5
  lxundef_is_set  = .FALSE.

  RETURN

 END SUBROUTINE clear_cadre

 !------------------------------------------------------------------------
 !------------------------------------------------------------------------
 !------------------------------------------------------------------------

 SUBROUTINE clear_falfi

  USE fa_mod, ONLY: fa_com_default, fa_com_default_init, free_fa
  USE lfimod, ONLY: lficom_default, lficom_default_init, free_lfi

  IMPLICIT NONE
  
  INTEGER :: ierr

  IF ( fa_com_default_init ) CALL free_fa(fa_com_default,ierr)
#ifdef FIXME
  IF ( lficom_default_init ) CALL free_lfi(lficom_default,ierr)
#endif

  fa_com_default_init = .FALSE.
  lficom_default_init = .FALSE.

 END SUBROUTINE clear_falfi

 !------------------------------------------------------------------------
 !------------------------------------------------------------------------
 !------------------------------------------------------------------------


 SUBROUTINE set_lfi_xundef(version)

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: version

  SELECT CASE(version)
  CASE(:4)
    xundef = 999._jprb
  CASE(5:)
    xundef = 1.e20_jprb
  END SELECT

  lxundef_is_set = .TRUE.

 END SUBROUTINE set_lfi_xundef

#endif

END MODULE cadre
