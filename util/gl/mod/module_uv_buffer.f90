MODULE uv_buffer

 !
 ! Store u/v components for future rotation
 !

 USE types

 IMPLICIT NONE

 SAVE

 INTEGER :: nuvkey

 REAL, ALLOCATABLE :: uvfld(:,:,:)

 TYPE(gribkey), ALLOCATABLE  :: uvkey(:)

 LOGICAL :: do_setup_uv_buffer = .TRUE.

 CONTAINS

 !--------------------------------------------------------
 !--------------------------------------------------------
 !--------------------------------------------------------

 SUBROUTINE setup_uv_buffer(nlon,nlat,nlev)

  IMPLICIT NONE

  INTEGER :: nlon,nlat,nlev

  CALL clear_uv_buffer

  ALLOCATE(uvfld(nlon,nlat,nlev),uvkey(nlev))

  nuvkey = 0

  do_setup_uv_buffer = .FALSE.
  
 END SUBROUTINE setup_uv_buffer

 !--------------------------------------------------------
 !--------------------------------------------------------
 !--------------------------------------------------------

 SUBROUTINE clear_uv_buffer
 
  IMPLICIT NONE

  IF ( ALLOCATED (uvfld) ) DEALLOCATE(uvfld)
  IF ( ALLOCATED (uvkey) ) DEALLOCATE(uvkey)

  do_setup_uv_buffer = .TRUE.

  nuvkey = 0

 END SUBROUTINE clear_uv_buffer

 !--------------------------------------------------------
 !--------------------------------------------------------
 !--------------------------------------------------------

END MODULE uv_buffer
