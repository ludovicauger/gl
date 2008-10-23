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

 SUBROUTINE setup_uv_buffer(nlon,nlat,nkey,key)

  IMPLICIT NONE

  INTEGER, INTENT(IN) :: nlon,nlat,nkey
  TYPE(gribkey), INTENT(IN) :: key(nkey)

  INTEGER :: i

  CALL clear_uv_buffer

  nuvkey = 0
  DO i=1,nkey
     IF ( key(i)%ppp == 033 ) nuvkey = nuvkey +1
  ENDDO

  ALLOCATE(uvfld(nlon,nlat,nuvkey),uvkey(nuvkey))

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
