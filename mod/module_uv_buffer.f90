MODULE uv_buffer

 !
 ! Store u/v components for future rotation
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : grib_api_key

 IMPLICIT NONE

 SAVE

 INTEGER(KIND=jpim) :: nuvkey

 REAL(KIND=jprb), ALLOCATABLE :: uvfld(:,:,:)

 TYPE(grib_api_key), ALLOCATABLE  :: uvkey(:)

 LOGICAL :: do_setup_uv_buffer = .TRUE.

 CONTAINS

 !--------------------------------------------------------
 !--------------------------------------------------------
 !--------------------------------------------------------

 SUBROUTINE setup_uv_buffer(nlon,nlat,nkey,key)

  IMPLICIT NONE


  ! Input/output
  INTEGER(KIND=jpim), INTENT(IN) :: nlon,nlat,nkey
  TYPE(grib_api_key), INTENT(IN) :: key(nkey)

  ! Local variables
  INTEGER(KIND=jpim) :: i,j

  !-------------------------------------------------------

  CALL clear_uv_buffer

  nuvkey = 0
  DO i=1,nkey
    IF ( key(i)%uvrelativetogrid /= -1 ) THEN
      nuvkey = nuvkey +1
    ENDIF
  ENDDO

  IF ( MOD(nuvkey,2) /= 0 ) CALL abort
  nuvkey=nuvkey/2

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
