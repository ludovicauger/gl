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

  ! Parameters
  INTEGER(KIND=jpim), PARAMETER :: nuvlist        = 2
  CHARACTER(LEN=2),   PARAMETER :: uvlist(nuvlist)=(/'u','v'/)

  ! Local variables
  INTEGER(KIND=jpim) :: i,j

  !-------------------------------------------------------

  CALL clear_uv_buffer

  nuvkey = 0
  DO j=1,nuvlist

     DO i=1,nkey
        IF ( key(i)%shortname == uvlist(j) ) nuvkey = nuvkey +1
     ENDDO

     IF ( nuvkey > 0 ) EXIT
    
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
