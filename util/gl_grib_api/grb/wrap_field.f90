SUBROUTINE wrap_field(geo1,geo2,n,m,fld)

 ! 
 ! Wrap data symmetrically
 !
 ! Ulf Andrae, SMHI, 2014
 !

 USE glkind,           ONLY : jprb
 USE typez,            ONLY : geometry

 IMPLICIT NONE

 TYPE(geometry), INTENT(IN) :: geo1,geo2
 INTEGER, INTENT(IN) :: n,m
 REAL(KIND=jprb), INTENT(INOUT) :: fld(geo2%nlon,geo2%nlat,n)

 INTEGER :: i
 !-------------------------------------------

 !
 ! Determine size of wrap zone
 !

 i = ( geo2%nlon - geo1%nlon ) / 2

 IF ( i < 0 ) THEN
  WRITE(6,*)'Erroneous call to wrap_field'
  CALL abort
 ENDIF

 !
 ! Copy data on both ends
 !

 fld(i+1:geo1%nlon+i,:,m) = fld(1:geo1%nlon,:,m)
 fld(1:i,:,m)             = fld(geo1%nlon+1:geo1%nlon+i,:,m)
 fld(geo2%nlon-i+1:geo2%nlon,:,m) = fld(i+1:2*i,:,m)

END SUBROUTINE wrap_field

