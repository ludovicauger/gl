SUBROUTINE dump_file(id)
 
 !
 ! dump_file content in array
 !
 ! Ulf Andrae, 2006, SMHI
 !

 ! Modules

 USE types,     ONLY : geometry,gribkey

 USE griblist,  ONLY : glist,lgribinfo,lmakemean,lgribprint
 USE namelist_control, ONLY : lread_grib,lread_fa,lread_lfi

 USE filedump
 IMPLICIT NONE


 ! Input

 INTEGER,          INTENT(IN)    :: id


 ! Local

 INTEGER :: j,lunit,ierr

 ! Function

 ! ----------------------------------------------------------------

 lunit = 30 + id

 !
 ! Open infile in order to get geometry and fill file index
 !

 lgribprint = .FALSE.
 lgribinfo  = .FALSE.
 lmakemean  = .FALSE.

 CALL aopen(lunit,dump(id)%file)

 ! Copy griblist key

 dump(id)%nkey = glist%nkey
 ALLOCATE(dump(id)%key(dump(id)%nkey))

 DO j=1,glist%nkey
    dump(id)%key(j) = glist%key(j)
 ENDDO

 dump(id)%geo = glist%geo

 ! Allocate fields
 ALLOCATE(dump(id)%fld(dump(id)%geo%nlon,dump(id)%geo%nlat,dump(id)%nkey))

 !
 ! Loop over all fields in the infile 
 ! and interpolate or copy them
 !

 DO j=1,dump(id)%nkey
    CALL aread(lunit,dump(id)%geo%nlon,dump(id)%geo%nlat,dump(id)%key(j),dump(id)%fld(:,:,j))
    IF (dump(id)%key(j)%pos < 0 ) CALL abort
 ENDDO

 CALL aclose(lunit,ierr)
 RETURN

END SUBROUTINE dump_file
