SUBROUTINE lfiread(lunit,nlon,nlat,inkey,fld)

 !
 ! Read a field from a lfi file
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpim,jprb
 USE types
 USE fa_and_grib
 USE griblist
 USE namelist_control, ONLY : printlev

 IMPLICIT NONE 

 ! Input
 INTEGER(KIND=jpim),       INTENT(IN   ) :: lunit
 INTEGER(KIND=jpim),       INTENT(INOUT) :: nlon,nlat
 TYPE(gribkey), INTENT(INOUT) :: inkey
 REAL(KIND=jprb),          INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local

 INTEGER(KIND=jpim) i,j,iret,ipos,ilen,istart

 CHARACTER(len=30) :: txt

 INTEGER(KIND=jprb), ALLOCATABLE :: zz(:)
 TYPE(trans) :: t

 !---------------------------------------------------------------

 IF ( inkey%name == '#' ) THEN
    CALL find_grb(inkey,t,-1)
    IF ( t%par == -1 ) THEN
       WRITE(6,*)'No name to search for in find_grb '
       CALL print_gribkey('',inkey)
       CALL abort
    ENDIF
    inkey%name = t%full_name 
 ENDIF

 ! Search field by name
 call lfinfo(iret,lunit,TRIM(inkey%name),ilen,ipos)

 IF (ilen == 0 ) THEN
    CALL print_gribkey(' Could not find',inkey)
    inkey%pos = -1
    RETURN
 ELSE
    inkey%pos = 0
 ENDIF

 IF (ALLOCATED(zz)) DEALLOCATE(zz)
 ALLOCATE(zz(ilen))

 call lfilec(iret,lunit,inkey%name,zz,ilen)
 istart=zz(2)+2+1+nlon+1+1
 ! Copy to field
 DO j=1,nlat
    DO i=1,nlon
       fld(i,j)=TRANSFER(zz( (j-1)*(nlon+2) + i + istart ),1.0_JPRB)
    ENDDO
 ENDDO

 txt = 'READ '//TRIM(inkey%name)//'>'
 IF (printlev > 0 ) CALL print_gribkey(txt,inkey)

 DEALLOCATE(zz)

 RETURN

END SUBROUTINE lfiread
