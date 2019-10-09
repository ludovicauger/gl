SUBROUTINE lfiread(lunit,nlon,nlat,inkey,fld)

 !
 ! Read a field from a lfi file
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind,           ONLY : jpim,jpib,jprb,jprd
 USE typez,            ONLY : trans,grib_api_key
 USE grib_api_list,    ONLY : print_grib_api_key
 USE fa_and_grib,      ONLY : find_grb
 USE namelist_control, ONLY : printlev

 IMPLICIT NONE 

 ! Input
 INTEGER(KIND=jpim),       INTENT(IN   ) :: lunit
 INTEGER(KIND=jpim),       INTENT(INOUT) :: nlon,nlat
 TYPE(grib_api_key), INTENT(INOUT) :: inkey
 REAL(KIND=jprb),          INTENT(OUT  ) :: fld(nlon,nlat)

 ! Local

 INTEGER(KIND=jpim) i,j,iret,ipos,ilen,istart

 CHARACTER(len=30) :: txt

 INTEGER(KIND=jpib), ALLOCATABLE :: zz(:)
 TYPE(trans) :: t

 !---------------------------------------------------------------

 IF ( inkey%faname == '#' ) THEN
    CALL find_grb(inkey,t,-1)
    IF ( t%pid == -1 ) THEN
       CALL print_grib_api_key('No translation found for:',inkey)
       CALL abort
    ENDIF 
    inkey%faname = t%full_name 
 ENDIF

 ! Search field by name
 CALL lfinfo(iret,lunit,TRIM(inkey%faname),ilen,ipos)

 IF (ilen == 0 ) THEN
    CALL print_grib_api_key(' Could not find',inkey)
    inkey%pos = -1
    RETURN
 ELSE
    inkey%pos = 0
 ENDIF

 IF (ALLOCATED(zz)) DEALLOCATE(zz)
 ALLOCATE(zz(ilen))

 CALL lfilec(iret,lunit,inkey%faname,zz,ilen)
 istart=zz(2)+2+1+nlon+1+1
 ! Copy to field
 DO j=1,nlat
    DO i=1,nlon
       fld(i,j)=TRANSFER(zz( (j-1)*(nlon+2) + i + istart ),1.0_jprd)
    ENDDO
 ENDDO

 txt = 'READ '//TRIM(inkey%faname)//'>'
 IF (printlev > 0 ) CALL print_grib_api_key(txt,inkey)

 DEALLOCATE(zz)

 RETURN

END SUBROUTINE lfiread
