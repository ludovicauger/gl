SUBROUTINE musc_2_ascii(nreadkey,      &
                        outfile,       &
                        allfld)
 
 !
 ! Output to ASCII from a MUSC FA file
 !
 ! Ulf Andrae, 2007, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE namelist_control, ONLY : readkey,outgeo,printlev

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),          INTENT(IN) :: nreadkey
 CHARACTER(LEN=*),            INTENT(IN) :: outfile
 REAL(KIND=jprb),             INTENT(IN) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim),PARAMETER  :: ounit = 31
 INTEGER(KIND=jpim)            :: k

 ! ----------------------------------------------------------------

 IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
    WRITE(6,*)'No fields found, no output file written'
    RETURN 
 ENDIF

 OPEN(ounit,FILE=outfile)

 IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

 DO k=1,nreadkey

    ! Cycle if parameters are empty
    IF ( .NOT. readkey(k)%lwrite ) CYCLE
     
    WRITE(ounit,*)readkey(k)%faname,    &
                  readkey(k)%pid,       &
                  readkey(k)%level,     &
                  readkey(k)%levtype,   &
                  allfld(1,1,k)

 ENDDO
 CLOSE(ounit)

 RETURN

END SUBROUTINE musc_2_ascii
