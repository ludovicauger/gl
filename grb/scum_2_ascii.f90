SUBROUTINE scum_2_ascii(inkey,         &
                        nreadkey,      &
                        outfile,       &
                        allfld)
 
 !
 ! Output to ASCII
 !
 ! Ulf Andrae, 2007, SMHI
 !

 ! Modules

 USE types,            ONLY : geometry,gribkey
 USE namelist_control, ONLY : readkey,outgeo,printlev
 USE griblist,         ONLY : do_set_ksec,print_gribkey
 USE interpol,         ONLY : lat,lon,clear_interpol,setup_interpol

 IMPLICIT NONE

 ! Input
 TYPE (gribkey),   INTENT(INOUT) :: inkey
 INTEGER,          INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile
 REAL,             INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER,PARAMETER  :: ounit = 31
 INTEGER :: i,j,k
 
 ! ----------------------------------------------------------------

 !        
 ! Create an ascii file
 !

 IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
    WRITE(6,*)'No fields found, no output file written'
    RETURN 
 ENDIF

 OPEN(ounit,FILE=outfile)

 IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

 DO k=1,nreadkey

    IF ( .NOT. readkey(k)%lwrite ) CYCLE
    IF ( readkey(k)%ppp    == 0  ) CYCLE

    WRITE(ounit,*)readkey(k)%name,    &
                  readkey(k)%ppp,     &
                  readkey(k)%lll,     &
                  readkey(k)%ttt,     &
                  allfld(i,j,k)

 ENDDO

 CLOSE(ounit)

 CALL clear_interpol

 RETURN

END SUBROUTINE scum_2_ascii
