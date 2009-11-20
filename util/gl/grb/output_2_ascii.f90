SUBROUTINE output_2_ascii(inkey,         &
                          nreadkey,      &
                          outfile,       &
                          allfld)
 
 !
 ! Output to ASCII
 !
 ! Ulf Andrae, 2007, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE types,            ONLY : geometry,gribkey
 USE namelist_control, ONLY : readkey,outgeo,printlev
 USE griblist,         ONLY : do_set_ksec,print_gribkey
 USE interpol,         ONLY : lat,lon,clear_interpol,setup_interpol

 IMPLICIT NONE

 ! Input
 TYPE (gribkey),   INTENT(INOUT) :: inkey
 INTEGER(KIND=jpim),          INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile
 REAL(KIND=jprb),             INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim),PARAMETER  :: ounit = 31
 INTEGER(KIND=jpim) :: i,j,k
 
 ! ----------------------------------------------------------------

 !        
 ! Create an ascii file
 !
 CALL clear_interpol
 CALL setup_interpol(outgeo,outgeo)

 IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
    WRITE(6,*)'No fields found, no output file written'
    RETURN 
 ENDIF

 OPEN(ounit,FILE=outfile)

 IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

!WRITE(ounit,*)outgeo%nlon,outgeo%nlat

 DO k=1,nreadkey

    IF ( .NOT. readkey(k)%lwrite ) CYCLE
    IF ( readkey(k)%ppp    == 0  ) CYCLE

!   WRITE(ounit,*)'#',readkey(k)%ppp,     &
!                     readkey(k)%lll,     &
!                     readkey(k)%ttt

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          WRITE(ounit,*)lat(i,j),lon(i,j),allfld(i,j,k)
       ENDDO
    ENDDO

 ENDDO

 CLOSE(ounit)

 CALL clear_interpol

 RETURN

END SUBROUTINE output_2_ascii
