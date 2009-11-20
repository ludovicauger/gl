SUBROUTINE scum_2_ascii(inkey,         &
                        nreadkey,      &
                        outfile,       &
                        allfld)
 
 !
 ! Output to ASCII from a SCUM FA file
 !
 ! Ulf Andrae, 2007, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE types,            ONLY : geometry,gribkey
 USE namelist_control, ONLY : readkey,outgeo,printlev

 IMPLICIT NONE

 ! Input
 TYPE (gribkey),   INTENT(INOUT) :: inkey
 INTEGER(KIND=jpim),          INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile
 REAL(KIND=jprb),             INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim),PARAMETER  :: ounit = 31
 INTEGER(KIND=jpim)            :: i,j,k

 CHARACTER(LEN=200) :: ctmp
 CHARACTER(LEN=003) :: cnum
 
 ! ----------------------------------------------------------------

 IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
    WRITE(6,*)'No fields found, no output file written'
    RETURN 
 ENDIF


 DO j=1,outgeo%nlat
 DO i=1,outgeo%nlon

    IF ( outgeo%nlon == 1 .AND. outgeo%nlat == 1 ) THEN
       ctmp = TRIM(outfile)
    ELSE
       WRITE(cnum,'(I3.3)')i
       ctmp = TRIM(outfile)//'_'//cnum
    ENDIF

    OPEN(ounit,FILE=ctmp)

    IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(ctmp)

    DO k=1,nreadkey

       ! Cycle if parameters are empty
       IF ( .NOT. readkey(k)%lwrite ) CYCLE
       IF ( readkey(k)%ppp    == 0  ) CYCLE
   
     
       WRITE(ounit,*)readkey(k)%name,    &
                     readkey(k)%ppp,     &
                     readkey(k)%lll,     &
                     readkey(k)%ttt,     &
                     allfld(i,j,k)

    ENDDO
    CLOSE(ounit)
 ENDDO
 ENDDO


 RETURN

END SUBROUTINE scum_2_ascii
