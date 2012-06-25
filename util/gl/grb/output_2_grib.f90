SUBROUTINE output_2_grib(inkey,         &
                         nreadkey,      &
                         outfile,       &
                         allfld)
 
 !
 ! Output to GRIB
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE namelist_control, ONLY : readkey,outgeo,printlev,lffmin,ffmin,   &
                              rmisval,imisval
 USE griblist,         ONLY : do_set_ksec,print_gribkey

 IMPLICIT NONE

 ! Input
 TYPE (gribkey),   INTENT(INOUT) :: inkey
 INTEGER(KIND=jpim),          INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile
 REAL(KIND=jprb),             INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: j,iret,ounit
 LOGICAL :: lbitmap
 
 ! ----------------------------------------------------------------

 lbitmap = .FALSE.

 !        
 ! Create a new gribfile
 !

 IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
    WRITE(6,*)'No fields found, no output file written'
    RETURN 
 ENDIF

 CALL pbopen(ounit,outfile,'W',iret)
 IF (iret /= 0 ) THEN
    WRITE(6,*)'Could not open ',TRIM(outfile),iret
    CALL abort
 ENDIF

 IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

 do_set_ksec = .TRUE.

 !
 ! Check if we have any missing data
 !

!DO j=1,nreadkey
!   IF ( ANY(ABS(allfld(:,:,j)-rmisval)<1.e-6_jprb)) THEN
!      lbitmap = .TRUE.
!      WRITE(6,*)'Bitmap is on and missing data set to',rmisval
!      EXIT
!   ENDIF
!ENDDO

 DO j=1,nreadkey

    IF (       readkey(j)%ppp == 0 .OR.      &
         .NOT. readkey(j)%lwrite        ) CYCLE

    inkey%name = readkey(j)%name
    inkey%ggg  = readkey(j)%ggg
    inkey%ppp  = readkey(j)%ppp
    inkey%ttt  = readkey(j)%ttt
    inkey%lll  = readkey(j)%lll
    inkey%tri  = readkey(j)%tri
    inkey%nobits  = readkey(j)%nobits

!    IF ( do_set_ksec ) THEN
!      CALL set_ksec(inkey,outgeo,lffmin,ffmin,lbitmap,imisval,rmisval)
!      CALL set_zsec2(outgeo)
!       do_set_ksec = .FALSE.
!   ENDIF

    CALL gwrite(ounit,outgeo,inkey,allfld(:,:,j))

 ENDDO

 CALL pbclose(ounit,iret)

 RETURN

END SUBROUTINE output_2_grib
