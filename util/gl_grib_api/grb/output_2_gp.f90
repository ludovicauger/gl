SUBROUTINE output_2_gp(allfld,nreadkey,outfile)
 
 !
 ! Output of gridpoint data
 !
 ! Ulf Andrae, 2005, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE grib_api_list,    ONLY : print_grib_api_key
 USE namelist_control, ONLY : outgeo,readkey,gplat,gplon,order
 USE interpol,         ONLY : ii_0,jj_0

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim),         INTENT(IN) :: nreadkey
 REAL(KIND=jprb),            INTENT(IN) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 CHARACTER(LEN=*),INTENT(IN) :: outfile

 ! Local

 INTEGER(KIND=jpim) :: i,j,nwrite

 CHARACTER(LEN=200) :: filename =' '
 CHARACTER(LEN= 13) :: form  = '(xxxen15.5e2)'

 REAL(KIND=jprb), ALLOCATABLE :: tmp(:,:)

 ! ----------------------------------------------------------------

 ! Determine number of fileds to be written

 nwrite = 0
 DO i=1,nreadkey
    IF ( readkey(i)%lwrite ) CALL print_grib_api_key('Write:',readkey(i))
    IF ( readkey(i)%lwrite ) nwrite = nwrite + 1
 ENDDO
 WRITE(form(2:4),'(I3.3)')nwrite

 ALLOCATE(tmp(outgeo%nlon,nwrite))

 j = 0
 DO i=1,nreadkey
    IF ( readkey(i)%lwrite ) THEN
       j = j + 1
       tmp(:,j) = allfld(:,1,i)
    ENDIF
 ENDDO


 IF ( LEN(TRIM(outfile)) == 0 ) THEN
 
    WRITE(filename,'(A2,I8.8,A1,I4.4,A1,I3.3)') &
    'gp',                  &
    readkey(1)%date,       &
    '_',                   &
    readkey(1)%time,       &
    '+',                   &
    readkey(1)%endstep 

 ELSE
    filename = TRIM(outfile)
 ENDIF

 OPEN(10,file=filename)
 WRITE(6,'(2A)')'Open:',TRIM(filename)
 WRITE(10,*)nwrite

 DO j=1,nreadkey

    IF ( .NOT. readkey(j)%lwrite ) CYCLE 

    WRITE(10,*)readkey(j)%t2v,           &
               readkey(j)%shortname,     &
               readkey(j)%level,         &
               readkey(j)%levtype,       &
               readkey(j)%faname

 ENDDO

 WRITE(10,*)outgeo%nlon

 ! Make sure the values fit in the format
 WHERE ( ABS(tmp(:,:)) < 1.e-35_jprb ) tmp(:,:) = 0.0_jprb

 IF ( ALLOCATED(ii_0) .AND. ALLOCATED(jj_0) .AND. order == 0 ) THEN
    DO i=1,outgeo%nlon
       WRITE(10,'(I4,2F10.3,2I5)')i,gplat(i),gplon(i),ii_0(i,1),jj_0(i,1)
       WRITE(10,form)tmp(i,:)
    ENDDO
 ELSE
    DO i=1,outgeo%nlon
       WRITE(10,*)i,gplat(i),gplon(i)
       WRITE(10,form)tmp(i,:)
    ENDDO
 ENDIF

 CLOSE(10)

 DEALLOCATE(tmp)

 RETURN

END SUBROUTINE output_2_gp
