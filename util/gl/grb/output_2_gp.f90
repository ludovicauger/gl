SUBROUTINE output_2_gp(allfld,nreadkey,outfile)
 
 !
 ! Output of gridpoint data
 !
 ! Ulf Andrae, 2005, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE griblist, ONLY : print_gribkey
 USE namelist_control, ONLY : outgeo,readkey,gplat,gplon,order
 USE interpol,         ONLY : ii_0,jj_0

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim),         INTENT(IN) :: nreadkey
 REAL(KIND=jprb),            INTENT(IN) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 CHARACTER(LEN=*),INTENT(IN) :: outfile

 ! Local

 INTEGER(KIND=jpim) :: i,j,nwrite,nreclgth

 CHARACTER(LEN=200) :: filename =' '
 CHARACTER(LEN= 13) :: form  = '(xxxen15.5e2)'

 REAL(KIND=jprb), ALLOCATABLE :: tmp(:,:)

 ! ----------------------------------------------------------------

 ! Determine number of fileds to be written

 nwrite = 0
 DO i=1,nreadkey
    IF ( readkey(i)%lwrite ) CALL print_gribkey('Write:',readkey(i))
    IF ( readkey(i)%lwrite ) nwrite = nwrite + 1
 ENDDO
 WRITE(form(2:4),'(I3.3)')nwrite
 nreclgth=MAX(nwrite*15,5*15)

 ALLOCATE(tmp(outgeo%nlon,nwrite))

 j = 0
 DO i=1,nreadkey
    IF ( readkey(i)%lwrite ) THEN
       j = j + 1
       tmp(:,j) = allfld(:,1,i)
    ENDIF
 ENDDO


 IF ( LEN(TRIM(outfile)) == 0 ) THEN
 
    WRITE(filename,'(A2,I4.4,3I2.2,A1,I3.3)') &
    'gp',                  &
    readkey(1)%yy,         &
    readkey(1)%mm,         &
    readkey(1)%dd,         &
    readkey(1)%hh,         &
    '+',                   &
    readkey(1)%ff 

 ELSE
    filename = TRIM(outfile)
 ENDIF

 OPEN(10,FILE=filename,RECL=nreclgth)
 WRITE(6,'(2A)')'Open:',TRIM(filename)
 WRITE(10,*)nwrite

 DO j=1,nreadkey

    IF ( .NOT. readkey(j)%lwrite ) CYCLE 

    WRITE(10,*)readkey(j)%ggg,     &
               readkey(j)%ppp,     &
               readkey(j)%lll,     &
               readkey(j)%ttt,     &
               readkey(j)%name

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
