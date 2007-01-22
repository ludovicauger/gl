SUBROUTINE output_2_gp(allfld,nreadkey)
 
 !
 ! Output of gridpoint data
 !
 ! Ulf Andrae, 2005, SMHI
 !

 ! Modules

 USE namelist_control, ONLY : outgeo,readkey,gplat,gplon,order
 USE interpol,         ONLY : ii,jj

 IMPLICIT NONE

 ! Input

 INTEGER, INTENT(IN) ::nreadkey
 REAL,    INTENT(IN) ::allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER :: i,j

 CHARACTER(LEN=16) :: filename =' '
 CHARACTER(LEN=12)  :: form  = '(xxen13.3e2)'


 ! ----------------------------------------------------------------


 WRITE(filename,'(A2,I4.4,3I2.2,A1,I3.3)') &
 'gp',                  &
 readkey(1)%yy,         &
 readkey(1)%mm,         &
 readkey(1)%dd,         &
 readkey(1)%hh,         &
 '+',                   &
 readkey(1)%ff 

 OPEN(10,file=filename)

 WRITE(6,*)'OPEN ',filename

 WRITE(form(2:3),'(I2.2)')nreadkey
 WRITE(10,*)nreadkey
 DO j=1,nreadkey
    WRITE(10,*)readkey(j)%ggg,     &
               readkey(j)%ppp,     &
               readkey(j)%lll,     &
               readkey(j)%ttt,     &
               readkey(j)%name
 ENDDO

 WRITE(10,*)outgeo%nlon

 IF ( ALLOCATED(ii) .AND. ALLOCATED(jj) .AND. order == 0 ) THEN
    DO i=1,outgeo%nlon
       WRITE(10,'(I3,2F10.3,2I5)')i,gplat(i),gplon(i),ii(i,1),jj(i,1)
       WRITE(10,form)allfld(i,1,:)
    ENDDO
 ELSE
    DO i=1,outgeo%nlon
       WRITE(10,*)i,gplat(i),gplon(i)
       WRITE(10,form)allfld(i,1,:)
    ENDDO
 ENDIF

 CLOSE(10)

 RETURN

END SUBROUTINE output_2_gp
