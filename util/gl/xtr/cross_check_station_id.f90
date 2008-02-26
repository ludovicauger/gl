SUBROUTINE cross_check_station_id(n,id)

 IMPLICIT NONE
 
 INTEGER, INTENT(IN) :: n
 INTEGER, INTENT(IN) :: id(n)

 ! Local

 INTEGER :: i,j,ierr

 ierr = 0
 DO i=1,n

    IF ( id(i) == 0 ) CYCLE

    DO j=i+1,n
       IF ( id(i) == id(j) ) THEN
         WRITE(6,*)' Duplicated stations'
         WRITE(6,*)i,id(i)
         WRITE(6,*)j,id(j)
         ierr = -1
       ENDIF
    ENDDO
 ENDDO

 IF ( ierr /= 0 ) CALL abort

END SUBROUTINE

