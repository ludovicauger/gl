SUBROUTINE restag(f,nlon,nlat,s_stag,t_stag,par)

 !
 ! Transform from s_stag staggering to t_stag staggering 
 ! for a given component (U,V)
 ! 
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim)         , INTENT(IN   ) :: nlon,nlat,par
 REAL(KIND=jprb)            , INTENT(INOUT) :: f(nlon,nlat)
 CHARACTER(LEN=1), INTENT(IN   ) :: s_stag,t_stag

 ! Local

 INTEGER(KIND=jpim) :: i,j

 REAL(KIND=jprb) :: wrk(nlon,nlat)

 ! -----------------------------------

 ! Check that staggering is set
 IF ( s_stag == '#' .OR. t_stag == '#' ) THEN
    WRITE(6,*)' s_stag or t_stag not set',s_stag,t_stag
    CALL abort
 ENDIF

 ! Return if equal
 IF ( s_stag == t_stag ) RETURN

 UV_TEST :IF (par == 33 .OR. par == 131) THEN

  !
  ! U - component
  !

  ! Test on input staggering
  SELECT CASE(s_stag)

  CASE('C')

    ! Test on output staggering

    IF (t_stag == 'A') THEN

       wrk = f
 
       DO j=2,nlat
       DO i=2,nlon
          f(i,j) = (wrk(i-1,j)+wrk(i,j))*0.5_jprb
       ENDDO
       ENDDO

    ELSE 

       WRITE(6,*)'Can not handle this staggering ',t_stag
       CALL abort

    ENDIF

  CASE('A')

    ! Test on output staggering

    IF (t_stag == 'C') THEN
 
       wrk = f
 
       DO j=1,nlat-1
       DO i=1,nlon-1
          f(i,j) = (wrk(i,j)+wrk(i+1,j))*0.5_jprb
       ENDDO
       ENDDO
    ELSE 

       WRITE(6,*)'Can not handle this staggering ',t_stag
       CALL abort

    ENDIF

  CASE DEFAULT

    WRITE(6,*)'Can not handle this staggering ',s_stag
    CALL abort

  END SELECT

 ELSEIF ( par == 34  .OR. par == 132) THEN

  !
  ! V - component
  !

  ! Test on input staggering

  SELECT CASE(s_stag)

  CASE('C')

    ! Test on output staggering

    IF (t_stag == 'A') THEN
 
       wrk = f

       DO j=2,nlat
       DO i=2,nlon
          f(i,j) = (wrk(i,j-1)+wrk(i,j))*0.5_jprb
       ENDDO
       ENDDO

    ELSE 

       WRITE(6,*)'Can not handle this staggering ',t_stag
       CALL abort

    ENDIF

  CASE('A')

    ! Test on output staggering

    IF (t_stag == 'C') THEN
 
       wrk = f 
 
       DO j=1,nlat-1
       DO i=1,nlon-1
          f(i,j) = (wrk(i,j)+wrk(i,j+1))*0.5_jprb
       ENDDO
       ENDDO

    ELSE 

       WRITE(6,*)'Can not handle this staggering ',t_stag
       CALL abort

    ENDIF

  CASE DEFAULT

    WRITE(6,*)'Can not handle this staggering ',s_stag
    CALL abort

  END SELECT

 ENDIF UV_TEST

 RETURN

END SUBROUTINE restag
