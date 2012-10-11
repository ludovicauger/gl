SUBROUTINE restag(f,nlon,nlat,s_stag,t_stag,par)

 !
 ! Transform from s_stag staggering to t_stag staggering 
 ! for a given component (U,V)
 ! 
 ! Ulf Andrae, SMHI, 2005
 ! Jisk Attema, 2012, KNMI Identify fields *also* by faname, as fields from host
 !                         model RACMO have non-standard grib codes and 
 !                         shortnames set to 'unknown'
 !

 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nlon,nlat
 REAL(KIND=jprb),    INTENT(INOUT) :: f(nlon,nlat)
 CHARACTER(LEN=*),   INTENT(IN   ) :: par
 CHARACTER(LEN=1),   INTENT(IN   ) :: s_stag,t_stag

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

 UV_TEST :IF ( par == 'u' .OR. par == 'WIND.U.PHYS' ) THEN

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

 ELSEIF ( par == 'v' .OR. par == 'WIND.V.PHYS' ) THEN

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

 ELSE

    WRITE(6,*)'Can not handle this parameter ',par
    CALL abort
   
 ENDIF UV_TEST

 RETURN

END SUBROUTINE restag
