 SUBROUTINE check_key(k,g,n)

    !
    ! Search for matching key in a keylist
    !
    ! Ulf Andrae, SMHI, 2011
    !

    USE glkind, ONLY : jpim
    USE typez, ONLY : grib_api_key
    USE grib_api_list, ONLY : print_grib_api_key

    IMPLICIT NONE

    ! Input
    INTEGER(KIND=jpim), INTENT(IN   ) :: n
    TYPE(grib_api_key), INTENT(IN   ) :: g(n)
    TYPE(grib_api_key), INTENT(INOUT) :: k

    ! Local
    INTEGER(KIND=jpim) :: i
    LOGICAL :: found

    !--------------------------------------------

    k%pos = -1

    IF ( k%shortname == 'unknown' .OR. &
         k%shortname == '#'            ) THEN

     CHECK_PID  : DO i=1,n

       found = (                               &
         k%level      == g(i)%level     .AND.  &
         k%pid        == g(i)%pid       .AND.  &
         k%levtype    == g(i)%levtype   .AND.  &
         k%tri        == g(i)%tri       .AND.  &
         k%date       == g(i)%date      .AND.  &
         k%time       == g(i)%time      .AND.  &
         k%endstep    == g(i)%endstep   .AND.  &
         k%startstep  == g(i)%startstep        &
        )

      IF ( k%member /= -1 ) THEN
         found = ( found .AND. &
                   k%member == g(i)%member )
      ENDIF

      IF ( found ) THEN 
         IF ( k%pos /= -1 ) THEN
            WRITE(6,*)'Found duplicated fields in file'
             CALL print_grib_api_key('Key 1',g(k%pos))
             CALL print_grib_api_key('Key 2',g(i    ))
             CALL abort
         ENDIF
         k%pos = i
         EXIT CHECK_PID 
      ENDIF

     ENDDO CHECK_PID

    ELSE

     !WRITE(6,*)
     !WRITE(6,*)'CHECK SHORTNAME:',k%shortname
     !WRITE(6,*)'DATE/TIME',k%date,k%time,k%startstep,k%endstep,k%tri

     CHECK_SHORTNAME : DO i=1,n

       !IF ( k%shortname == g(i)%shortname ) THEN
         !WRITE(6,*)'I:',i
         !WRITE(6,*)'CHECK SHORTNAME:',g(i)%shortname
         !WRITE(6,*)'DATE/TIME',g(i)%date,g(i)%time,g(i)%startstep,&
         !g(i)%endstep,g(i)%tri
       !ENDIF

       found = (                               &
         k%level      == g(i)%level     .AND.  &
         k%shortname  == g(i)%shortname .AND.  &
         k%levtype    == g(i)%levtype   .AND.  &
         k%tri        == g(i)%tri       .AND.  &
         k%date       == g(i)%date      .AND.  &
         k%time       == g(i)%time      .AND.  &
         k%startstep  == g(i)%startstep .AND.  &
         k%endstep    == g(i)%endstep          &
        )

      IF ( k%member /= -1 ) THEN
         found = ( found .AND. &
                   k%member == g(i)%member )
      ENDIF

      IF ( found ) THEN 
         IF ( k%pos /= -1 ) THEN
            WRITE(6,*)'Found duplicated fields in file'
             CALL print_grib_api_key('Key 1',g(k%pos))
             CALL print_grib_api_key('Key 2',g(i    ))
             CALL abort
         ENDIF
         k%pos = i
         EXIT CHECK_SHORTNAME
      ENDIF

     ENDDO CHECK_SHORTNAME
    ENDIF

    RETURN

 END SUBROUTINE check_key
