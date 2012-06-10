 SUBROUTINE cross_check_readkey(nreadkey,readkey)
  
  !
  ! Cross check FA/LFI<->GRIB conversions, abort if 
  ! two or more FA fields in the same file points to
  ! the same GRIB parameter space
  !
  ! Ulf Andrae, SMHI, 2009
  !

  USE glkind, ONLY: jpim,jprb
  USE griblist

  IMPLICIT NONE

  INTEGER(KIND=jpim),       INTENT(IN) :: nreadkey
  TYPE(gribkey), INTENT(IN) :: readkey(nreadkey)
 
  INTEGER(KIND=jpim) :: i,j,nfound
  LOGICAL, ALLOCATABLE :: lreadk(:)

  !-----------------------------------------

  ! Allocate and init
  ALLOCATE(lreadk(nreadkey))
  lreadk = .FALSE.

  !
  ! Check duplicated GRIB definitions
  !

  I_LOOP : DO i=1,nreadkey

     ! Skip already checked fields
     IF ( lreadk(i)           ) CYCLE
     ! Skip fields with no GRIB parameter 
     IF ( readkey(i)%ppp == 0 ) CYCLE

     nfound = 0
     J_LOOP : DO j=nreadkey,1,-1

        IF ( lreadk(j) ) CYCLE

        IF (                                    &
        readkey(i)%GGG == readkey(j)%GGG .AND.  &
        readkey(i)%TTT == readkey(j)%TTT .AND.  &
        readkey(i)%PPP == readkey(j)%PPP .AND.  &
        readkey(i)%LLL == readkey(j)%LLL .AND.  &
        readkey(i)%TRI == readkey(j)%TRI .AND.  &
        readkey(i)%YY  == readkey(j)%YY  .AND.  &
        readkey(i)%MM  == readkey(j)%MM  .AND.  &
        readkey(i)%DD  == readkey(j)%DD  .AND.  &
        readkey(i)%HH  == readkey(j)%HH  .AND.  &
        readkey(i)%MN  == readkey(j)%MN  .AND.  &
        readkey(i)%FF  == readkey(j)%FF  .AND.  &
        readkey(i)%F0  == readkey(j)%F0 ) THEN 

            IF ( i == j .AND. nfound == 0 ) THEN

            ELSE

               nfound = nfound + 1

               lreadk(j) = .TRUE.

               CALL print_gribkey(readkey(j)%name,readkey(j))
            
               IF ( i == j ) THEN
                  WRITE(6,*)
                  EXIT J_LOOP
               ENDIF

            ENDIF

        ENDIF

     ENDDO J_LOOP

  ENDDO I_LOOP


  ! Abort if we have any duplicates
  IF ( ANY(lreadk) ) THEN 
     WRITE(6,*)
     WRITE(6,*)'Different FA fields points to the same GRIB space'
     WRITE(6,*)'Please correct in inc/trans_tab.h or:              '
     WRITE(6,*)' exclude field by setting exclkey%name = "FA_FIELD_NAME" in namelist '
     WRITE(6,*)' ignore this test by rerunning with -igd ( dirty )'
     WRITE(6,*)
     CALL abort
  ENDIF

  ! Clear memory
  DEALLOCATE(lreadk)

  RETURN

 END SUBROUTINE cross_check_readkey
