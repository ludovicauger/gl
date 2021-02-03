 SUBROUTINE cross_check_readkey(nreadkey,readkey)
  
  !
  ! Cross check FA/LFI<->GRIB conversions, abort if 
  ! two or more FA fields in the same file points to
  ! the same GRIB parameter space
  !
  ! Ulf Andrae, SMHI, 2009
  !

  USE glkind,           ONLY : jpim
  USE typez,            ONLY : grib_api_key
  USE grib_api_list,    ONLY : print_grib_api_key

  IMPLICIT NONE

  INTEGER(KIND=jpim),       INTENT(IN) :: nreadkey
  TYPE(grib_api_key), INTENT(IN) :: readkey(nreadkey)
 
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
     IF ( readkey(i)%shortname == '#' ) THEN
       !WRITE(6,*)'SKIP',readkey(i)%shortname
       CYCLE
     ENDIF

     nfound = 0
     J_LOOP : DO j=nreadkey,1,-1

        IF ( lreadk(j) ) CYCLE

        IF (                                    &
        readkey(i)%t2v        == readkey(j)%t2v       .AND.  &
        readkey(i)%levtype    == readkey(j)%levtype   .AND.  &
        readkey(i)%shortname  == readkey(j)%shortname .AND.  &
        readkey(i)%pid        == readkey(j)%pid       .AND.  &
        readkey(i)%level      == readkey(j)%level     .AND.  &
        readkey(i)%date       == readkey(j)%date      .AND.  &
        readkey(i)%time       == readkey(j)%time      .AND.  &
        readkey(i)%member     == readkey(j)%member    .AND.  &
        readkey(i)%tri        == readkey(j)%tri       .AND.  &
        readkey(i)%pdtn       == readkey(j)%pdtn      .AND.  &
        readkey(i)%endstep    == readkey(j)%endstep   .AND.  &
        readkey(i)%startstep  == readkey(j)%startstep ) THEN 

            IF ( i == j .AND. nfound == 0 ) THEN

            ELSE

               nfound = nfound + 1

               lreadk(j) = .TRUE.

               CALL print_grib_api_key(readkey(j)%faname,readkey(j))
            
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
     WRITE(6,*)' exclude field by setting exclkey%faname = "FA_FIELD_NAME" in namelist '
     WRITE(6,*)' ignore this test by rerunning with -igd ( dirty )'
     WRITE(6,*)
     CALL abort
  ENDIF

  ! Clear memory
  DEALLOCATE(lreadk)

  RETURN

 END SUBROUTINE cross_check_readkey
