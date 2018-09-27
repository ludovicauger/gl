 SUBROUTINE cross_check_trans_tab
  
  !
  ! Cross check FA/LFI<->GRIB conversions
  !
  ! 1. Check duplicated GRIB definitions
  !
  ! 2. Check duplicated FA/LFI definitions
  !    Allow different versions of table 2
  !
  ! Ulf Andrae, SMHI, 2007
  !

  USE glkind,           ONLY : jpim
  USE fa_and_grib,      ONLY : numtrans,trans_tab,set_trans_tab, init_trans

  IMPLICIT NONE
 
  INTEGER(KIND=jpim) :: i,j,nfound
  LOGICAL, ALLOCATABLE :: itrans(:)

  !-----------------------------------------

  WRITE(6,*)'Cross me'

  ! Set up all definitions
  IF (set_trans_tab) CALL init_trans

  ALLOCATE(itrans(numtrans))
  itrans = .FALSE.

  !
  ! First check GRIB 
  !


  WRITE(6,*)'Check duplicated GRIB definitions'
  WRITE(6,*)

  I_LOOP : DO i=1,numtrans

     IF ( itrans(i) ) CYCLE

     nfound = 0
     J_LOOP : DO j=numtrans,1,-1

        IF ( itrans(j) ) CYCLE

        IF (trans_tab(i)%t2v == trans_tab(j)%t2v .AND. &
            trans_tab(i)%pid == trans_tab(j)%pid .AND. &
            trans_tab(i)%tri == trans_tab(j)%tri .AND. &
            trans_tab(i)%level == trans_tab(j)%level .AND. &
            trans_tab(i)%levtype == trans_tab(j)%levtype) THEN

            IF ( i == j .AND. nfound == 0 ) THEN

            ELSE
                    
               nfound = nfound + 1
            
               WRITE(6,'(I4,2(1X,A),1X,3(1X,I3.3),1X,A,I3.3,1X,A)')&
               j,'is',  &
               trans_tab(j)%full_name,                    &
               trans_tab(j)%t2v,                          &
               trans_tab(j)%pid,                          &
               trans_tab(j)%level,                          &
               trans_tab(j)%levtype,                          &
               trans_tab(j)%tri,                          &
               TRIM(trans_tab(j)%txt)
   
               itrans(j) = .TRUE.
               IF ( i == j ) THEN
                  WRITE(6,*)
                  EXIT J_LOOP
               ENDIF

            ENDIF

        ENDIF

     ENDDO J_LOOP

  ENDDO I_LOOP

  !
  ! Second check FA/LFI
  !

  itrans = .FALSE.

  WRITE(6,*)'Check duplicated FA/LFI definitions'
  WRITE(6,*)

  FA_I_LOOP : DO i=1,numtrans

     IF ( itrans(i) ) CYCLE

     nfound = 0
     FA_J_LOOP : DO j=numtrans,1,-1

        IF ( itrans(j) ) CYCLE

        IF (TRIM(trans_tab(i)%full_name) == TRIM(trans_tab(j)%full_name) .AND.   &
            TRIM(trans_tab(i)%full_name) /= '#'                          .AND.   &
            trans_tab(i)%t2v == trans_tab(j)%t2v) THEN

            IF ( i == j .AND. nfound == 0 ) THEN

            ELSE
                    
               nfound = nfound + 1
            
               WRITE(6,'(I4,2(1X,A),1X,3(1X,I3.3),1X,A,I3.3,1X,A)') &
               j,'is',  &
               trans_tab(j)%full_name,                    &
               trans_tab(j)%t2v,                          &
               trans_tab(j)%pid,                          &
               trans_tab(j)%level,                          &
               trans_tab(j)%levtype,                          &
               trans_tab(j)%tri,                          &
               TRIM(trans_tab(j)%txt)
   
               itrans(j) = .TRUE.
               IF ( i == j ) THEN
                  WRITE(6,*)
                  EXIT FA_J_LOOP
               ENDIF

            ENDIF

        ENDIF

     ENDDO FA_J_LOOP

  ENDDO FA_I_LOOP


  ! Clear memory

  DEALLOCATE(itrans)

  RETURN

 END SUBROUTINE cross_check_trans_tab
