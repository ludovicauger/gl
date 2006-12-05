 SUBROUTINE cross_check_trans_tab

  USE fa_and_grib

  IMPLICIT NONE
 
  INTEGER :: i,j,nfound
  LOGICAL, ALLOCATABLE :: itrans(:)

  !-----------------------------------------

  IF (set_trans_tab) CALL init_trans

  ALLOCATE(itrans(numtrans))
  itrans = .FALSE.

  I_LOOP : DO i=1,numtrans

     IF ( itrans(i) ) CYCLE

     nfound = 0
     J_LOOP : DO j=numtrans,1,-1

        IF ( itrans(j) ) CYCLE

        IF (trans_tab(i)%tab == trans_tab(j)%tab .AND. &
            trans_tab(i)%par == trans_tab(j)%par .AND. &
            trans_tab(i)%lev == trans_tab(j)%lev .AND. &
            trans_tab(i)%typ == trans_tab(j)%typ) THEN

            IF ( i == j .AND. nfound == 0 ) THEN

            ELSE
                    
               nfound = nfound + 1
            
               WRITE(6,'(I4,2(X,A),X,4(X,I3.3),X,A)')j,'is',  &
               trans_tab(j)%full_name,                    &
               trans_tab(j)%tab,                          &
               trans_tab(j)%par,                          &
               trans_tab(j)%lev,                          &
               trans_tab(j)%typ,                          &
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

  DEALLOCATE(itrans)

  RETURN

 END SUBROUTINE cross_check_trans_tab
