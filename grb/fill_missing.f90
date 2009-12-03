SUBROUTINE fill_missing(nlon,nlat,mr,     &
                        mask1,mask2,fld,  &
                        fill_all)

 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE

 ! 
 ! Method for filling data gaps 
 !
 ! mr tells you the maximum radius to search for valid data points
 ! Search will be stopped as soon as a radius with ANY points is found
 !
 ! Mask 1 tells you where you have your missing data
 ! Mask 2 tells which data you can use when searching
 !
 ! Ulf Andrae  SMHI  2008
 !

 ! Input 

 INTEGER(KIND=jpim), INTENT(IN ) :: nlon,nlat,mr
 LOGICAL, INTENT(IN ) :: mask1(nlon,nlat),mask2(nlon,nlat)
 REAL(KIND=jprb),    INTENT(OUT) :: fld(nlon,nlat)
 LOGICAL, INTENT(IN ) :: fill_all
 LOGICAL, INTENT(IN ) :: fill_all

 ! Local

 INTEGER(KIND=jpim) :: i,j,k,l,ii,jj,lmr

 REAL(KIND=jprb)    :: tf,tw,w

 LOGICAL :: found_none

 !----------------------------------------------------------------------

 DO j=1,nlat
    DO i=1,nlon

      IF ( mask1(i,j) ) CYCLE

      !
      ! Init book keeping
      !

      lmr = 1
      tf  = 0.
      tw  = 0.

      found_none = .TRUE.
      
      SEARCH_LOOP : DO
      
        DO jj=-lmr,lmr,lmr
          DO ii=-lmr,lmr,lmr

           k = i+ii
           l = j+jj

           !
           ! Skip this point, points outside or other points that should be filled
           !

           IF ( ii == 0 .AND. jj == 0     ) CYCLE
           IF ( k > nlon .OR. k < 1 ) CYCLE
           IF ( l > nlat .OR. l < 1 ) CYCLE
           IF ( .NOT. mask1(k,l)    ) CYCLE

           IF (mask2(k,l)) THEN

              ! Add this point

              w  = SQRT(FLOAT(ii**2+jj**2))
              tf = tf + fld(k,l) * w
              tw = tw + w

              found_none = .FALSE.

           ENDIF

          ENDDO
        ENDDO

        !
        ! Exit if any data is found or we hit the maximum radius
        !

        IF ( .NOT. found_none ) EXIT SEARCH_LOOP
        IF ( lmr == mr        ) EXIT SEARCH_LOOP

        lmr = lmr +1 

      ENDDO SEARCH_LOOP

      IF ( found_none ) THEN
         IF ( fill_all ) THEN
            WRITE(6,*)'Error in fill_missing'
            WRITE(6,*)'No data found for point',i,j
            WRITE(6,*)'Increase search radius (mr)',mr
            CALL abort
         ENDIF
      ELSE
         fld(i,j) = tf / tw
      ENDIF

    ENDDO
 ENDDO

 RETURN

END SUBROUTINE
