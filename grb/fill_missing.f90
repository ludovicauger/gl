SUBROUTINE fill_missing(nlon,nlat,mr,     &
                        mask1,mask2,fld,  &
                        hgt,lhgt,hgt_lim, &
                        fill_all,iprint)

 USE glkind, ONLY: jpim,jprb

 IMPLICIT NONE

 ! 
 ! Method for filling data gaps 
 !
 ! mask1 = F tells you where you have your missing data
 ! mask2 = T tells which data you can use when searching
 !
 ! fill_all = T means that we will fail if not all points are filled
 ! 
 ! mask1 will be updated after the scan. If fill_all = F we might still 
 ! have points without values
 ! 
 !
 ! Search will be stopped as soon as a radius with ANY points is found
 !
 ! mr is the maximum scanning radius in gridpoints. 
 ! mr < 0 implis we search the full domain
 ! inside r < mr
 !
 ! lhgt = T implies we only use points with < hgt_lim difference
 ! hgt_lim is in gpm.
 !
 ! Ulf Andrae  SMHI  2010
 !

 ! Input 

 INTEGER(KIND=jpim), INTENT(IN   ) :: nlon,nlat,mr,iprint
 REAL(KIND=jprb),    INTENT(INOUT) :: fld(nlon,nlat)
 REAL(KIND=jprb),    INTENT(IN   ) :: hgt(nlon,nlat),hgt_lim      
 LOGICAL,            INTENT(INOUT) :: mask1(nlon,nlat)
 LOGICAL,            INTENT(IN   ) :: mask2(nlon,nlat),fill_all,lhgt

 ! Local

 INTEGER(KIND=jpim) :: i,j,k,l,ii,jj,lmr,mmr,nfill,nmiss

 REAL(KIND=jprb)    :: tf,tw,w

 LOGICAL :: found_none,maskl(nlon,nlat),counter(nlon,nlat)

 !----------------------------------------------------------------------

 ! Store the input mask locally
 maskl = mask1

 ! Set maximum search radius

 IF ( mr < 0 ) THEN
    mmr = MAX(nlon,nlat)
    IF ( iprint > 1 ) WRITE(6,*)'Set max search radius to:',mmr
 ELSE
    mmr = mr
 ENDIF

 nfill = 0
 nmiss = 0

 IF ( iprint > 1 ) THEN
   WRITE(6,*)'mask1:', COUNT(.NOT.mask1)
   WRITE(6,*)'mask2:', COUNT(mask2)
 ENDIF

 DO j=1,nlat
    DO i=1,nlon

      IF ( mask1(i,j) ) CYCLE

      !
      ! Init book keeping
      !

      lmr = 1
      tf  = 0._jprb
      tw  = 0._jprb

      found_none = .TRUE.
      
      counter = .FALSE.
      counter(i,j) = .TRUE.
      SEARCH_LOOP : DO
      
        DO jj=-lmr,lmr
          DO ii=-lmr,lmr

             k = i+ii
             l = j+jj

             ! Skip points outside domain and those already treated
             IF ( k > nlon .OR. k < 1   ) CYCLE
             IF ( l > nlat .OR. l < 1   ) CYCLE
             IF ( counter(k,l) ) CYCLE

             ! Skip other points that should be filled 
             ! and points that should not be used for filling
             IF ( .NOT. mask1(k,l)      ) CYCLE
             IF ( .NOT. mask2(k,l)      ) CYCLE

             ! If height difference it to large do not match this point
             IF ( lhgt ) THEN
                IF ( iprint > 1 ) WRITE(6,*)'HGT CHECK',hgt(k,l),hgt(i,j),hgt_lim
                IF ( ABS(hgt(k,l)-hgt(i,j)) > hgt_lim ) CYCLE
             ENDIF

             ! Add this point

             w  = 1._JPRB/SQRT(FLOAT(ii**2+jj**2))
             tf = tf + fld(k,l) * w
             tw = tw + w
             counter(k,l) = .TRUE.

             IF ( iprint > 1 ) WRITE(6,*)'Use',k,l,fld(k,l),w,lmr

             found_none = .FALSE.

          ENDDO
        ENDDO

        !
        ! Exit if any data is found or we hit the maximum radius
        !

        IF ( .NOT. found_none ) EXIT SEARCH_LOOP
        IF ( lmr == mmr       ) EXIT SEARCH_LOOP

        lmr = lmr +1 

      ENDDO SEARCH_LOOP

      IF ( found_none ) THEN
         IF ( fill_all ) THEN
            WRITE(6,*)'Error in fill_missing'
            WRITE(6,*)'No data found for point',i,j
            WRITE(6,*)'Increase search radius (mr)',mmr
            CALL abort
         ELSE
            IF ( iprint > 1 ) WRITE(6,*)'Miss data for:',i,j
         ENDIF
         nmiss = nmiss + 1
      ELSE
         fld(i,j) = tf / tw
         nfill    = nfill + 1
         IF ( iprint > 1 ) THEN
            WRITE(6,*)'Updated',i,j,fld(i,j)
            WRITE(6,*)
         ENDIF

         ! Update the mask
         maskl(i,j) = .TRUE.
      ENDIF

    ENDDO
 ENDDO

 ! Update the input mask
 mask1 = maskl

 IF ( nfill > 0 .AND. iprint > 0 ) WRITE(6,*)'Filled',nfill,'points'
 IF ( nmiss > 0 )                  WRITE(6,*)'Missing',nmiss,'points'

 RETURN

END SUBROUTINE fill_missing
