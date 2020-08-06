SUBROUTINE shpcom(nhor,nlev,          &
                  sfis,fis,ts,ps,     &
                  fif,pf,shp)

 !
 ! Correct pressure to station height.
 !
 ! sfis  : station height in meters
 !  fis  : model height   in gpm
 !   ts  : Surface temperature
 !   ps  : Surface pressure
 ! pf/ph : Pressure at full/half levels
 !    t  : Model level temperature
 !    q  : Model level specific humidity
 !  shp  : pressure at station height
 !

 USE glkind,           ONLY : jpim,jprb
 USE konstants,        ONLY : gravit,rair,tlapse

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN) :: nhor,nlev

 REAL(KIND=jprb), INTENT(IN) :: sfis(nhor),        &
                                 fis(nhor),        &
                                  ts(nhor),        &
                                  ps(nhor),        &
                                 pf(nhor,nlev+1),  &
                                 fif(nhor,nlev+1)

 ! Output

 REAL(KIND=jprb), INTENT(OUT) :: shp(nhor)

 ! Local

 INTEGER(KIND=jpim) :: i,zindex

 REAL(KIND=jprb) :: alfa,fi,arg,tzero,tstar,zweights,pff(nlev+1)

 !----------------------------------------------------------------------------

 DO i=1,nhor

     fi = ABS(fis(i) - sfis(i)*gravit)

     IF ( sfis(i)*gravit <= fis(i) ) THEN

       ! SURFACE TEMPERATURE AND TEMP.REDUCTION FACTOR
       tstar = ts(i)
       IF( tstar < 255.0_jprb ) THEN

         tstar = 0.5_jprb*( tstar + 255.0_jprb )
         alfa = tlapse*rair/gravit

       ELSE
         ! TRIAL EXTRA-POLATION OF SEA-LEVEL TEMPERATURE
 
         tzero = tstar + tlapse*fis(i)/gravit
 
         IF( tzero > 290.5_jprb ) THEN
 
           ! PREVENT TOO LOW PRESSURES UNDER HOT TERRAIN
 
           IF( tstar <= 290.5_jprb ) THEN
              alfa = rair*(290.5_jprb-tstar)/fi
           ELSE
              alfa  = 0.0_jprb
              tstar = 0.5_jprb*(290.5_jprb+tstar)
           ENDIF
 
         ELSE
 
           ! NORMAL TEMP.REDUCTION FACTOR
 
            alfa = tlapse*rair/gravit
 
         ENDIF
 
      ENDIF
 
      ! COMPUTE SEA-LEVEL PRESSURE
 
      arg = fi/rair/tstar
      shp(i) = ps(i)*EXP( arg*( 1._jprb - 0.5_jprb*alfa*arg +                &
                                1._jprb/3._jprb*(alfa*arg)**2 ) )
 
     ELSE

          CALL get_zweights(1,1,nlev+1,        &
                            fif(i,:),fi,1,     &
                            zweights,zindex,1,.TRUE.)

          pff(1:nlev) = pf(i,1:nlev)
          pff(nlev+1) = ps(i)

          CALL zint(1,1,nlev+1,        &
                    zweights,zindex,1, &
                    pff,shp(i))
     ENDIF

 ENDDO

END SUBROUTINE shpcom
