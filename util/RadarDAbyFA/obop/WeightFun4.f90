      SUBROUTINE WeightFun4(i,j) 
!
      use mod_kons

      use mod_domain, only : nlevmod
      use mod_radar, only : radarelev,radarsensib,radaratte,radarbeamw,radarlat,radarlon,radaralt,ALTBEAMSCAN 
      use mod_flds, only :  PORO,LATGP,LONGP,HEIGHT_HL
      use mod_radarobop, only :  GAUSSW4
      use mod_nml, only : nscans 

      implicit none
    !
    !!
    !
      integer(kind=jpim), intent(in) :: i,j
    !
    !!
    !
      integer(kind=jpim) :: k,l
      real(kind=jprb) :: zlat, zlon, zlato, zlono, cosalpha, zdist, alpha, elev, delev, beamelev
    !
    !!
    !
      real(kind=jprb) :: ZTHETA(nlevmod),ZELEV,ZDISTANCE,ZDTHETA
      REAL(kind=jprb),PARAMETER :: ZCOEF=1.
      integer :: IMIN, IMAX, JLEV, JI

      REAL(kind=jprb) :: GAUSSW4NOR,AUX1,AUX2
    !
    !!
    !

      zlat=LATGP(i,j)
      zlon=LONGP(i,j)

      zlato=radarlat
      zlono=radarlon

      cosalpha=cos(zlato*ZD2R)*cos(zlat*ZD2R)*cos((zlono-zlon)*ZD2R) + &
               sin(zlato*ZD2R)*sin(zlat*ZD2R)

      alpha=acos(cosalpha)

      ZDTHETA=radarbeamw
!
!!
!

      DO l=1,nscans

      GAUSSW4(:,l)=missing

      if ( radarelev(l) == missing .or. ALTBEAMSCAN(i,j,l) == missing ) then
      write(*,*) 'GAUSSW4 missing ALTBEAMSCAN(i,j,l) ',ALTBEAMSCAN(i,j,l),' i,j,l ',i,j,l
      stop
      endif

      ZELEV=radarelev(l)

      ZDISTANCE=(sin(alpha)/cos(ZELEV*ZD2R)) * ( RA + ALTBEAMSCAN(i,j,l) )

      IF (  ZDISTANCE/1000. < 0.8 ) then
!      write(*,*) 'GAUSSW4 missing ZDISTANCE/1000. ',ZDISTANCE/1000.,' i,j,l ',i,j,l
      cycle
      endif

         IMIN=1
         IMAX=1

         DO JLEV=1, nlevmod

! do not change the beam due to model orography
!
!         if ( HEIGHT_HL(JLEV) < PORO(i,j)/RG ) cycle

         AUX2=((REFF + HEIGHT_HL(JLEV))**2 - (REFF+radaralt)**2 -ZDISTANCE**2)/2._JPRB/ZDISTANCE/(REFF+radaralt)

         IF ( ABS(AUX2) >= 1.0_JPRB ) cycle
         ZTHETA(JLEV)= zr2d*ASIN(AUX2) - ZELEV
                
         IF( ZTHETA(JLEV) >=     .5_JPRB*ZCOEF*ZDTHETA ) IMIN=JLEV
         IF( ZTHETA(JLEV) >= (-0.5_JPRB)*ZCOEF*ZDTHETA ) IMAX=JLEV

         ENDDO

         IF ( IMIN >= IMAX ) then
!         write(*,*) 'GAUSSW4 missing  IMIN >= IMAX  i,j,l ',i,j,l
         cycle
         endif

            DO JI=IMIN,IMAX-1
            GAUSSW4(JI,l)= 0.5_JPRB*( HEIGHT_HL(JI+1)- HEIGHT_HL(JI) ) &
                       & * ( EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI+1)/ZDTHETA)**2) &
                       &   + EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI)  /ZDTHETA)**2) )

            GAUSSW4(JI,l)= -1*GAUSSW4(JI,l)
            ENDDO
         
      GAUSSW4NOR=maxval(GAUSSW4(IMIN:IMAX-1,l))

      if ( GAUSSW4NOR < epsilon(missing) ) then
      write(*,*) 'WeightFun4  GAUSSW4NOR < epsilon(missing): GAUSSW4NOR=',GAUSSW4NOR
      stop
      endif

      GAUSSW4(IMIN:IMAX-1,l)=GAUSSW4(IMIN:IMAX-1,l)/GAUSSW4NOR

!         do jlev=1,nlevmod
!         write(*,*) 'jlev ',jlev,' scan ',l,' GAUSSW4 ',GAUSSW4(jlev,l)
!         enddo

      ENDDO ! on elevations 

      END SUBROUTINE WeightFun4
