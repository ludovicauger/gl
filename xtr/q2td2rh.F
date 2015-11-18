      subroutine q2td2rh(press,ps,t,q,rh,td,td2m,t2m,q2m,rh2m,          &
     &   afull,bfull,nlon,nlat,nlev,found_any_plev)
!
!     derive dew point temperature from ps and q using HIRLAM
!     formulae and hence forth relative humidity and Q from td, t
!
!     Xiaohua Yang, 2008
!
      use glkind, only: jpim,jprb
      implicit none

      integer(kind=jpim) i,j,nlon,nlat,nlev
      logical found_any_plev
      real(kind=jprb)    ps(nlon*nlat),                                 &
     &        t2m(nlon*nlat),                                           &
     &        td2m(nlon*nlat),                                          &
     &        q2m(nlon*nlat),                                           &
     &        rh2m(nlon*nlat),                                          &
     &        press(nlev),                                              &
     &        t(nlon*nlat,nlev),                                        &
     &        td(nlon*nlat,nlev),                                       &
     &        q(nlon*nlat,nlev),                                        &
     &        rh(nlon*nlat,nlev)
!
      real(kind=jprb) tdpre,afull(nlev),bfull(nlev)
!
!-------------------------------------------------------------------------------
!
!     Look-up tables for water vapour satuartion pressure
!
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
!
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
!
      real(kind=jprb) estab,estab_water,destab
!
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),           &
     &              estab_water(nstart:nstop)
!
      real(kind=jprb) esat,desdt,tt,esat_water
!
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))

!----------------------------------------------------------------------
!
!*  SATURATION WATER VAPOUR LOOK-UP-TABLE
!
!   FUNCTION TO COMPUTE DEW POINT TEMPERATURE (BOLTON'S FORMULA)
!
!  !! WARNING: EVERYTHING IN MKS UNITS !!
!
      real(kind=jprb) t2es, q2e,targ, ptarg, qtarg, earg, es2t
      T2ES(TARG)=100._jprb*(6.112_jprb*                                 &
     &                EXP(17.67_jprb*(TARG-273.16_jprb)/                &
     &                ((TARG-273.16_jprb)+243.5_jprb)))

      Q2E(PTARG,QTARG)=PTARG*QTARG/(0.622_jprb+                         &
     &                       QTARG*(1._jprb-0.622_jprb))

      ES2T(EARG)=273.16_jprb+243.5_jprb*                                &
     &   LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb)              &
     &   /(17.67_jprb-LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb))

!
!-------------------------------------------------------------------------------
!
!     Initialization of saturation pressure tables
!
      call tabdef

! convert pressure level rh to q
      IF ( found_any_plev ) THEN
         do j=1,nlev
          do i=1,nlon*nlat
            q(i,j) = 0.622_jprb*rh(i,j)*esat(t(i,j))/                   &
     &           (press(j)*100._jprb - 0.378_jprb*rh(i,j)*esat(t(i,j)))
          end do
         end do
         DO i=1,nlon*nlat
            q2m(i) = 0.622_jprb*rh2m(i)*esat(t2m(i))/                   &
     &           (ps(i) -0.378_jprb*rh2m(i)*esat(t2m(i)))
         enddo
      else
         if ( q2m(1)<  0._jprb .and.                                    &
     &        t2m(1)>  0._jprb .and.                                    &
     &       rh2m(1)> -1._jprb ) then
            do i=1,nlon*nlat
               q2m(i) = 0.622_jprb*rh2m(i)*esat(t2m(i))/                &
     &              (ps(i) -  0.378_jprb*rh2m(i)*esat(t2m(i)))
            enddo
         end if
      endif
!
!  COMPUTATION OF DEW POINT TEMPERATURE with reference HIRLAM scheme
!
!  DEFAULT VALUE T - 100
!
      DO j=1,nlev
       DO i=1,nlon*nlat
         IF ( found_any_plev ) THEN
            TDPRE=press(j)*100._jprb
         else
            TDPRE=afull(j)+bfull(j)*ps(i)
         endif
         IF(q(i,j) .GT. 1.e-16_jprb) THEN
           TD(i,j)=ES2T(Q2E(TDPRE,q(i,j)))
           IF(td(i,j) .LT. 0._jprb) THEN
              td(i,j)=max(-99._jprb,t(i,j)-100._jprb)
           ENDIF
         ELSE
           td(i,j)=max(-99._jprb,t(i,j)-100._jprb)
         ENDIF
       ENDDO
      ENDDO

      DO i=1,nlon*nlat
       IF(td2m(i) .LT. 0._jprb)then
         IF(q2m(i) .GT. 0._jprb) THEN
            TD2m(i)=ES2T(Q2E(ps(i),q2m(i)))
            IF(td2m(i) .LT. 0._jprb) THEN
               td2m(i)=max(-99._jprb,t2m(i)-100._jprb)
            ENDIF
         ELSE
            td2m(i)=max(-99._jprb,t2m(i)-100._jprb)
         ENDIF
       ENDIF
      ENDDO
!
! Calculate relative and specific humidities using water-only
!    saturation table
!
      do j=1,nlev
       do i=1,nlon*nlat
         if ( found_any_plev ) then
            TDPRE=press(j)*100._jprb
         else
            TDPRE=afull(j)+bfull(j)*ps(i)
         endif
         if( t(i,j) .gt. 0._jprb.and.td(i,j) .gt. 0._jprb) then
            rh(i,j) = min(100._jprb,esat_water(td(i,j))/                &
     &                        esat_water(t(i,j)))
!cc            q(i,j) = 0.622 * esat_water(td(i,j))/TDPRE
            q(i,j) = 0.622_jprb * esat_water(td(i,j))/                  &
     &           (TDPRE - 0.378_jprb*esat_water(td(i,j)))


         end if
       end do
      end do

      DO i=1,nlon*nlat
         if(t2m(i) .gt. 0._jprb.and.td2m(i) .gt. 0._jprb) then
            rh2m(i) = min(100._jprb,esat_water(td2m(i))/                &
     &                      esat_water(t2m(i)))
!ccc            q2m(i) = 0.622 * esat_water(td2m(i))/ps(i)
            q2m(i) = 0.622_jprb * esat_water(td2m(i))/                  &
     &           (ps(i) - 0.378_jprb*esat_water(td2m(i)))

         else
            write(6,*)'t2m(i)=',t2m(i),' td2m(i)=',td2m(i)
            write(6,*)'q2m(i)=',q2m(i),' rh2m(i)=',rh2m(i)
         end if
      end do

      end
