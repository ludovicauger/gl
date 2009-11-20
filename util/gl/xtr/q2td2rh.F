      subroutine q2td2rh(press,ps,t,q,rh,td,td2m,t2m,q2m,rh2m,
     x   afull,bfull,nlon,nlat,nlev,found_any_plev)
c
c     derive dew point temperature from ps and q using HIRLAM
c     formulae and hence forth relative humidity and Q from td, t  
c    
c     Xiaohua Yang, 2008
c
      use glkind, only: jpim,jprb
      implicit none

      integer(kind=jpim) i,j,nlon,nlat,nlev
      logical found_any_plev
      real(kind=jprb)    ps(nlon*nlat),
     x        t2m(nlon*nlat),
     x        td2m(nlon*nlat),
     x        q2m(nlon*nlat),
     x        rh2m(nlon*nlat),
     x        press(nlev),
     x        t(nlon*nlat,nlev),
     x        td(nlon*nlat,nlev),
     x        q(nlon*nlat,nlev),
     x        rh(nlon*nlat,nlev)
c
      real(kind=jprb) tdpre,afull(nlev),bfull(nlev)
c
c-------------------------------------------------------------------------------
c
c     Look-up tables for water vapour satuartion pressure
c
      real(kind=jprb) xndegr
      integer(kind=jpim) nstart,nstop
c
      parameter (xndegr=100.,nstart=1316,nstop=37316)
c
      real(kind=jprb) estab,estab_water,destab
c
      common/comtab/estab(nstart:nstop),destab(nstart:nstop),
     x              estab_water(nstart:nstop)
c
      real(kind=jprb) esat,desdt,tt,esat_water
c
      esat(tt)=estab(nint(xndegr*tt))
      esat_water(tt)=estab_water(nint(xndegr*tt))
      desdt(tt)=destab(nint(xndegr*tt))

C----------------------------------------------------------------------
C
C*  SATURATION WATER VAPOUR LOOK-UP-TABLE
C
C   FUNCTION TO COMPUTE DEW POINT TEMPERATURE (BOLTON'S FORMULA)
C
C  !! WARNING: EVERYTHING IN MKS UNITS !!
C
      real(kind=jprb) t2es, q2e,targ, ptarg, qtarg, earg, es2t
      T2ES(TARG)=100.*(6.112*EXP(17.67*(TARG-273.16)/
     X                ((TARG-273.16)+243.5)))
 
      Q2E(PTARG,QTARG)=PTARG*QTARG/(0.622+QTARG*(1.-0.622))
 
      ES2T(EARG)=273.16+243.5*LOG((MAX(EARG,1.E-10_JPRB)/100.)/6.112)
     X           /(17.67-LOG((MAX(EARG,1.E-10_JPRB)/100.)/6.112))
 
c
c-------------------------------------------------------------------------------
c
c     Initialization of saturation pressure tables
c
      call tabdef

C convert pressure level rh to q 
      IF ( found_any_plev ) THEN
         write(6,*) 'derive Q from RH'
         DO i=1,nlon*nlat
         DO j=1,nlev
            q(i,j) = 0.622*rh(i,j)*esat(t(i,j))/
     $           (press(j)*100. - 0.378*rh(i,j)*esat(t(i,j)))
         end do
         end do
         DO i=1,nlon*nlat
            q2m(i) = 0.622*rh2m(i)*esat(t2m(i))/
     $           (ps(i) -0.378*rh2m(i)*esat(t2m(i)))
         enddo
      else
         if ( q2m(1)< 0..and. t2m(1)> 0..and. rh2m(1)> -1. ) then
            DO i=1,nlon*nlat
               q2m(i) = 0.622*rh2m(i)*esat(t2m(i))/  
     $              (ps(i) -  0.378*rh2m(i)*esat(t2m(i)))
            enddo
         end if
      endif
c
C  COMPUTATION OF DEW POINT TEMPERATURE with reference HIRLAM scheme
C
C  DEFAULT VALUE T - 100
C
      DO i=1,nlon*nlat
      DO j=1,nlev
         IF ( found_any_plev ) THEN
            TDPRE=press(j)*100.
         else
            TDPRE=afull(j)+bfull(j)*ps(i)
         endif
         IF(q(i,j).GT.1.e-16) THEN
           TD(i,j)=ES2T(Q2E(TDPRE,q(i,j)))
           IF(td(i,j).LT.0.) THEN
              td(i,j)=t(i,j)-100.
           ENDIF
         ELSE
           td(i,j)=t(i,j)-100.
         ENDIF
      ENDDO
      ENDDO

      DO i=1,nlon*nlat
      IF(td2m(i).lt.0.)then
         if(q2m(i).GT.0.) THEN
            TD2m(i)=ES2T(Q2E(ps(i),q2m(i)))
            IF(td2m(i).LT.0.) THEN
               td2m(i)=t2m(i)-100.
            ENDIF
         ELSE
            td2m(i)=t2m(i)-100.
         ENDIF
      endif
      ENDDO
c
c Calculate relative and specific humidities using water-only 
c    saturation table
c
      DO i=1,nlon*nlat
      DO j=1,nlev
         IF ( found_any_plev ) THEN
            TDPRE=press(j)*100.
         else
            TDPRE=afull(j)+bfull(j)*ps(i)
         endif
         if( t(i,j).gt.0..and.td(i,j).gt.0.) then
            rh(i,j) = esat_water(td(i,j))/
     x                        esat_water(t(i,j))
ccc            q(i,j) = 0.622 * esat_water(td(i,j))/TDPRE
            q(i,j) = 0.622 * esat_water(td(i,j))/
     $           (TDPRE - 0.378*esat_water(td(i,j)))


         end if
      end do
      end do

      DO i=1,nlon*nlat
         if(t2m(i).gt.0..and.td2m(i).gt.0.) then
            rh2m(i) = esat_water(td2m(i))/
     x                      esat_water(t2m(i))
cccc            q2m(i) = 0.622 * esat_water(td2m(i))/ps(i)
            q2m(i) = 0.622 * esat_water(td2m(i))/
     $           (ps(i) - 0.378*esat_water(td2m(i)))

         else
            write(6,*)'t2m(i)=',t2m(i),' td2m(i)=',td2m(i)
            write(6,*)'q2m(i)=',q2m(i),' rh2m(i)=',rh2m(i)
         end if
      end do

      end
