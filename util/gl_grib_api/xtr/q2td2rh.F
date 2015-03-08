      subroutine q2td2rh(press,ps,t,q,rh,td,td2m,t2m,q2m,rh2m,
     x   afull,bfull,nlon,nlat,nlev,toplev,found_any_plev)
c
c     derive dew point temperature from ps and q using HIRLAM
c     formulae and hence forth relative humidity and Q from td, t  
c    
c     Xiaohua Yang, 2008
c
      use glkind, only: jpim,jprb
      implicit none

      integer(kind=jpim) i,j,nlon,nlat,nlev,toplev
      logical found_any_plev
      real(kind=jprb)    ps(nlon*nlat),
     x        t2m(nlon*nlat),
     x        td2m(nlon*nlat),
     x        q2m(nlon*nlat),
     x        rh2m(nlon*nlat),
     x        press(nlev),
     x        t(nlon*nlat,toplev:nlev),
     x        td(nlon*nlat,toplev:nlev),
     x        q(nlon*nlat,toplev:nlev),
     x        rh(nlon*nlat,toplev:nlev)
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
      parameter (xndegr=100._jprb,nstart=1316,nstop=37316)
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
      T2ES(TARG)=100._jprb*(6.112_jprb*
     X                EXP(17.67_jprb*(TARG-273.16_jprb)/
     X                ((TARG-273.16_jprb)+243.5_jprb)))
 
      Q2E(PTARG,QTARG)=PTARG*QTARG/(0.622_jprb+
     X                       QTARG*(1._jprb-0.622_jprb))
 
      ES2T(EARG)=273.16_jprb+243.5_jprb*
     X   LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb)
     X   /(17.67_jprb-LOG((MAX(EARG,1.E-10_jprb)/100._jprb)/6.112_jprb))
 
c
c-------------------------------------------------------------------------------
c
c     Initialization of saturation pressure tables
c
      call tabdef

C convert pressure level rh to q 
      IF ( found_any_plev ) THEN
         write(6,*) 'derive Q from RH'
!$OMP PARALLEL DO PRIVATE(i,j)
         DO j=toplev,nlev
           DO i=1,nlon*nlat
            q(i,j) = 0.622_jprb*rh(i,j)*esat(t(i,j))/
     $           (press(j)*100._jprb - 0.378_jprb*rh(i,j)*esat(t(i,j)))
           end do
         end do
!$OMP END PARALLEL DO

!$OMP PARALLEL DO PRIVATE(i)
         DO i=1,nlon*nlat
            q2m(i) = 0.622_jprb*rh2m(i)*esat(t2m(i))/
     $           (ps(i) -0.378_jprb*rh2m(i)*esat(t2m(i)))
         enddo
!$OMP END PARALLEL DO
      else
         if ( q2m(1)<  0._jprb .and.
     $        t2m(1)>  0._jprb .and.
     $       rh2m(1)> -1._jprb ) then
!$OMP PARALLEL DO PRIVATE(i)
            DO i=1,nlon*nlat
               q2m(i) = 0.622_jprb*rh2m(i)*esat(t2m(i))/  
     $              (ps(i) -  0.378_jprb*rh2m(i)*esat(t2m(i)))
            enddo
!$OMP END PARALLEL DO
         end if
      endif
c
C  COMPUTATION OF DEW POINT TEMPERATURE with reference HIRLAM scheme
C
C  DEFAULT VALUE T - 100
C
!$OMP PARALLEL DO PRIVATE(i,j,tdpre)
      DO j=toplev,nlev
      DO i=1,nlon*nlat

         IF ( found_any_plev ) THEN
            TDPRE=press(j)*100._jprb
         else
            TDPRE=afull(j)+bfull(j)*ps(i)
         endif
         IF(q(i,j) .GT. 1.e-16_jprb) THEN
           TD(i,j)=ES2T(Q2E(TDPRE,q(i,j)))
           IF(td(i,j) .LT. 0._jprb) THEN
              td(i,j)=t(i,j)-100._jprb
           ENDIF
         ELSE
           td(i,j)=t(i,j)-100._jprb
         ENDIF
      ENDDO
      ENDDO
!$OMP END PARALLEL DO


!$OMP PARALLEL DO PRIVATE(i)
      DO i=1,nlon*nlat
      IF(td2m(i) .lt. 0._jprb)then
         if(q2m(i) .GT. 0._jprb) THEN
            TD2m(i)=ES2T(Q2E(ps(i),q2m(i)))
            IF(td2m(i) .LT. 0._jprb) THEN
               td2m(i)=t2m(i)-100._jprb
            ENDIF
         ELSE
            td2m(i)=t2m(i)-100._jprb
         ENDIF
      endif
      ENDDO
!$OMP END PARALLEL DO

c
c Calculate relative and specific humidities using water-only 
c    saturation table
c
!$OMP PARALLEL DO PRIVATE(i,j,tdpre)
      DO j=toplev,nlev
       DO i=1,nlon*nlat
         IF ( found_any_plev ) THEN
            TDPRE=press(j)*100._jprb
         else
            TDPRE=afull(j)+bfull(j)*ps(i)
         endif
         if( t(i,j) .gt. 0._jprb.and.td(i,j) .gt. 0._jprb) then
            rh(i,j) = esat_water(td(i,j))/
     x                        esat_water(t(i,j))
            q(i,j) = 0.622_jprb * esat_water(td(i,j))/
     $           (TDPRE - 0.378_jprb*esat_water(td(i,j)))
         end if
       end do
      end do
!$OMP END PARALLEL DO

!$OMP PARALLEL DO PRIVATE(i)
      DO i=1,nlon*nlat
         if(t2m(i) .gt. 0._jprb.and.td2m(i) .gt. 0._jprb) then
            rh2m(i) = esat_water(td2m(i))/
     x                      esat_water(t2m(i))
            q2m(i) = 0.622_jprb * esat_water(td2m(i))/
     $           (ps(i) - 0.378_jprb*esat_water(td2m(i)))

         else
            write(6,*)'t2m(i)=',t2m(i),' td2m(i)=',td2m(i)
            write(6,*)'q2m(i)=',q2m(i),' rh2m(i)=',rh2m(i)
         end if
      end do
!$OMP END PARALLEL DO

      end
