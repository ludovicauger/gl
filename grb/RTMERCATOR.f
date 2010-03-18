       SUBROUTINE RTMERCATOR(lon,lat,plon,plat,nx,ny,
     +                               lon0,lat0,Beta,kcall)

       USE glkind, ONLY: jpim,jprb
       USE constants, ONLY : rearth, pi, radi

       implicit none

       INTEGER(KIND=jpim) kcall, nx, ny
       real(kind=jprb) :: lon(nx,ny), lat(nx,ny), plon(nx,ny), 
     +                    plat(nx,ny)
    
       real(kind=jprb) :: lon0, lat0, Beta

! -------
       real(kind=jprb) :: rlon0
       real(kind=jprb) :: clam, slam, s_lat0, c_lat0
       real(kind=jprb) :: c_Beta, s_Beta, taux, laux
       real(kind=jprb) :: s_taux, c_taux, s_laux, c_laux
       real(kind=jprb) :: s_angle

       INTEGER(KIND=jpim) i,j

!      a = rearth        
      
       s_Beta = sin(radi*Beta)
       c_Beta = cos(radi*Beta)

       s_lat0 = sin(radi*lat0)
       c_lat0 = cos(radi*lat0)
       rlon0 = radi*lon0

! --------- geographic c. 2 projected c. -------------

       IF (kcall .EQ. 1) THEN

        do j = 1, ny
        do i = 1, nx

        laux = radi*(lon(i,j) - lon0) 
        taux = radi*lat(i,j)
       
 
        if (lat0 .ne. 0._jprb) then

         if ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb))
     x   laux = 0._jprb
         if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x   taux = 0._jprb
        
         c_laux = cos(laux)
         s_laux = sin(laux)
         c_taux = cos(taux)
         s_taux = sin(taux)
       
         s_angle = c_lat0*s_taux - s_lat0*c_taux*c_laux
         s_angle = MAX(s_angle,-1.0_jprb)
         s_angle = MIN(s_angle,1.0_jprb)
 
         taux = asin(s_angle)
         if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x   taux = 0._jprb
 
         if ( laux .NE. 0._jprb) then

          if ((taux.NE.pi/2._jprb).AND.(taux.NE.-pi/2._jprb)) then
          clam = (s_lat0*s_taux + c_lat0*c_taux*c_laux)/cos(taux)
          slam = c_taux*s_laux/cos(taux)
            if ((clam .GT. 1) .or. (clam .LT. -1)) then
              laux = 0._jprb
            else  
             laux = sign(acos(clam),slam)
            endif
          else
          laux = 0._jprb
          endif

         endif
        endif

 
        if (Beta .ne. 0._jprb) then          
        
         if ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb))
     x   laux = 0._jprb
         if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x   taux = 0._jprb

        c_laux = cos(laux)
        s_laux = sin(laux)
        c_taux = cos(taux)
        s_taux = sin(taux)
       
        s_angle = c_Beta*s_taux + s_Beta*c_taux*s_laux
        s_angle = MAX(s_angle,-1.0_jprb)
        s_angle = MIN(s_angle,1.0_jprb)
 
        taux = asin(s_angle)
         if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x   taux = 0._jprb
           
        if ((taux .ne. 0._jprb).or.(laux .ne. 0._jprb)) then
         clam = c_taux*c_laux/cos(taux)
         slam = (c_Beta*c_taux*s_laux - s_Beta*s_taux)/cos(taux)
          if ((clam .GT. 1) .or. (clam .LT. -1)) then
          laux = 0._jprb
          else
          laux = sign(acos(clam),slam)
          endif
        endif
        endif
         
         if ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb))
     x   laux = 0._jprb
         if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x   taux = 0._jprb

         if ((taux .LT.  4._jprb*pi/9._jprb) .AND.
     x       (taux .GT. -4._jprb*pi/9._jprb)) then
         plon(i,j) = rearth*laux
         plat(i,j) = rearth*log(tan(pi/4._jprb + taux/2._jprb))
         else
           CYCLE 
         endif

       enddo
       enddo

       ENDIF

! --------- projected c. 2 geographic c. ---------------
       
       IF (kcall .EQ. -1) THEN
         
        do j = 1, ny
         do i = 1, nx
         
           taux = pi/2._jprb - 2._jprb*atan(exp(-plat(i,j)/rearth))   
           laux = plon(i,j)/rearth

        if (Beta .ne. 0._jprb) then        
        
         if ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb))
     x   laux = 0._jprb
         if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x   taux = 0._jprb
 
         s_taux = sin(taux)
         c_taux = cos(taux)
         s_laux = sin(laux)
         c_laux = cos(laux)

         if ((taux .NE. 0._jprb ) .or. (laux .NE. 0._jprb)) then
         s_angle = c_Beta*s_taux - s_Beta*c_taux*s_laux
         s_angle = MAX(s_angle,-1.0_jprb)
         s_angle = MIN(s_angle,1.0_jprb)

         taux = asin(s_angle)
         
         if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x   taux = 0._jprb
            
            if ((taux.EQ.pi/2._jprb).OR.(taux.EQ.-pi/2._jprb)) then
            laux = 0._jprb
            else    

            clam = c_taux*c_laux/cos(taux)
            slam = (s_Beta*s_taux + c_Beta*c_taux*s_laux)/cos(taux)
            if ((clam .LT. -1) .or. (clam .GT. 1)) then
              laux = 0._jprb
            else
            laux = sign(acos(clam),slam)
            endif
            endif
         endif

        endif

        if (lat0 .ne. 0._jprb) then   
       
         if ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb))
     x   laux = 0._jprb
         if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x   taux = 0._jprb

        s_taux = sin(taux)
        c_taux = cos(taux)
        s_laux = sin(laux)
        c_laux = cos(laux)

        s_angle = c_lat0*s_taux + s_lat0*c_taux*c_laux
        s_angle = MAX(s_angle,-1.0_jprb)
        s_angle = MIN(s_angle,1.0_jprb)

        taux = asin(c_lat0*s_taux + s_lat0*c_taux*c_laux)
        if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x  taux = 0._jprb

        if (laux .NE. 0._jprb) then

            if ((taux.EQ.pi/2._jprb).OR.(taux.EQ.-pi/2._jprb)) then
            laux = 0._jprb
            else
            clam = (-s_lat0*s_taux + c_lat0*c_taux*c_laux)/cos(taux)
            slam = c_taux*s_laux/cos(taux)

               if ((clam .GT. 1) .or. (clam .LT. -1)) then
                laux = 0._jprb
               else
                laux = sign(acos(clam),slam)  
               endif 

            endif
        endif 
        endif
         
         if ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb))
     x   laux = 0._jprb
         if ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb))
     x   taux = 0._jprb

         lat(i,j) = taux
         lon(i,j) = laux + rlon0

         enddo
         enddo
        

        lon = lon/radi    ! radi 2 deg
        lat = lat/radi

       ENDIF

       IF ((kcall .ne. 1).and.(kcall .ne. -1)) then
        WRITE (6,"(1x,""INVALID kcall IN RTMERCATOR"")")
        CALL abort
       ENDIF

       return
       END SUBROUTINE RTMERCATOR
