SUBROUTINE lightning(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate lightning intensity based on vertically integrated graupel.
 ! Based on idea and statistics from Sander Tijm KNMI.
 !
 ! Esbjörn Olsson SMHI, 2013
 ! 

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : glist,soft_check_key,maxkey

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: ppp, jy, ix, ixmax, ixmin, jymax , jymin, nij, ngrd, &
                       jjy, iix

 REAL(KIND=jprb)    :: vintg(geo%nlon,geo%nlat),             &
                       gmean(geo%nlon,geo%nlat),             &
                       flashes(geo%nlon,geo%nlat)

 REAL(KIND=jprb) :: glim1, glim2, glim3, fact1, fact2, fact3, const1, const2, const3, &
                    pi, zrad, zarea


 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------


 write(*,*)'in to lightning, ppp= ',readkey(par_ind)%ppp

 vintg(:,:) = 0._jprb
 gmean(:,:) = 0._jprb
 flashes(:,:) = 0._jprb

 glim1 = 3000._jprb/42._jprb
 glim2 = 22500._jprb/42._jprb
 glim3 = 80000._jprb/42._jprb

 fact1 = glim1
 fact2 = 20000._jprb/42._jprb
 fact3 = 70000._jprb/42._jprb

 const1 = 0.003478_jprb
 const2 = 0.02658_jprb
 const3 = 0.1597_jprb

 ngrd = 6

 pi   = 4._jprb*ATAN(1._jprb)
 zrad = pi/180._jprb

 ! calculation of area in km*km is dependent on geometry
 SELECT CASE ( geo%projection )

    CASE(1,3,5,11)
       zarea=REAL((ngrd*2)+1)*0.001_jprb*geo%dlon*REAL((ngrd*2)+1)*0.001_jprb*geo%dlat
    CASE(0,10)
       zarea=REAL((ngrd*2)+1)*6371._jprb*zrad*geo%dlon*REAL((ngrd*2)+1)*6371._jprb*zrad*geo%dlat
    CASE DEFAULT
       WRITE(6,*)'Projection ',geo%projection,' not implemented in lightning calculation... abort'
       CALL abort

 END SELECT

 ! 
 ! get vertical column values (kg/m2) of graupel
 !

 ppp = 201
 write(*,*) "Lightning: column integral of ppp = ",ppp
 CALL get_column_integral(ppp,nreadkey,readkey,geo,allfld,vintg)
 
 DO jy = 1,geo%nlat
    
    DO ix = 1,geo%nlon
             
       ixmax = MIN(geo%nlon,ix+ngrd)
       ixmin = MAX(1,ix-ngrd)

       jymax = MIN(geo%nlat,jy+ngrd)
       jymin = MAX(1,jy-ngrd)

       nij = (ixmax-ixmin+1)*(jymax-jymin+1)

       DO jjy = jymin,jymax

          DO iix = ixmin,ixmax

             gmean(ix,jy) = gmean(ix,jy) + vintg(iix,jjy)

          ENDDO

       ENDDO

       gmean(ix,jy) = gmean(ix,jy)/REAL(nij)

       gmean(ix,jy) = gmean(ix,jy)*zarea

       IF( gmean(ix,jy) >= glim1 .AND. gmean(ix,jy) < glim2 )THEN

          flashes(ix,jy) = (gmean(ix,jy)-fact1)*const1

       ELSEIF( gmean(ix,jy) >= glim2 .AND. gmean(ix,jy) < glim3 )THEN

          flashes(ix,jy) = (gmean(ix,jy)-fact2)*const2

       ELSEIF( gmean(ix,jy) >= glim3 )THEN

          flashes(ix,jy) = (gmean(ix,jy)-fact3)*const3

       ENDIF

    ENDDO

 ENDDO


 if(readkey(par_ind)%ppp == 209)then
    
    allfld(:,:,par_ind) = flashes(:,:)

 endif

 RETURN

END SUBROUTINE lightning
