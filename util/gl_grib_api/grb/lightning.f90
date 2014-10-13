SUBROUTINE lightning(gid,par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate lightning intensity based on vertically integrated graupel.
 ! Based on idea and statistics from Sander Tijm KNMI.
 !
 ! Esbjörn Olsson SMHI, 2013
 ! 

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : glist,soft_check_key

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey,gid
 TYPE(grib_api_key),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: jy, ix, ixmax, ixmin, jymax , jymin, nij, ngrd, &
                       jjy, iix

 REAL(KIND=jprb)    :: vintg(geo%nlon,geo%nlat),             &
                       gmean(geo%nlon,geo%nlat)

 REAL(KIND=jprb), POINTER :: flashes(:,:)

 REAL(KIND=jprb) :: glim1, glim2, glim3, &
                    fact1, fact2, fact3, &
                    const1, const2, const3, &
                    pi, zrad, zarea
 
 ! ---------------------------------------------------------------------------

 flashes => allfld(:,:,par_ind)

 write(*,*)'in to lightning, shortname= ',readkey(par_ind)%shortname

 vintg(:,:)   = 0._jprb
 gmean(:,:)   = 0._jprb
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
 SELECT CASE ( geo%gridtype )

    CASE('mercator','lambert','polar_stereographic','rotated_mercator')
       zarea=REAL((ngrd*2)+1)*0.001_jprb*geo%dlon*REAL((ngrd*2)+1)*0.001_jprb*geo%dlat
    CASE('regular_ll','rotated_ll')
       zarea=REAL((ngrd*2)+1)*6371._jprb*zrad*geo%dlon*REAL((ngrd*2)+1)*6371._jprb*zrad*geo%dlat
    CASE DEFAULT
       WRITE(6,*)'Gridtype ',geo%gridtype,' not implemented in lightning calculation... abort'
       CALL abort

 END SELECT

 ! 
 ! get vertical column values (kg/m2) of graupel
 !

 CALL get_column_integral(gid,'grpl',nreadkey,readkey,geo,allfld,vintg)
 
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

 RETURN

END SUBROUTINE lightning
