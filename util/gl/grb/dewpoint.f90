SUBROUTINE dewpoint(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Calculate 2m dewpoint
 ! 
 !
 ! Esbjorn Olsson SMHI 2015
 ! 

 USE glkind,    ONLY: jpim,jprb
 USE typez,     ONLY : geometry,gribkey
 USE griblist,  ONLY : soft_check_key,maxkey
 USE konstants, ONLY : rair,tzero,ps

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: ix,jy

 REAL(KIND=jprb)    :: t2m(geo%nlon,geo%nlat),    &
                       q2m(geo%nlon,geo%nlat),    &
                       td2m(geo%nlon,geo%nlat)

 REAL(KIND=jprb) :: alfa,rvair,c1es,c3es,c4es
 
 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 write(*,*)'in to dewpoint, ppp= ',readkey(par_ind)%ppp

 !
 ! Copy 2m temp, spec hum and surface pressure
 !

 key%ggg=253

 key%ppp = 011
 key%lll = 002
 key%ttt = 105
 key%tri = 000
 CALL soft_check_key(key,readkey,nreadkey)
 t2m = allfld(:,:,key%pos)

 key%ppp = 51
 key%lll = 002
 key%ttt = 105
 key%tri = 000  
 CALL soft_check_key(key,readkey,nreadkey)
 q2m = allfld(:,:,key%pos)

 rvair = 461.51_jprb
 c1es  = 610.78_jprb
 c3es  = 17.269_jprb
 c4es  = 35.86_jprb  

 DO jy = 1,geo%nlat

    DO ix = 1,geo%nlon

       alfa = dlog(rvair*ps(ix,jy)*q2m(ix,jy)/c1es/(q2m(ix,jy)*(rvair-rair)+rair))

       td2m(ix,jy) = (c3es*tzero-c4es*alfa)/(c3es-alfa)
       td2m(ix,jy) = min(td2m(ix,jy),t2m(ix,jy))

    ENDDO

 ENDDO

 if(readkey(par_ind)%ppp == 17)then
    
    allfld(:,:,par_ind) = td2m(:,:)

 endif

 RETURN

END SUBROUTINE dewpoint
