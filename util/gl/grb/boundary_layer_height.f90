SUBROUTINE boundary_layer_height(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate boundary layer height as level where TKE <0.01 for first time
 !
 ! Sander Tijm, KNMI, March 2012

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key,maxkey
 USE konstants,        ONLY : zt
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb)    :: &
                       tke(geo%nlev,geo%nlon,geo%nlat),     &
                       pbl(geo%nlon,geo%nlat)

 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 write(*,*)'in to boundary layer height, ppp= ',readkey(par_ind)%ppp

 key%ttt = 109
 key%tri = 000

 DO i=1,geo%nlev

    key%lll = i

    key%ppp = 200
    CALL soft_check_key(key,readkey,nreadkey)
    tke(i,:,:) = allfld(:,:,key%pos)

 ENDDO

 pbl(:,:) = rmisval

 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       if(readkey(par_ind)%ppp == 67)then

          jk = geo%nlev

          do while(pbl(jx,jy) .lt. 0._jprb .and. jk .ge. 1)
             tke(jk,jx,jy) = max(tke(jk,jx,jy),0._jprb)
             if(tke(jk,jx,jy) .lt. 0.01_jprb)pbl(jx,jy) = zt(jk,jx,jy)
             jk = jk - 1
          enddo

       endif

    enddo

 enddo

 if(readkey(par_ind)%ppp == 67)then
    
    allfld(:,:,par_ind) = pbl(:,:)

 endif

 RETURN

END SUBROUTINE boundary_layer_height
