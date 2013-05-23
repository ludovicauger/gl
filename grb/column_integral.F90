SUBROUTINE column_integral(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate column integral values of any hydrometeor,
 ! level 0 is total column
 ! level 459 is column for temperatures below -5 C (especially for
 ! graupel, where you want to exclude the graupel formed by melting of snow)
 !
 ! Sander Tijm, KNMI, March 2012

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : glist,soft_check_key,maxkey
 USE konstants, ONLY : gravit

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),      INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb) :: dafull, dbfull

 REAL(KIND=jprb)    ::  ps(geo%nlon,geo%nlat),              &
                     param(geo%nlon,geo%nlat,geo%nlev),     &
                         t(geo%nlon,geo%nlat,geo%nlev),     &
                        dp(geo%nlon,geo%nlat,geo%nlev),     &
                       col(geo%nlon,geo%nlat)

 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 write(*,*)'in to column_integral, ppp= ',readkey(par_ind)%ppp

 key%ttt = 109
 key%tri = 000

 DO i=1,geo%nlev

    key%lll = i

    key%ppp = readkey(par_ind)%ppp
    CALL soft_check_key(key,readkey,nreadkey)
    param(:,:,i) = allfld(:,:,key%pos)

    key%ppp = 11
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)

 ENDDO

 !
 ! Copy surface pressure
 !

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
  
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 do jk = 1,geo%nlev
    dafull = (glist%ahalf(jk+1) - glist%ahalf(jk))
    dbfull = (glist%bhalf(jk+1) - glist%bhalf(jk))
    dp(:,:,jk) = (dafull+dbfull*ps(:,:))/gravit
 enddo
 
 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       col(jx,jy)=0._jprb

       if (readkey(par_ind)%lll==000) then

          do jk = 1,geo%nlev
             col(jx,jy) = col(jx,jy)+max(param(jx,jy,jk)*dp(jx,jy,jk),0._jprb)
          enddo

       endif

       if (readkey(par_ind)%lll==459) then

          do jk = 1,geo%nlev

             if (t(jx,jy,jk).le.268.15) then
                   col(jx,jy) = col(jx,jy)+max(param(jx,jy,jk)*dp(jx,jy,jk),0._jprb)
             endif

          enddo

       endif

    enddo

 enddo

 allfld(:,:,par_ind) = col(:,:)

 RETURN

END SUBROUTINE column_integral
