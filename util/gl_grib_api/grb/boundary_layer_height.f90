SUBROUTINE boundary_layer_height(gid,par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! calculate boundary layer height as level where TKE <0.01 for first time
 !
 ! Sander Tijm, KNMI, March 2012

 USE glkind,         ONLY : jpim,jprb
 USE typez,          ONLY : geometry,grib_api_key
 USE grib_api_list,  ONLY : glist,soft_check_key,init_grib_api_key

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: gid,par_ind,nreadkey
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,jx,jy,jk

 REAL(KIND=jprb) :: afull, bfull, zdiff

 REAL(KIND=jprb)    ::  ps(geo%nlon,geo%nlat),              &
                       tke(geo%nlon,geo%nlat,geo%nlev),     &
                         t(geo%nlon,geo%nlat,geo%nlev),     &
                        pf(geo%nlon,geo%nlat,geo%nlev),     &
                        zz(geo%nlon,geo%nlat,geo%nlev),     &
                       pbl(geo%nlon,geo%nlat)

 TYPE(grib_api_key)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 write(*,*)'in to boundary layer height, shortname= ',readkey(par_ind)%shortname

 CALL init_grib_api_key(key)

 key%levtype = 'hybrid'
 key%tri     = 0

 DO i=1,geo%nlev

    key%level = i

    key%shortname = 'tke'
    CALL soft_check_key(key,readkey,nreadkey)
    tke(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 't'
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)

 ENDDO

 !
 ! Copy surface pressure
 !

 key%shortname = 'pres'
 key%level     = 0
 key%levtype   = 'heightAboveGround'
  
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 do jk = 1,geo%nlev
    afull = 0.5_jprb*(glist(gid)%ahalf(jk) + glist(gid)%ahalf(jk+1))
    bfull = 0.5_jprb*(glist(gid)%bhalf(jk) + glist(gid)%bhalf(jk+1))
    pf(:,:,jk) = afull+bfull*ps(:,:)
 enddo
 
 do jy = 1,geo%nlat

    do jx = 1,geo%nlon

       pbl(jx,jy) = -9._jprb

       jk = geo%nlev

       call thickpbl(ps(jx,jy),t(jx,jy,jk),pf(jx,jy,jk),t(jx,jy,jk),pf(jx,jy,jk),zdiff)

       zz(jx,jy,jk) = zdiff

       do jk = geo%nlev-1,1,-1

          call thickpbl(pf(jx,jy,jk+1),t(jx,jy,jk+1),pf(jx,jy,jk),t(jx,jy,jk),pf(jx,jy,jk),zdiff)
          zz(jx,jy,jk) = zz(jx,jy,jk+1) + zdiff
          
       enddo

       if(readkey(par_ind)%shortname == 'mld')then

          jk = geo%nlev

          do while(pbl(jx,jy) .lt. 0._jprb .and. jk .ge. 1)
             tke(jx,jy,jk) = max(tke(jx,jy,jk),0._jprb)
             if(tke(jx,jy,jk) .lt. 0.01_jprb)pbl(jx,jy) = zz(jx,jy,jk)
             jk = jk - 1
          enddo

       endif

    enddo

 enddo

 if(readkey(par_ind)%shortname == 'mld')then
    
    allfld(:,:,par_ind) = pbl(:,:)

 endif

 RETURN

CONTAINS

SUBROUTINE THICKPBL(P1,T1,P2,T2,PB,DZ)

  USE glkind, ONLY: jprb

  REAL(KIND=JPRB), INTENT(IN):: P1,P2,T1,T2,PB
  REAL(KIND=JPRB), INTENT(OUT):: DZ

  DZ = 0.5_JPRB*(LOG(PB)**2-LOG(P1)**2)-LOG(P1)*LOG(PB/P1)
  DZ = DZ*(T2-T1)/LOG(P2/P1)+T1*LOG(PB/P1)
  DZ = - DZ*29.259939_JPRB

END SUBROUTINE THICKPBL

END SUBROUTINE boundary_layer_height
