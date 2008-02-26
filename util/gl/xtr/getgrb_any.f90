SUBROUTINE getgrb_any(lunarc,nlev,nlon,nlat,               &
                      fis,ps,pmsl,                         &
                      ts,t2m,q2m,rh2m,                     &
                      u10m,v10m,                           &
                      accprt,ntotal,vis,                   &
                      mask,land_limit,                     &
                      t,q,u,v,                             &
                      fip,tp,qp,rhp,up,vp,                 &
                      pres_t,nlev_t,                       &
                      err_ind,                             &
                      found_any_plev)

 ! 
 ! Read pressure of model level data for verification
 ! Ulf Andrae, SMHI, 2007
 !

 USE types
 USE griblist

 IMPLICIT NONE

 !
 ! Input/output
 !

 INTEGER, INTENT(IN ) :: lunarc,nlev,nlon,nlat

 REAL,    INTENT(OUT) ::                          &
 ! 2D
                              fis(nlon,nlat),     &
                               ps(nlon,nlat),     &
                             pmsl(nlon,nlat),     &
                               ts(nlon,nlat),     &
                              t2m(nlon,nlat),     &
                              q2m(nlon,nlat),     &
                             rh2m(nlon,nlat),     &
                             u10m(nlon,nlat),     &
                             v10m(nlon,nlat),     &
                           accprt(nlon,nlat),     &
                              vis(nlon,nlat),     &
                           ntotal(nlon,nlat),     &
 ! 3D
                                t(nlon,nlat,nlev),&
                                q(nlon,nlat,nlev),&
                                u(nlon,nlat,nlev),&
                                v(nlon,nlat,nlev),&
                              fip(nlon,nlat,nlev_t),&
                               tp(nlon,nlat,nlev_t),&
                               qp(nlon,nlat,nlev_t),&
                              rhp(nlon,nlat,nlev_t),&
                               up(nlon,nlat,nlev_t),&
                               vp(nlon,nlat,nlev_t)

 INTEGER, INTENT(IN) :: nlev_t
 REAL   , INTENT(IN) :: pres_t(nlev_t)
 REAL   , INTENT(IN) :: err_ind,land_limit

 LOGICAL, INTENT(OUT) :: found_any_plev
 LOGICAL, INTENT(OUT) :: mask(nlon,nlat)



 !
 ! Local
 !

 INTEGER,PARAMETER :: ntyp = 5

 INTEGER :: ierr,ilev,ityp
 REAL :: accprl(nlon,nlat),accprc(nlon,nlat),    &
         twork(nlon,nlat,ntyp),                  &
         fwork(nlon,nlat,ntyp),work(nlon,nlat)

 TYPE(gribkey)  :: key
 TYPE(geometry) :: geo
 !
 ! -----------------------------------------------------------------------
 !

 !
 ! Copy time information from the second record
 !
 
 key = glist%key(2)


 !
 ! First try to read pressure level data 
 !

 found_any_plev = .FALSE.

 key%ttt = 100
 DO ilev=1,nlev_t

    key%lll = pres_t(ilev)

    !
    ! Temperature
    !

    key%ppp = 011
    CALL gread(lunarc,nlon,nlat,key,tp(:,:,ilev))
    IF ( key%pos == -1 ) tp(:,:,ilev) = err_ind
    found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

    !
    ! Relative humidity
    !

    key%ppp = 052
    CALL gread(lunarc,nlon,nlat,key,rhp(:,:,ilev))
    IF ( key%pos == -1 ) rhp(:,:,ilev) = err_ind
    found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

    !
    ! Specific humidity
    !

    key%ppp = 051
    CALL gread(lunarc,nlon,nlat,key,qp(:,:,ilev))
    IF ( key%pos == -1 ) qp(:,:,ilev) = err_ind
    found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

    !
    ! U-component
    !

    key%ppp = 033
    CALL gread(lunarc,nlon,nlat,key,up(:,:,ilev))
    IF ( key%pos == -1 ) up(:,:,ilev) = err_ind
    found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

    !
    ! V-component
    !

    key%ppp = 034
    CALL gread(lunarc,nlon,nlat,key,vp(:,:,ilev))
    IF ( key%pos == -1 ) vp(:,:,ilev) = err_ind
    found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )


    !
    ! Geopotential
    !

    key%ppp = 006
    CALL gread(lunarc,nlon,nlat,key,fip(:,:,ilev))
    IF ( key%pos == -1 ) fip(:,:,ilev) = err_ind
    found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

 ENDDO

 IF ( .NOT. found_any_plev ) THEN

    !
    ! Try to read model level data
    !

    found_any_plev = .FALSE.

    key%ttt = 109
    DO ilev=1,nlev

       key%lll = ilev

       !
       ! Temperature
       !

       key%ppp = 011
       CALL gread(lunarc,nlon,nlat,key,t(:,:,ilev))
       IF ( key%pos == -1 ) t(:,:,ilev) = err_ind 

       !
       ! Specific humidity
       !

       key%ppp = 051
       CALL gread(lunarc,nlon,nlat,key,q(:,:,ilev))
       IF ( key%pos == -1 ) q = err_ind

       !
       ! U-component
       !
   
       key%ppp = 033
       CALL gread(lunarc,nlon,nlat,key,u(:,:,ilev))
       IF ( key%pos == -1 ) u = err_ind
   
       !
       ! V-component
       !
   
       key%ppp = 034
       CALL gread(lunarc,nlon,nlat,key,v(:,:,ilev))
       IF ( key%pos == -1 ) v = err_ind
   
     ENDDO
 ENDIF


 ! 
 ! Read the surface data 
 ! 
   
 !
 ! Orography
 ! 

 key%ttt = 105
 key%ppp = 006
 key%lll = 000
 CALL gread(lunarc,nlon,nlat,key,fis)
 IF ( key%pos == -1 ) fis = err_ind

 !
 ! PMSL
 ! 

 key%ttt = 103
 key%ppp = 001
 key%lll = 000
 CALL gread(lunarc,nlon,nlat,key,pmsl)
 IF ( key%pos == -1 ) pmsl = err_ind

 !
 ! Surface pressure
 ! 

 key%ttt = 105
 key%ppp = 001
 key%lll = 000
 CALL gread(lunarc,nlon,nlat,key,ps)
 IF ( key%pos == -1 ) ps = err_ind

 !
 ! 2 metre temperature
 ! 

 key%ttt = 105
 key%ppp = 140
 key%lll = 002
 CALL gread(lunarc,nlon,nlat,key,t2m)
 IF ( key%pos == -1 ) then
 key%ttt = 105
 key%ppp = 011
 key%lll = 002
 CALL gread(lunarc,nlon,nlat,key,t2m)
 endif
 IF ( key%pos == -1 ) t2m = err_ind

 !
 ! 2 metre specific humidity
 ! 

 key%ttt = 105
 key%ppp = 141
 key%lll = 002
 CALL gread(lunarc,nlon,nlat,key,q2m)
 IF ( key%pos == -1 ) then
 key%ttt = 105
 key%ppp = 051
 key%lll = 002
 CALL gread(lunarc,nlon,nlat,key,q2m)
 endif
 IF ( key%pos == -1 ) q2m = err_ind

 !
 ! 2 metre relative humidity
 ! 

 key%ttt = 105
 key%ppp = 052
 key%lll = 002
 CALL gread(lunarc,nlon,nlat,key,rh2m)
 IF ( key%pos == -1 ) rh2m = err_ind

 !
 ! 10 metre U-component
 ! 

 key%ttt = 105
 key%ppp = 033
 key%lll = 010
 CALL gread(lunarc,nlon,nlat,key,u10m)
 IF ( key%pos == -1 ) u10m = err_ind

 !
 ! 10 metre V-component
 ! 

 key%ttt = 105
 key%ppp = 034
 key%lll = 010
 CALL gread(lunarc,nlon,nlat,key,v10m)
 IF ( key%pos == -1 ) v10m = err_ind

 !
 ! Total precipitation
 ! 

 key%ttt = 105
 key%ppp = 061
 key%lll = 000
 CALL gread(lunarc,nlon,nlat,key,accprt)
 
 IF ( key%pos == -1 ) THEN

    !
    ! Large scale precipitation
    ! 

    key%ttt = 105
    key%ppp = 062
    key%lll = 000
    CALL gread(lunarc,nlon,nlat,key,accprl)

    IF ( key%pos /= -1 ) THEN

       !
       ! Convective precipitation
       ! 

       key%ttt = 105
       key%ppp = 063
       key%lll = 000
       CALL gread(lunarc,nlon,nlat,key,accprc)
       IF ( key%pos == -1 ) THEN
          accprt = err_ind
       ELSE
          accprt = accprl + accprc
       ENDIF
    ENDIF

 ENDIF

 !
 ! Total cloud cover
 ! 

 key%ttt = 105
 key%ppp = 071
 key%lll = 000
 CALL gread(lunarc,nlon,nlat,key,ntotal)
 IF ( key%pos == -1 ) ntotal = err_ind

 !
 ! Visibility
 !

 key%ttt = 105
 key%ppp = 020
 key%lll = 000
 CALL gread(lunarc,nlon,nlat,key,vis)
 IF ( key%pos == -1 ) vis = err_ind

 !
 ! LSM
 !

 key%ttt = 105
 key%ppp = 081
 key%lll = 000
 CALL gread(lunarc,nlon,nlat,key,work)

 IF ( key%pos /= -1 )  THEN
   mask = ( work >= land_limit )
 ELSE
   mask = .TRUE.
 ENDIF


 !
 ! Surface temperature
 ! 

 key%ttt = 105
 key%ppp = 011
 key%lll = 000
 CALL gread(lunarc,nlon,nlat,key,ts)

 IF ( key%pos == -1 ) THEN

     !
     ! Surface temperature
     ! 

     DO ityp=1,ntyp
        key%ttt = 105
        key%ppp = 081
        key%lll = 900 + ityp
        CALL gread(lunarc,nlon,nlat,key,fwork(:,:,ityp))
        IF ( key%pos == -1 ) EXIT
     ENDDO

     IF ( key%pos /= -1 ) THEN
        DO ityp=1,ntyp
           key%ttt = 105
           key%ppp = 011
           key%lll = 900 + ityp
           CALL gread(lunarc,nlon,nlat,key,twork(:,:,ityp))
           IF ( key%pos == -1 ) EXIT
        ENDDO

        IF ( key%pos /= -1 ) THEN
           CALL grweight(nlon,nlat,ntyp,0,0,1,1,1,99.,     &
                twork,ts,fwork,work)
        ELSE
           ts = err_ind
        ENDIF
     ELSE
        ts = err_ind
     ENDIF

 ENDIF


 !
 ! Close grib file
 !

 CALL pbclose(lunarc,ierr)
 
 RETURN

 END SUBROUTINE getgrb_any
