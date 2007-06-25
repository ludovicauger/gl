SUBROUTINE pre_pseudo_sat(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Prepare for pseudo satellite calculations
 !
 ! Ulf Andrae, SMHI, 2007
 !

 USE types,            ONLY : geometry,gribkey
 USE griblist,         ONLY : glist,soft_check_key,maxkey

 IMPLICIT NONE

 ! Input
 INTEGER,        INTENT(IN   ) :: par_ind,nreadkey
 TYPE(gribkey),  INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry), INTENT(IN   ) :: geo
 REAL,TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER :: i,ii

 REAL    ::  ps(geo%nlon,geo%nlat),              &
            t2m(geo%nlon,geo%nlat),              &
          coast(geo%nlon,geo%nlat),              &
              t(geo%nlon,geo%nlat,geo%nlev),     &
              q(geo%nlon,geo%nlat,geo%nlev),     &
             cw(geo%nlon,geo%nlat,geo%nlev),     &
             ci(geo%nlon,geo%nlat,geo%nlev)

 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 ! Copy model level fields
 ! t,q,cw,ci
 !

 key%ttt = 109

 DO i=1,geo%nlev

    key%lll = i

    key%ppp = 011
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)

    key%ppp = 051
    CALL soft_check_key(key,readkey,nreadkey)
    q(:,:,i) = allfld(:,:,key%pos)

    key%ppp = 076
    CALL soft_check_key(key,readkey,nreadkey)
    cw(:,:,i) = allfld(:,:,key%pos)

    key%ppp = 058
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       ci(:,:,i) = 0.
    ELSE
       ci(:,:,i) = allfld(:,:,key%pos)
    ENDIF

 ENDDO

 ci = 0.
 !
 ! Copy surface pressure and t2m
 !

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
  
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 key%ppp = 011
 key%lll = 002
 key%ttt = 105
  
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
    WRITE(6,*)'T2M not found in pre_pseudo_sat'
    CALL abort
 ELSE
    t2m = allfld(:,:,key%pos)
 ENDIF

 ! fraction of land in hirlam and aladin
 key%ppp = 081
 key%lll = 000
 key%ttt = 105

 CALL soft_check_key(key,readkey,nreadkey)

 IF ( key%pos == -1 ) THEN

    ! fraction of land in AROME
    key%ppp = 001
    key%lll = 000
    key%ttt = 113
  
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1) THEN
       WRITE(6,*)'coast not found for aromefile'
       CALL abort
    ELSE
       coast = 1 - allfld(:,:,key%pos)
    ENDIF

 ELSE
    coast = allfld(:,:,key%pos)
 ENDIF

 CALL pseudo_sat(geo%nlev,geo%nlon,geo%nlat,              &
                 ci,cw,q,t,ps,t2m,coast,                  &
                 allfld(:,:,par_ind),                     &
                 glist%ahalf,glist%bhalf,                 &
                 glist%afull,glist%bfull,                 &
                 readkey(par_ind)%ppp)
 
 RETURN

END SUBROUTINE pre_pseudo_sat
