#ifdef NOTYETFIXED
SUBROUTINE pre_pseudo_sat(par_ind,nreadkey,readkey,geo,allfld)

 ! 
 ! Prepare for pseudo satellite calculations
 !
 ! Ulf Andrae, SMHI, 2007
 ! Karl-Ivar Ivarsson, SMHI, 2007 add surface temperature
 ! Lisa Bengtsson, SMHI dec 2007 add snow 

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,         ONLY : glist,soft_check_key,maxkey

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),        INTENT(IN   ) :: par_ind,nreadkey
 TYPE(grib_api_key),  INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry), INTENT(IN   ) :: geo
 REAL(KIND=jprb),TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i
 LOGICAL :: lci, lsnow

 REAL(KIND=jprb)    ::  ps(geo%nlon,geo%nlat),              &
            t0m(geo%nlon,geo%nlat),              &
          coast(geo%nlon,geo%nlat),              &
              t(geo%nlon,geo%nlat,geo%nlev),     &
              q(geo%nlon,geo%nlat,geo%nlev),     &
             cw(geo%nlon,geo%nlat,geo%nlev),     &
             ci(geo%nlon,geo%nlat,geo%nlev),     &
           snow(geo%nlon,geo%nlat,geo%nlev)

 TYPE(grib_api_key)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 ! Copy model level fields
 ! t,q,cw,ci
 !

 key%levtype = 'hybrid'

 DO i=1,geo%nlev

    key%level = i

    key%shortname = 011
    CALL soft_check_key(key,readkey,nreadkey)
    t(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 051
    CALL soft_check_key(key,readkey,nreadkey)
    q(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 076
    CALL soft_check_key(key,readkey,nreadkey)
    cw(:,:,i) = allfld(:,:,key%pos)

    key%shortname = 058
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       ci(:,:,i) = 0._jprb
       lci = .false.
    ELSE
       ci(:,:,i) = allfld(:,:,key%pos)
       lci = .true.
    ENDIF

    key%shortname = 079
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       snow(:,:,i) = 0._jprb
       lsnow = .false.
    ELSE
       snow(:,:,i) = allfld(:,:,key%pos)
       lsnow = .true.
    ENDIF

 ENDDO


 !
 ! Copy surface pressure and t0m
 !

 key%shortname = 001
 key%level = 000
 key%levtype = 'surface'
  
 CALL soft_check_key(key,readkey,nreadkey)
 ps = allfld(:,:,key%pos)

 key%shortname = 011
 key%level = 000
 key%levtype = 'surface'
  
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
    WRITE(6,*)'surf temp not found in pre_pseudo_sat'
    CALL abort
 ELSE
    t0m = allfld(:,:,key%pos)
 ENDIF

 ! fraction of land in hirlam and aladin
 key%shortname = 081
 key%level = 000
 key%levtype = 'surface'

 CALL soft_check_key(key,readkey,nreadkey)

 IF ( key%pos == -1 ) THEN

    ! fraction of land in AROME
    key%shortname = 001
    key%level = 000
    key%levtype = 113
  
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

 CALL pseudo_sat(lci,geo%nlev,geo%nlon,geo%nlat,          &
                 ci,cw,snow,q,t,ps,t0m,coast,             &
                 allfld(:,:,par_ind),                     &
                 glist(gid)%ahalf,glist(gid)%bhalf,                 &
                 glist(gid)%afull,glist(gid)%bfull,                 &
                 readkey(par_ind)%shortname)
 
 RETURN

END SUBROUTINE pre_pseudo_sat
#endif
