SUBROUTINE postp_pressure_level(nreadkey,readkey,geo,  &
                                ah,bh,af,bf,allfld)
 ! 
 ! Interpolate model level fields to
 ! pressure levels
 !
 ! Ulf Andrae, SMHI, 2007
 !

 USE types,            ONLY : geometry,gribkey
 USE griblist,         ONLY : maxkey,soft_check_key
 USE constants,        ONLY : tzero

 IMPLICIT NONE

 ! Input
 INTEGER,        INTENT(IN   ) :: nreadkey
 TYPE(gribkey),  INTENT(IN   ) :: readkey(maxkey)
 TYPE(geometry), INTENT(IN   ) :: geo
 REAL,           INTENT(IN   ) :: ah(geo%nlev+1),bh(geo%nlev+1),   &
                                  af(geo%nlev  ),bf(geo%nlev  )
 REAL,TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER :: i,ii,npar,          &
            parpos(999),        &
            parind(999)

 REAL, ALLOCATABLE ::    &
   fis(:,:),             &
    ps(:,:),             &
    ts(:,:),             &
     t(:,:,:),           &
     q(:,:,:),           &
    rh(:,:,:),           &
    fi(:,:,:),           &
    xx(:,:,:,:)

 LOGICAL :: do_t,do_q,do_u,do_v,do_fi,do_rh

 TYPE(gribkey)  :: key

 
 ! ---------------------------------------------------------------------------

 !
 ! Init
 !

 do_fi = .FALSE.
 do_t  = .FALSE.
 do_u  = .FALSE.
 do_v  = .FALSE.
 do_q  = .FALSE.
 do_rh = .FALSE.

 parpos = -1
 parind = -1
 npar   = 0

 !
 ! Find which parameters to postprocess
 !

 DO i=1,nreadkey

    IF ( readkey(i)%ttt /= 100 ) CYCLE

    SELECT CASE(readkey(i)%ppp)
    CASE(006)
       do_fi = .TRUE.
       do_t  = .TRUE.
       do_q  = .TRUE.
    CASE(011)
       do_t  = .TRUE.
    CASE(051)
       do_q  = .TRUE.
    CASE(052)
       do_rh  = .TRUE.
       do_t   = .TRUE.
       do_q   = .TRUE.
    CASE DEFAULT
       IF ( parpos(readkey(i)%ppp) == -1 ) THEN
          npar = npar + 1 
          parpos(readkey(i)%ppp) = npar
          parind(npar)           = readkey(i)%ppp
       ENDIF
    END SELECT

 ENDDO

 ALLOCATE(xx(geo%nlon,geo%nlat,geo%nlev,npar))

 !
 ! Allocate appropriate fields
 !

 key%ttt = 109

 DO i=1,geo%nlev

    key%lll = i

    IF ( do_t .OR. do_rh .OR. do_fi ) THEN
       IF ( .NOT. ALLOCATED(t)) ALLOCATE(t(geo%nlon,geo%nlat,geo%nlev))
       key%ppp = 011
       CALL soft_check_key(key,readkey,nreadkey)
       t(:,:,i) = allfld(:,:,key%pos)
    ENDIF

    IF ( do_q .OR. do_rh .OR. do_fi ) THEN
       IF ( .NOT. ALLOCATED(q)) ALLOCATE(q(geo%nlon,geo%nlat,geo%nlev))
       key%ppp = 051
       CALL soft_check_key(key,readkey,nreadkey)
       q(:,:,i) = allfld(:,:,key%pos)
    ENDIF

    ! Extract the rest of the variables
    DO ii=1,npar
       key%ppp = parind(ii)
       CALL soft_check_key(key,readkey,nreadkey)
       xx(:,:,i,parpos(key%ppp)) = allfld(:,:,key%pos)
    ENDDO

 ENDDO

 ! Find ps, fis and ts
 ALLOCATE(ps(geo%nlon,geo%nlat))
 key%ppp = 001
 key%lll = 000
 key%ttt = 105
 CALL soft_check_key(key,readkey,nreadkey)
 ps(:,:) = allfld(:,:,key%pos)

 ALLOCATE(fis(geo%nlon,geo%nlat))
 key%ppp = 006
 key%lll = 000
 key%ttt = 105
 CALL soft_check_key(key,readkey,nreadkey)
 fis(:,:) = allfld(:,:,key%pos)

 ALLOCATE(ts(geo%nlon,geo%nlat))
 key%ppp = 011
 key%lll = 000
 key%ttt = 105
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
    WRITE(6,*)'Could not find ts set to',tzero
    ts(:,:) = tzero
 ELSE
    ts(:,:) = allfld(:,:,key%pos)
 ENDIF 

 IF ( do_rh ) THEN

    ALLOCATE(rh(geo%nlon,geo%nlat,geo%nlev))

    !
    ! Calculate rh
    !

    CALL tabdef
    CALL qtorh(q,rh,t,ps,af,bf,geo%nlon,geo%nlat,geo%nlev)
  
 ENDIF

 IF ( do_fi ) THEN 

    ALLOCATE(fi(geo%nlon,geo%nlat,geo%nlev+1))

    !
    ! Calculate geopotential
    !

    CALL gpocom(fis,ps,t,q,fi,ah,bh,geo%nlon,geo%nlat,geo%nlev)
 
 ENDIF
 
 !
 ! Loop through all variables and interpolate 
 ! to pressure levels
 !

 DO i=1,nreadkey

    IF ( readkey(i)%ttt /= 100 ) CYCLE

    SELECT CASE(readkey(i)%ppp)
    CASE(006)

       CALL fipint(fi,ps,fis,ts,t,                 &
                   geo%nlon,geo%nlat,geo%nlev,     &
                   100.*readkey(i)%lll,            &
                   allfld(:,:,i),ah,bh,bf)
 
    CASE(011)

       CALL tpint(t,ps,ts,fis,                    &
                  geo%nlon,geo%nlat,geo%nlev,     &
                  100.*readkey(i)%lll,            &
                  allfld(:,:,i),af,bf)
 
    CASE(051)

       CALL xpint(ps,q,geo%nlon,geo%nlat,geo%nlev,     &
                  100.*readkey(i)%lll,                 &
                  allfld(:,:,i),1.0,af,bf)
 
    CASE(052)

       CALL xpint(ps,rh,geo%nlon,geo%nlat,geo%nlev,    &
                  100.*readkey(i)%lll,                 &
                  allfld(:,:,i),1.0,af,bf)
 
    CASE DEFAULT

       ! All other variables
       CALL xpint(ps,xx(:,:,:,parpos(readkey(i)%ppp)), &
                  geo%nlon,geo%nlat,geo%nlev,          &
                  100.*readkey(i)%lll,                 &
                  allfld(:,:,i),1.0,af,bf)
 
    END SELECT

 ENDDO

 !
 ! Clear memory
 !

 IF (ALLOCATED(q)  ) DEALLOCATE(q)
 IF (ALLOCATED(t)  ) DEALLOCATE(t)
 IF (ALLOCATED(rh) ) DEALLOCATE(rh)
 IF (ALLOCATED(fi) ) DEALLOCATE(fi)
 IF (ALLOCATED(ps) ) DEALLOCATE(ps)
 IF (ALLOCATED(xx) ) DEALLOCATE(xx)
 IF (ALLOCATED(fis)) DEALLOCATE(fis)

 RETURN

END SUBROUTINE postp_pressure_level
