SUBROUTINE postp_pressure_level(nreadkey,readkey,geo,  &
                                ah,bh,af,bf,allfld)
 ! 
 ! Interpolate model level fields to
 ! pressure levels + mslp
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
 INTEGER :: i,ii,npar,ntyp,     &
            parpos(999),        &
            parind(999),        &
            mslp_ind

 REAL, ALLOCATABLE ::    &
  mslp(:,:),             &
   fis(:,:),             &
    ps(:,:),             &
    ts(:,:),             &
  work(:,:),             &
     t(:,:,:),           &
     q(:,:,:),           &
    rh(:,:,:),           &
    fi(:,:,:),           &
    ph(:,:,:),           &
    pf(:,:,:),           &
 twork(:,:,:),           &
 fwork(:,:,:),           &
    xx(:,:,:,:)

 LOGICAL :: do_t,do_q,do_fi,do_rh,do_mslp

 TYPE(gribkey)  :: key
 
 ! ---------------------------------------------------------------------------

 !
 ! Init
 !

 do_fi   = .FALSE.
 do_t    = .FALSE.
 do_q    = .FALSE.
 do_rh   = .FALSE.
 do_mslp = .FALSE.

 parpos = -1
 parind = -1
 npar   = 0

 !
 ! Find which parameters to postprocess
 !

 DO i=1,nreadkey

    ! Check for mslp
    IF ( readkey(i)%ppp == 001 .AND.     &
         readkey(i)%lll == 000 .AND.     &  
         readkey(i)%ttt == 103 ) THEN
          do_mslp = .TRUE.
          do_t    = .TRUE.
          do_q    = .TRUE.
          mslp_ind = i
    ENDIF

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

 IF ( npar > 0 ) ALLOCATE(xx(geo%nlon,geo%nlat,geo%nlev,npar))

 !
 ! Find appropriate fields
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

 !
 ! Find ps, fis and ts
 !

 ALLOCATE(ps(geo%nlon,geo%nlat))
 key%ppp = 001
 key%lll = 000
 key%ttt = 105
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
     WRITE(6,*)'Could not find PS'
     CALL abort
 ENDIF
 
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

     !
     ! Create average surface temperature
     ! from the different tiles in HIRLAM
     ! 

     ntyp = 5

     ALLOCATE(twork(geo%nlon,geo%nlat,ntyp),    &
              fwork(geo%nlon,geo%nlat,ntyp),    &
               work(geo%nlon,geo%nlat))

     DO i=1,ntyp
        key%ttt = 105
        key%ppp = 081
        key%lll = 900 + i
        CALL soft_check_key(key,readkey,nreadkey)
        IF ( key%pos == -1 ) EXIT
        fwork(:,:,i) = allfld(:,:,key%pos)
     ENDDO

     IF ( key%pos /= -1 ) THEN

        DO i=1,ntyp
           key%ttt = 105
           key%ppp = 011
           key%lll = 900 + i
           CALL soft_check_key(key,readkey,nreadkey)
           IF ( key%pos == -1 ) EXIT
           twork(:,:,i) = allfld(:,:,key%pos)
        ENDDO

        IF ( key%pos /= -1 ) THEN
           CALL grweight(geo%nlon,geo%nlat,ntyp,     &
                1,1,1,1,1,99.,                       &
                twork,ts,fwork,work)
        ENDIF

     ENDIF

     IF ( key%pos == -1 ) THEN
        WRITE(6,*)'Ts not found, set to',tzero
        ts = tzero
     ENDIF

     DEALLOCATE(twork,fwork,work)

 ELSE
    ts(:,:) = allfld(:,:,key%pos)
 ENDIF 

 !
 ! Start the calculations
 !
 IF ( do_mslp ) THEN

    ALLOCATE(mslp(geo%nlon,geo%nlat))

    CALL pmslcom(ps,fis,t,ts,mslp,               &
                 geo%nlon,geo%nlat,geo%nlev)

    ALLOCATE(ph(geo%nlon,geo%nlat,geo%nlev+1),   &
             pf(geo%nlon,geo%nlat,geo%nlev  ))

    ph(:,:,geo%nlev+1) = ps
    DO i=geo%nlev,1,-1
      ph(:,:,i) = ah(i) + bh(i) * ps
      pf(:,:,i) = af(i) + bf(i) * ps
    ENDDO

    CALL mslphor(geo%nlon,geo%nlat,geo%nlev,     &
                 fis,pf,ph,t,q,mslp)

    allfld(:,:,mslp_ind) = mslp(:,:)

    DEALLOCATE(pf,ph,mslp)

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

       CALL fipint(fi,ps,fis,ts,t,                     &
                   geo%nlon,geo%nlat,geo%nlev,         &
                   100.*readkey(i)%lll,                &
                   allfld(:,:,i),ah,bh,bf)
 
    CASE(011)

       CALL tpint(t,ps,ts,fis,                         &
                  geo%nlon,geo%nlat,geo%nlev,          &
                  100.*readkey(i)%lll,                 &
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

 IF (ALLOCATED(q)   ) DEALLOCATE(q)
 IF (ALLOCATED(t)   ) DEALLOCATE(t)
 IF (ALLOCATED(rh)  ) DEALLOCATE(rh)
 IF (ALLOCATED(fi)  ) DEALLOCATE(fi)
 IF (ALLOCATED(ps)  ) DEALLOCATE(ps)
 IF (ALLOCATED(xx)  ) DEALLOCATE(xx)
 IF (ALLOCATED(fis) ) DEALLOCATE(fis)

 RETURN

END SUBROUTINE postp_pressure_level
