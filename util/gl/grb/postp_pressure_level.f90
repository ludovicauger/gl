SUBROUTINE postp_pressure_level(nreadkey,readkey,geo,  &
                                ah,bh,af,bf,allfld)
 ! 
 ! Interpolate model level fields to
 ! pressure levels + mslp
 !
 ! Ulf Andrae, SMHI, 2007
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey
 USE griblist,         ONLY : soft_check_key,print_gribkey
 USE konstants,        ONLY : tzero,gravit
 USE namelist_control, ONLY : vint_z_order,mars_oro_param,misval,do_shp,sfis,printlev

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),        INTENT(IN   ) :: nreadkey
 TYPE(gribkey),  INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry), INTENT(IN   ) :: geo
 REAL(KIND=jprb),           INTENT(IN   ) :: ah(geo%nlev+1),bh(geo%nlev+1),   &
                                             af(geo%nlev  ),bf(geo%nlev  )
 REAL(KIND=jprb),TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,j,ii,npar,     &
            parpos(999),                &
            parind(999),                &
            mslp_ind,vd_ind,u_ind,v_ind,gp_ind

 INTEGER(KIND=jpim), ALLOCATABLE :: zindex(:,:,:)

 REAL(KIND=jprb), ALLOCATABLE ::    &
  mslp(:,:),             &
   fis(:,:),             &
   shp(:,:),             &
    ps(:,:),             &
    w1(:,:),             &
    w2(:,:),             &
  dzdx(:,:),             &
  dzdy(:,:),             &
   t2m(:,:),             &
     t(:,:,:),           &
     w(:,:,:),           &
     q(:,:,:),           &
    rh(:,:,:),           &
    td(:,:,:),           &
    fi(:,:,:),           &
   fif(:,:,:),           &
    ph(:,:,:),           &
    pf(:,:,:),           &
 fwork(:,:,:),           &
 zweights(:,:,:),        &
    xx(:,:,:,:),         &
   ahl(:)

 REAL(KIND=jprb) :: zh(1)

 LOGICAL :: do_t,do_q,do_fi,do_rh,do_mslp,   &
            do_z,do_p,do_td,input_is_ecmwf,  &
            do_fif,do_w
 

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
 do_z    = .FALSE.
 do_p    = .FALSE.
 do_td   = .FALSE.
 do_fif  = .FALSE.
 do_w    = .FALSE.

 parpos = -1
 parind = -1
 npar   = 0

 input_is_ecmwf =.FALSE.

 !
 ! Find which parameters to postprocess
 !

 DO i=1,nreadkey
 
    ! Check for mslp
    IF ( readkey(i)%ppp == 001 .AND.     &
         readkey(i)%lll == 000 .AND.     &  
         readkey(i)%ttt == 103 .AND.     &
         readkey(i)%pos == -1  ) THEN
          do_mslp = .TRUE.
          do_t    = .TRUE.
          do_q    = .TRUE.
          mslp_ind = i
    ENDIF

    IF ( readkey(i)%ttt /= 100 .AND. &
         readkey(i)%ttt /= 125 .AND. &
         readkey(i)%ttt /= 109 ) CYCLE

    IF ( readkey(i)%ttt == 125 ) THEN
       ! If a height is expected we need this:
       do_fi = .TRUE.
       do_t  = .TRUE.
       do_q  = .TRUE.
       do_z  = .TRUE.
       do_fif= .TRUE.
    ENDIF

    SELECT CASE(readkey(i)%ppp)
    CASE(001,152)
       IF ( readkey(i)%ttt == 125 .OR. &
            readkey(i)%ttt == 109 ) do_p  = .TRUE.
    CASE(6,7,8,129)
       do_fif= .TRUE.
       do_fi = .TRUE.
       do_t  = .TRUE.
       do_q  = .TRUE.
    CASE(011,130)
       do_t  = .TRUE.
    CASE(40)
       do_w  = .TRUE.
    CASE(017)
       do_td  = .TRUE.
       do_t   = .TRUE.
       do_q   = .TRUE.
    CASE(051,133)
       do_q  = .TRUE.
    CASE(052)
       do_rh  = .TRUE.
       do_t   = .TRUE.
       do_q   = .TRUE.
    CASE DEFAULT
       IF ( parpos(readkey(i)%ppp) ==  -1 ) THEN

          ! 
          ! Only add if we have any model levels for this parameter
          ! 

          key     = readkey(i)
          key%ttt = 109
          CALL soft_check_key(key,readkey,nreadkey)

          IF (key%pos /= -1 ) THEN
             npar = npar + 1 
             parpos(readkey(i)%ppp) = npar
             parind(npar)           = readkey(i)%ppp
          ENDIF
       ENDIF
    END SELECT

 ENDDO


 IF ( npar > 0 ) ALLOCATE(xx(geo%nlon,geo%nlat,geo%nlev,npar))

 !
 ! Find ps, fis and t2m 
 !

 ALLOCATE(ps(geo%nlon,geo%nlat))

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
    key%ppp = 152
    key%lll = 001
    key%ttt = 109
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       WRITE(6,*)'Could not find PS'
       CALL abort
    ENDIF
    input_is_ecmwf = .TRUE.
 ENDIF

 ps(:,:) = allfld(:,:,key%pos)
 IF ( MAXVAL(ps) < 100._jprb ) ps = EXP(ps)

 ALLOCATE(fis(geo%nlon,geo%nlat))
 IF ( input_is_ecmwf ) THEN
    key%ppp = mars_oro_param(1)
    key%lll = mars_oro_param(2)
    key%ttt = mars_oro_param(3)
 ELSE
    key%ppp = 006
    key%lll = 000
    key%ttt = 105
 ENDIF
 CALL soft_check_key(key,readkey,nreadkey)
 fis(:,:) = allfld(:,:,key%pos)

 ALLOCATE(t2m(geo%nlon,geo%nlat))

 IF ( input_is_ecmwf ) THEN
    key%ppp = 167 
    key%lll = 000
    key%ttt = 001
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       key%ppp = 235
       CALL soft_check_key(key,readkey,nreadkey)
    ENDIF 
 ELSE
    key%ppp = 011
    key%lll = 002
    key%ttt = 105
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       key%ppp = 011
       key%lll = 000
       key%ttt = 105
       CALL soft_check_key(key,readkey,nreadkey)
    ENDIF 
 ENDIF

 IF ( key%pos == -1 ) THEN
    WRITE(6,*)'Could not find T2M or TS'
    CALL abort
 ENDIF

 t2m(:,:) = allfld(:,:,key%pos)

 ! Compute grad(zs) (should have been done in spectral space ...)
 IF ( do_w ) THEN
   ! SPECSURFGEOPOTEN
   key%ppp = 6
   key%lll = 0
   key%ttt = 105

   CALL soft_check_key(key,readkey,nreadkey)
   gp_ind=-1
   IF (key%pos /= -1 ) THEN
     gp_ind=key%pos
   ELSE
     CALL print_gribkey('Missing:',key)
   ENDIF

   ! Check if all fields are found
   IF ( gp_ind /= -1 ) THEN

     ALLOCATE(dzdx(geo%nlon,geo%nlat))
     ALLOCATE(dzdy(geo%nlon,geo%nlat))
     ALLOCATE(w1(geo%nlon,geo%nlat))
     ALLOCATE(w2(geo%nlon,geo%nlat))

     dzdx = 0.0_jprb
     dzdy = 0.0_jprb

     DO i=2,geo%nlon-1
       DO j=2,geo%nlat-1
         dzdx(i,j) = 0.5_jprb*(allfld(i+1,j,gp_ind)-allfld(i-1,j,gp_ind))/(gravit*geo%dlon)
         dzdy(i,j) = 0.5_jprb*(allfld(i,j+1,gp_ind)-allfld(i,j-1,gp_ind))/(gravit*geo%dlat)
       ENDDO
     ENDDO
   ENDIF
 ENDIF

 !
 ! Find appropriate atmospheric fields
 !

 key%ttt = 109

 DO i=geo%nlev,1,-1

    key%lll = i

    IF ( do_t ) THEN
       IF ( .NOT. ALLOCATED(t)) ALLOCATE(t(geo%nlon,geo%nlat,geo%nlev))
       IF ( input_is_ecmwf ) THEN
          key%ppp = 130
       ELSE
          key%ppp = 011
       ENDIF
       CALL soft_check_key(key,readkey,nreadkey)
       IF ( key%pos == -1 ) THEN
          CALL print_gribkey('Missing:',key)
          t(:,:,i) = misval
       ENDIF
       t(:,:,i) = allfld(:,:,key%pos)
    ENDIF

    IF ( do_q ) THEN
       IF ( .NOT. ALLOCATED(q)) ALLOCATE(q(geo%nlon,geo%nlat,geo%nlev))
       IF ( input_is_ecmwf ) THEN
          key%ppp = 133
       ELSE
          key%ppp = 051
       ENDIF
       CALL soft_check_key(key,readkey,nreadkey)
       IF ( key%pos == -1 ) THEN
          CALL print_gribkey('Missing:',key)
          q(:,:,i) = misval
       ELSE
          q(:,:,i) = allfld(:,:,key%pos)
       ENDIF
    ENDIF

    IF ( do_w ) THEN
      IF ( .NOT. ALLOCATED(w)) ALLOCATE(w(geo%nlon,geo%nlat,geo%nlev))
      IF (( i == geo%nlev ) .AND. ( printlev > 1 )) WRITE(*,*) 'Calculating w from vertical divergence'

      ! U
      u_ind=-1
      key%ppp = 33
      CALL soft_check_key(key,readkey,nreadkey)
      IF (key%pos /= -1 ) THEN
        u_ind=key%pos
      ENDIF

      ! V
      v_ind=-1
      key%ppp = 34
      CALL soft_check_key(key,readkey,nreadkey)
      IF (key%pos /= -1 ) THEN
        v_ind=key%pos
      ENDIF

      ! Vertical divergence
      vd_ind=-1
      key%ppp = 213
      CALL soft_check_key(key,readkey,nreadkey)
      IF (key%pos /= -1 ) THEN
        vd_ind=key%pos
      ENDIF

      ! Check if all fields are found
      IF (( u_ind /= -1 ) .AND. (v_ind /= -1) .AND. (vd_ind /= -1) .AND. (gp_ind /= -1) ) THEN

        ! convert "vertical divergence" ( -G(dw) ) to w
        IF ( i == geo%nlev ) THEN
          ! compute "surface" vertical velocity, w = u*dzdx + v*dzdy
          w1=allfld(:,:,u_ind)*dzdx(:,:) + allfld(:,:,v_ind)*dzdy(:,:)
        ENDIF
        w2=w1+allfld(:,:,vd_ind)/gravit
        w(:,:,i)=0.5_JPRB*(w1+w2)
        IF ( printlev > 2 ) THEN
          WRITE(*,*) 'w1 Level ',i,minval(w1(:,:)),maxval(w1(:,:)),sum(w1(:,:))/size(w1(:,:))
          WRITE(*,*) 'w2 Level ',i,minval(w2(:,:)),maxval(w2(:,:)),sum(w2(:,:))/size(w2(:,:))
        ENDIF
        IF ( printlev > 1 ) WRITE(*,*) '   Level ',i,minval(w(:,:,i)),maxval(w(:,:,i)),sum(w(:,:,i))/size(w(:,:,i))
        w1=w2

        ! Don't need working arrays anymore
        IF ( i == 1 ) THEN
          DEALLOCATE(dzdx)
          DEALLOCATE(dzdy)
          DEALLOCATE(w1)
          DEALLOCATE(w2)
        ENDIF
      ELSE
        w(:,:,i)=misval
      ENDIF
    ENDIF

    ! Extract the rest of the variables
    DO ii=1,npar
       key%ppp = parind(ii)
       CALL soft_check_key(key,readkey,nreadkey)
       IF ( key%pos == -1 ) THEN
          xx(:,:,i,parpos(key%ppp)) = misval
       ELSE
          xx(:,:,i,parpos(key%ppp)) = allfld(:,:,key%pos)
       ENDIF
    ENDDO
 ENDDO

 !
 ! Start the calculations
 !
 IF ( do_mslp .OR. do_p ) THEN

    ALLOCATE(ph(geo%nlon,geo%nlat,geo%nlev+1),   &
             pf(geo%nlon,geo%nlat,geo%nlev  ))

    ph(:,:,geo%nlev+1) = ps
    DO i=geo%nlev,1,-1
      ph(:,:,i) = ah(i) + bh(i) * ps
      pf(:,:,i) = af(i) + bf(i) * ps
    ENDDO

 ENDIF

 IF ( do_mslp ) THEN

    ALLOCATE(mslp(geo%nlon,geo%nlat))

    CALL pmslcom(ps,fis,t2m,mslp,                &
                 geo%nlon,geo%nlat)
    CALL mslphor(geo%nlon,geo%nlat,geo%nlev,     &
                 fis,pf,ph,t,q,mslp)

    allfld(:,:,mslp_ind) = mslp(:,:)

    DEALLOCATE(mslp)

 ENDIF

 IF ( do_rh .OR. do_td ) THEN

    !
    ! Calculate rh and td
    !

    CALL tabdef

    IF ( do_rh ) THEN
       ALLOCATE(rh(geo%nlon,geo%nlat,geo%nlev))
       CALL qtorh(q,rh,t,ps,af,bf,geo%nlon,geo%nlat,geo%nlev)
    ENDIF

    IF ( do_td ) THEN
       ALLOCATE(td(geo%nlon,geo%nlat,geo%nlev))
       CALL qtotd(q,td,ps,af,bf,geo%nlon,geo%nlat,geo%nlev)
    ENDIF
  
 ENDIF

 IF ( do_fi ) THEN 

    ALLOCATE(fi(geo%nlon,geo%nlat,geo%nlev+1))

    !
    ! Calculate geopotential and make sure the top is well defined
    !

    ALLOCATE(ahl(geo%nlev+1)) 
    ahl = ah
    ahl(1) = ah(2)/4._JPRB
    CALL gpocom(fis,ps,t,q,fi,ahl,bh,geo%nlon,geo%nlat,geo%nlev)
    DEALLOCATE(ahl)
 
 ENDIF

 IF ( do_fif ) THEN 

    ALLOCATE(fif(geo%nlon,geo%nlat,geo%nlev+1))
    fif(:,:,geo%nlev+1) = fi(:,:,geo%nlev+1)
    DO ii=geo%nlev,1,-1
       fif(:,:,ii) = 0.5 * (fi(:,:,ii) + fi(:,:,ii+1))
    ENDDO

 ENDIF

 IF ( do_shp ) THEN

    ALLOCATE(shp(geo%nlon,geo%nlat))

    !
    ! Correct pressure to station height
    !

    CALL shpcom(geo%nlon*geo%nlat,geo%nlev,      &
                sfis(1:geo%nlon),fis,t2m,ps,     &
                fif,pf,shp)

    ph(:,:,geo%nlev+1) = shp
    DO i=geo%nlev,1,-1
      ph(:,:,i) = ah(i) + bh(i) * shp
      pf(:,:,i) = af(i) + bf(i) * shp
    ENDDO

 ENDIF

 
 !
 ! Loop through all variables and interpolate 
 ! to pressure levels
 !

 IF ( do_z ) THEN
    ALLOCATE(  zindex(geo%nlon,geo%nlat,1),   &
             zweights(geo%nlon,geo%nlat,1))
 ENDIF

 DO i=1,nreadkey

    LEVEL_TYPE : IF ( readkey(i)%ttt == 125 ) THEN

       !
       ! Do the z interpolations
       ! readkey(i)%lll is in cm
       !

       IF ( .NOT. ALLOCATED(fif) ) THEN
          ALLOCATE(fif(geo%nlon,geo%nlat,geo%nlev+1))
          fif(:,:,geo%nlev+1) = fi(:,:,geo%nlev+1)
          DO ii=geo%nlev,1,-1
             fif(:,:,ii) = 0.5_jprb * (fi(:,:,ii) + fi(:,:,ii+1))
          ENDDO
       ENDIF

       zh = 0.01_jprb*readkey(i)%lll*gravit
       
       SELECT CASE(readkey(i)%ppp)
       CASE(006)
          ! Half level variables
          CALL get_zweights(geo%nlon,geo%nlat,geo%nlev+1,    &
                            fi,zh,1,                         &
                            zweights,zindex,vint_z_order)
       CASE DEFAULT
          ! Full level variables
          CALL get_zweights(geo%nlon,geo%nlat,geo%nlev+1,    &
                            fif,zh,1,                        &
                            zweights,zindex,vint_z_order)
       END SELECT
       
       SELECT CASE(readkey(i)%ppp)
       CASE(001)
          ALLOCATE(fwork(geo%nlon,geo%nlat,geo%nlev+1))
          fwork(:,:,1:geo%nlev) = pf
          IF ( do_shp ) THEN
             fwork(:,:,geo%nlev+1) = shp
          ELSE
             fwork(:,:,geo%nlev+1) = ps
          ENDIF
          CALL zint(geo%nlon,geo%nlat,geo%nlev+1,    &
                    zweights,zindex,1,               &
                    fwork,allfld(:,:,i))
          DEALLOCATE(fwork)
       CASE(006)
          CALL zint(geo%nlon,geo%nlat,geo%nlev+1,    &
                    zweights,zindex,1,               &
                    fi,allfld(:,:,i))
          allfld(:,:,i)=(allfld(:,:,i)-fis(:,:))
       CASE(008)
          CALL zint(geo%nlon,geo%nlat,geo%nlev+1,    &
                    zweights,zindex,1,               &
                    fif,allfld(:,:,i))
          allfld(:,:,i)=(allfld(:,:,i)-fis(:,:))/gravit
       CASE(011)
          ALLOCATE(fwork(geo%nlon,geo%nlat,geo%nlev+1))
          fwork(:,:,1:geo%nlev) = t
          fwork(:,:,geo%nlev+1) = t2m
          CALL zint(geo%nlon,geo%nlat,geo%nlev+1,    &
                    zweights,zindex,1,               &
                    fwork,allfld(:,:,i))
          DEALLOCATE(fwork)
       CASE(017)
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    td,allfld(:,:,i))
       CASE(040)
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    w,allfld(:,:,i))
       CASE(051)
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    q,allfld(:,:,i))
       CASE(052)
          CALL zint(geo%nlon,geo%nlat,geo%nlev,      &
                    zweights,zindex,1,               &
                    rh,allfld(:,:,i))
       CASE DEFAULT

          IF ( parpos(readkey(i)%ppp ) == -1 ) THEN
             allfld(:,:,i) = misval
          ELSE
             CALL zint(geo%nlon,geo%nlat,geo%nlev,    &
                    zweights,zindex,1,                &
                    xx(:,:,:,parpos(readkey(i)%ppp)), &
                    allfld(:,:,i))
          ENDIF

       END SELECT

    ELSEIF ( readkey(i)%ttt == 109 ) THEN

       SELECT CASE(readkey(i)%ppp)
       CASE(001)
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%lll ) allfld(:,:,i) = pf(:,:,ii)
             ENDDO
          ENDIF
       CASE(006)
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%lll ) allfld(:,:,i) = fif(:,:,ii)
             ENDDO
          ENDIF
       CASE(008)
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%lll ) allfld(:,:,i) = &
                (fif(:,:,ii) - fis(:,:)) / gravit
             ENDDO
          ENDIF
       CASE(017)
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%lll ) allfld(:,:,i) = td(:,:,ii)
             ENDDO
          ENDIF
       CASE(040)
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%lll ) allfld(:,:,i) = w(:,:,ii)
             ENDDO
          ENDIF
       CASE(051)
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%lll ) allfld(:,:,i) = q(:,:,ii)
             ENDDO
          ENDIF
       CASE(052)
          IF (readkey(i)%pos == -1 ) THEN
             DO ii=1,geo%nlev
                IF ( ii == readkey(i)%lll ) allfld(:,:,i) = rh(:,:,ii)
             ENDDO
          ENDIF
       END SELECT

    ELSEIF ( readkey(i)%ttt == 100 ) THEN

    !
    ! Do not reinterpolate variables found in file
    !
    IF ( readkey(i)%pos /= -1  ) CYCLE

    SELECT CASE(readkey(i)%ppp)

    CASE(001)
       CALL xpint(ps,pf,geo%nlon,geo%nlat,geo%nlev,    &
                  100._jprb*readkey(i)%lll,            &
                  allfld(:,:,i),1.0_jprb,af,bf)

    CASE(006,007)

       !
       ! Calculate geopotential and make sure the top is well defined
       !
       ALLOCATE(ahl(geo%nlev+1))
       ahl = ah
       ahl(1) = ah(2)/4._JPRB
       CALL fipint(fi,ps,fis,t2m,                      &
                   geo%nlon,geo%nlat,geo%nlev,         &
                   100._jprb*readkey(i)%lll,           &
                   allfld(:,:,i),ahl,bh)

       ! Geopotential height
       SELECT CASE(readkey(i)%ppp)
         CASE(007)
           allfld(:,:,i)=allfld(:,:,i)/gravit
       END SELECT
       DEALLOCATE(ahl)
 
    CASE(011)

       CALL tpint(t,ps,t2m,fis,                        &
                  geo%nlon,geo%nlat,geo%nlev,          &
                  100._jprb*readkey(i)%lll,            &
                  allfld(:,:,i),af,bf)
 
    CASE(017)

       CALL xpint(ps,td,geo%nlon,geo%nlat,geo%nlev,    &
                  100._jprb*readkey(i)%lll,            &
                  allfld(:,:,i),1.0_jprb,af,bf)

    CASE(040)
       CALL xpint(ps,w,geo%nlon,geo%nlat,geo%nlev,     &
                  100._jprb*readkey(i)%lll,            &
                  allfld(:,:,i),1.0_jprb,af,bf)

    CASE(051)

       CALL xpint(ps,q,geo%nlon,geo%nlat,geo%nlev,     &
                  100._jprb*readkey(i)%lll,            &
                  allfld(:,:,i),1.0_jprb,af,bf)
 
    CASE(052)

       CALL xpint(ps,rh,geo%nlon,geo%nlat,geo%nlev,    &
                  100._jprb*readkey(i)%lll,            &
                  allfld(:,:,i),1.0_jprb,af,bf)
 
    CASE DEFAULT

       ! All other variables
       CALL xpint(ps,xx(:,:,:,parpos(readkey(i)%ppp)), &
                  geo%nlon,geo%nlat,geo%nlev,          &
                  100._jprb*readkey(i)%lll,            &
                  allfld(:,:,i),1.0_jprb,af,bf)
 
    END SELECT

    ENDIF LEVEL_TYPE

 ENDDO

 !
 ! Clear memory
 !

 IF (ALLOCATED(q)   ) DEALLOCATE(q)
 IF (ALLOCATED(t)   ) DEALLOCATE(t)
 IF (ALLOCATED(w)   ) DEALLOCATE(w)
 IF (ALLOCATED(ph)  ) DEALLOCATE(ph)
 IF (ALLOCATED(pf)  ) DEALLOCATE(pf)
 IF (ALLOCATED(rh)  ) DEALLOCATE(rh)
 IF (ALLOCATED(td)  ) DEALLOCATE(td)
 IF (ALLOCATED(fi)  ) DEALLOCATE(fi)
 IF (ALLOCATED(ps)  ) DEALLOCATE(ps)
 IF (ALLOCATED(xx)  ) DEALLOCATE(xx)
 IF (ALLOCATED(shp) ) DEALLOCATE(shp)
 IF (ALLOCATED(fis) ) DEALLOCATE(fis)
 IF (ALLOCATED(fif) ) DEALLOCATE(fif)
 IF (ALLOCATED(t2m) ) DEALLOCATE(t2m)
 IF (ALLOCATED(zindex) ) DEALLOCATE(zindex)
 IF (ALLOCATED(zweights) ) DEALLOCATE(zweights)

 RETURN

END SUBROUTINE postp_pressure_level
