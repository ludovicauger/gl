SUBROUTINE vinterp(npar_mlev,nreadkey,nlevin,readkey, &
                   intpgeo,allfld,                    &
                   outafull,outbfull,inafull,inbfull, &
                   fiout)

 ! 
 ! Interpolate model level fields vertically
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : grib_api_key,geometry
 USE namelist_control, ONLY : mlevkey,printlev,nplev,plev,lpert,ne2ealg, &
                              input_source,latmkey_only
 USE grib_api_list,    ONLY : soft_check_key,soft_check_key_name
 USE konstants,        ONLY : refpres,gravit

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),       INTENT(IN   ) :: npar_mlev,nreadkey,nlevin
 TYPE(grib_api_key),       INTENT(INOUT) :: readkey(nreadkey)
 TYPE(geometry),           INTENT(INOUT) :: intpgeo
 REAL(KIND=jprb), TARGET,  INTENT(INOUT) :: allfld(intpgeo%nlon,intpgeo%nlat,nreadkey)
 REAL(KIND=jprb),          INTENT(IN   ) :: inafull(nlevin),inbfull(nlevin)
 REAL(KIND=jprb),          INTENT(IN   ) :: outafull(intpgeo%nlev),outbfull(intpgeo%nlev)
 REAL(KIND=jprb),          INTENT(INOUT) :: fiout(intpgeo%nlon,intpgeo%nlat)

 ! Local
 INTEGER(KIND=jpim) :: i,ii,ierr,nsca,ii_ps,ii_geo
 
 INTEGER(KIND=jpim), ALLOCATABLE :: intpm(:)

 REAL(KIND=jprb), POINTER ::               &
          fiin(:,:),    &
          psin(:,:),    &
           tin(:,:,:),  &
           qin(:,:,:),  &
           uin(:,:,:),  &
           vin(:,:,:)

 REAL(KIND=jprb), ALLOCATABLE ::           &
          psout(:,:),  &
           tout(:,:,:),         &
           uout(:,:,:),         &
           vout(:,:,:),         &
           qout(:,:,:),         &
     mlev_scain(:,:,:,:),       &
    mlev_scaout(:,:,:,:),       &
!
         psprel(:,:),  &
          fi500(:,:)

 TYPE(grib_api_key)  :: key,fikey

 CHARACTER(LEN=20) :: clevtype

 ! ---------------------------------------------------------------------------

 ALLOCATE(                                              &
         psout(intpgeo%nlon,intpgeo%nlat),              &
          tout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev), &
          uout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev), &
          vout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev), &
          qout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev), &
        psprel(intpgeo%nlon,intpgeo%nlat),              &
         fi500(intpgeo%nlon,intpgeo%nlat),STAT=ierr)

 IF ( ierr /= 0 ) THEN
    WRITE(6,*)'Could not allocate enough memory in vinterp'
    CALL abort
 ENDIF

 IF ( nplev > 0 ) THEN
   clevtype = 'isobaricInhPa'
 ELSE
   clevtype = 'hybrid'
 ENDIF

 !
 ! Set pointer to the multi level fields
 !

 key=readkey(1)

 key%levtype = TRIM(clevtype)
 key%level   = 1

 key%shortname = 't'
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 tin => allfld(:,:,key%pos:key%pos+nlevin-1)

 key%shortname = 'u'
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 uin => allfld(:,:,key%pos:key%pos+nlevin-1)
   
 key%shortname = 'v'
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 vin => allfld(:,:,key%pos:key%pos+nlevin-1)
   
 key%shortname = 'q'
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 qin => allfld(:,:,key%pos:key%pos+nlevin-1)


 !
 ! Copy present model level scalars
 !

 i = 0    
 DO ii=5,npar_mlev
    IF ( mlevkey(ii)%intpm /= -1 ) i = i + 1
 ENDDO

 nsca = i

 ALLOCATE(intpm(nsca),                                              &
          mlev_scain(intpgeo%nlon,intpgeo%nlat,nlevin,nsca),        &
          mlev_scaout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev,nsca))

 IF ( npar_mlev > 4 ) THEN

    i = 0    
    DO ii=5,npar_mlev

       key%shortname = mlevkey(ii)%shortname
       key%pid       = mlevkey(ii)%pid
       key%level     = 1
       key%levtype   = TRIM(clevtype)
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT

       IF ( mlevkey(ii)%intpm /= -1 ) THEN
          ! Copy for interpolation
                            i = i + 1
                     intpm(i) = mlevkey(ii)%intpm
          mlev_scain(:,:,:,i) = allfld(:,:,key%pos:key%pos + nlevin -1 )
          IF ( printlev > 1 ) THEN
           WRITE(6,*)key%shortname,mlevkey(ii)%faname,key%pos,key%pos + nlevin -1
           WRITE(6,*)' range:',MINVAL(mlev_scain(:,:,:,i)),' - ', &
                               MAXVAL(mlev_scain(:,:,:,i))
          ENDIF
       ENDIF

    ENDDO

 ENDIF

 WRITE(6,*)
 WRITE(6,*)'Vertical interpolation methods'
 DO ii=1,npar_mlev
   SELECT CASE(mlevkey(ii)%intpm)
   CASE(-1)
     WRITE(6,*)'   Set constant par ',mlevkey(ii)%faname
   CASE(0)
     WRITE(6,*)'   Interpolate  par ',mlevkey(ii)%faname
   CASE(1)
     WRITE(6,*)'   Integrate    par ',mlevkey(ii)%faname
   CASE DEFAULT
     WRITE(6,*)'No such vertical interpolation option',mlevkey(ii)%intpm
     CALL abort
   END SELECT
 ENDDO
 WRITE(6,*)

 !
 ! Set pointer to surface pressure and orography
 !

 key%faname= 'SURFPRESSION'
  
 CALL soft_check_key_name(key,readkey,nreadkey,.TRUE.)

 psin =>  allfld(:,:,key%pos)
 ii_ps = key%pos

 ! Make sure pressure is not logarithmic
 IF ( MAXVAL(psin) < 100._jprb ) psin = EXP(psin)

 fikey=key
 fikey%faname = 'SPECSURFGEOPOTEN'
 CALL soft_check_key_name(fikey,readkey,nreadkey,.TRUE.)

 fiin =>  allfld(:,:,fikey%pos)
 ii_geo = fikey%pos

 ! Pau: This below is completely erroneus in gSREPS MFPL...
 ! Scale orography if necessary
 !SELECT CASE(TRIM(input_source))
 ! CASE('parp')
 !  fiin = fiin * gravit
 !END SELECT

 !
 ! Interpolate
 !

 CALL tabdef

 !
 ! In case of perturbed fields, make a special check on specific humidity
 !
 IF (lpert) THEN
    WRITE(6,*)'Control of specific humidity perturbations'
    CALL limit_rh(intpgeo%nlon,intpgeo%nlat,nlevin, &
         inafull,inbfull,psin,tin,qin)
 ENDIF

 WRITE(6,*)'Interpolate between:',nlevin,'and',intpgeo%nlev,'levels'

 if (ne2ealg == 1) then
    write(6,*) 'Using etaeta algorithm: 1 ("new")'
    CALL etaeta_new(intpgeo%nlon*intpgeo%nlat,            &
             intpgeo%nlon,intpgeo%nlat,nsca,              &
             'A',refpres,.TRUE.,                          &
             nlevin,inafull,inbfull,fiin,psin,            &
             tin,uin,vin,qin,                             &
             mlev_scain,                                  &
             intpgeo%nlev,                                &
             outafull,outbfull,                           &
             fiout,psout,                                 &
             tout,uout,vout,qout,                         &
             mlev_scaout,                                 &
             psprel,fi500,.FALSE.,1,1,6,                  &
             intpm)
 elseif (ne2ealg == 2) then
    write(6,*) 'Using etaeta algorithm: 2 ("pvs")'
#ifdef ALADIN
    CALL etaeta_pvs(intpgeo%nlon,intpgeo%nlat,nsca,       &
             intpgeo%dlon,intpgeo%dlat,                   &
             nlevin,inafull,inbfull,fiin,psin,            &
             tin,uin,vin,qin,mlev_scain,                  &
             intpgeo%nlev,outafull,outbfull,              &
             fiout,psout,tout,uout,vout,qout,mlev_scaout, &
             (printlev>1),intpgeo%nlon/2,intpgeo%nlat/2,6)
#endif
 else
    write(6,*) 'Bad eta2eta algorithm number: ', ne2ealg
    CALL abort
 endif
 !
 ! Copy interpolated model level fields back to
 ! main array
 !

 key%levtype = TRIM(clevtype)
 key%level   = 1
 key%tri     = readkey(ii_ps)%tri

 key%shortname = 't'
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 allfld(:,:,key%pos:key%pos + intpgeo%nlev - 1) = tout
   
 key%shortname = 'u'
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 allfld(:,:,key%pos:key%pos + intpgeo%nlev - 1) = uout
 
 key%shortname = 'v'
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 allfld(:,:,key%pos:key%pos + intpgeo%nlev - 1) = vout

 key%shortname = 'q'
 CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
 allfld(:,:,key%pos:key%pos + intpgeo%nlev - 1) = qout
    
 !
 ! Copy model level scalars back
 !

 IF ( npar_mlev > 4 ) THEN

    i = 0    
    DO ii=5,npar_mlev

       key%shortname = mlevkey(ii)%shortname
       key%pid       = mlevkey(ii)%pid
       key%level     = 1
       key%levtype   = TRIM(clevtype)
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT

       IF ( mlevkey(ii)%intpm == -1 ) THEN
          ! Set constant
          allfld(:,:,key%pos:key%pos + intpgeo%nlev -1 ) = 0._jprb
       ELSE
          ! Copy for interpolation
          i = i + 1
          IF ( printlev > 1 ) THEN
           WRITE(6,*)key%shortname,mlevkey(ii)%faname,key%pos,key%pos + intpgeo%nlev -1
           WRITE(6,*)' range:',MINVAL(mlev_scaout(:,:,:,i)),' - ', &
                               MAXVAL(mlev_scaout(:,:,:,i))
          ENDIF
          intpm(i) = mlevkey(ii)%intpm
          allfld(:,:,key%pos:key%pos + intpgeo%nlev -1 ) = mlev_scaout(:,:,:,i)
       ENDIF

    ENDDO

 ENDIF

 !
 ! Copy surface pressure and orography
 !

 allfld(:,:,ii_ps ) = psout
 allfld(:,:,ii_geo) = fiout

 ! Clear memory
 NULLIFY(              &
            fiin,      &
            psin,      &
             tin,      &
             qin,      &
             uin,      &
             vin)

 DEALLOCATE(intpm,     &
           psout,      &
            tout,      &
            uout,      &
            vout,      &
            qout,      &
      mlev_scain,      &
     mlev_scaout,      &
          psprel,      &
           fi500)

RETURN

END SUBROUTINE vinterp
