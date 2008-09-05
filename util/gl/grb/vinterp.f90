SUBROUTINE vinterp(npar_mlev,nreadkey,nlevin,readkey,intpgeo,   &
                   allfld,inafull,inbfull,fiout)

 ! 
 ! Interpolate model level fields vertically
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE types
 USE namelist_control, ONLY : afull,bfull,lecmwf,laladin,mlevkey
 USE griblist,         ONLY : soft_check_key
 USE constants,        ONLY : refpres

 IMPLICIT NONE

 ! Input
 INTEGER,       INTENT(IN   ) :: npar_mlev,nreadkey,nlevin
 TYPE(gribkey), INTENT(INOUT) :: readkey(nreadkey)
 TYPE(geometry),INTENT(INOUT) :: intpgeo
 REAL,          INTENT(INOUT) :: allfld(intpgeo%nlon,intpgeo%nlat,nreadkey)
 REAL,          INTENT(IN   ) :: inafull(nlevin),inbfull(nlevin)
 REAL,          INTENT(INOUT) :: fiout(intpgeo%nlon,intpgeo%nlat)

 ! Local
 INTEGER :: i,ii,ierr,intpm(npar_mlev-4)

 REAL, ALLOCATABLE ::           &
          fiin(:,:),		&
          psin(:,:),		&
           tin(:,:,:),		&
           qin(:,:,:),		&
           uin(:,:,:),		&
           vin(:,:,:),		&
    mlev_scain(:,:,:,:),        &
!
          psout(:,:),		&
           tout(:,:,:),	        &
           uout(:,:,:),	        &
           vout(:,:,:),	        &
           qout(:,:,:),	        &
    mlev_scaout(:,:,:,:),       &
!
         psprel(:,:),		&
          fi500(:,:)

 TYPE(gribkey)  :: key

 ! ---------------------------------------------------------------------------

 ALLOCATE(fiin(intpgeo%nlon,intpgeo%nlat),		&
          psin(intpgeo%nlon,intpgeo%nlat),		&
           tin(intpgeo%nlon,intpgeo%nlat,nlevin),		&
           qin(intpgeo%nlon,intpgeo%nlat,nlevin),		&
           uin(intpgeo%nlon,intpgeo%nlat,nlevin),		&
           vin(intpgeo%nlon,intpgeo%nlat,nlevin),		&
    mlev_scain(intpgeo%nlon,intpgeo%nlat,nlevin,npar_mlev - 4),   &
         psout(intpgeo%nlon,intpgeo%nlat),		&
          tout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev),	&
          uout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev),	&
          vout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev),	&
          qout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev),	&
   mlev_scaout(intpgeo%nlon,intpgeo%nlat,intpgeo%nlev,npar_mlev - 4),     &
        psprel(intpgeo%nlon,intpgeo%nlat),		&
         fi500(intpgeo%nlon,intpgeo%nlat),STAT=ierr)

 IF ( ierr /= 0 ) THEN
    WRITE(6,*)'Could no allocate enough memory in vinterp'
    CALL abort
 ENDIF

 !
 ! Copy model level fields
 !

 key%ttt = 109
 DO i=1,nlevin

    key%lll = i

    key%ppp = 011
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) THEN
       key%ppp = 130
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT
    ENDIF
    tin(:,:,i) = allfld(:,:,key%pos)
   
    key%ppp = 033
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) THEN
       key%ppp = 131
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT
    ENDIF
    uin(:,:,i) = allfld(:,:,key%pos)
   
    key%ppp = 034
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) THEN
       key%ppp = 132
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT
    ENDIF
    vin(:,:,i) = allfld(:,:,key%pos)
   
    key%ppp = 051
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) THEN
       key%ppp = 133
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT
    ENDIF
    qin(:,:,i) = allfld(:,:,key%pos)

    ! Copy model level scalars
    IF ( npar_mlev > 4 ) THEN
       DO ii = nreadkey - npar_mlev + 5,nreadkey
          key%ppp = readkey(ii)%ppp
          CALL soft_check_key(key,readkey,nreadkey)
          mlev_scain(:,:,i,ii - ( nreadkey - npar_mlev + 4)) = allfld(:,:,key%pos)
       ENDDO
    ENDIF
   
 ENDDO

 IF ( npar_mlev > 4 ) intpm = mlevkey(5:npar_mlev)%intpm
 WRITE(6,*)
 WRITE(6,*)'Vertical interpolation methods'
 DO ii=1,npar_mlev
   SELECT CASE(mlevkey(ii)%intpm)
   CASE(-1)
     WRITE(6,*)'   Set constant par',mlevkey(ii)%ppp
   CASE(0)
     WRITE(6,*)'   Interpolate  par',mlevkey(ii)%ppp
   CASE(1)
     WRITE(6,*)'   Integrate    par',mlevkey(ii)%ppp
   CASE DEFAULT
     WRITE(6,*)'No such vertical interpolation option',mlevkey(ii)%intpm
     CALL abort
   END SELECT
 ENDDO
 WRITE(6,*)

 !
 ! Copy surface pressure and orography
 !

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
  
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 152
    key%lll = 001
    key%ttt = 109
    CALL soft_check_key(key,readkey,nreadkey)
 ENDIF
 IF (key%pos == -1 ) CALL ABORT

 ! ECMWF gives logarithm of pressure
 IF (lecmwf ) THEN
    psin = EXP(allfld(:,:,key%pos))
 ELSE
    psin =  allfld(:,:,key%pos)
 ENDIF

 key%ppp = 006
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 129
    key%lll = 001
    key%ttt = 109
    CALL soft_check_key(key,readkey,nreadkey)
 ENDIF
 IF (key%pos == -1 ) THEN
    key%ppp = 129
    key%lll = 000
    key%ttt = 001
    CALL soft_check_key(key,readkey,nreadkey)
 ENDIF
 IF (key%pos == -1 ) CALL ABORT
 fiin =  allfld(:,:,key%pos)

 !
 ! Interpolate
 !

 CALL tabdef

 WRITE(6,*)'Interpolate between:',nlevin,'and',intpgeo%nlev,'levels'

 CALL etaeta_new(intpgeo%nlon*intpgeo%nlat,                             &
             intpgeo%nlon,intpgeo%nlat,npar_mlev -4,                    &
             'A',refpres,.TRUE.,		                        &
             nlevin,inafull,inbfull,fiin,psin,	                        &
             tin,uin,vin,qin,	                                        &
             mlev_scain,	                                        &
             intpgeo%nlev,afull(1:intpgeo%nlev),bfull(1:intpgeo%nlev),  &
             fiout,psout,	                                        &
             tout,uout,vout,qout,	                                &
             mlev_scaout,		                                &
             psprel,fi500,.FALSE.,1,1,6,                                &
             intpm)

 !
 ! Copy interpolated model level fields back to
 ! main array
 !

 key%ttt = 109
 DO i=1,intpgeo%nlev

    key%lll = i

    key%ppp = 011
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) THEN
       key%ppp = 130
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT
    ENDIF
    allfld(:,:,key%pos) = tout(:,:,i)
   
    key%ppp = 033
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) THEN
       key%ppp = 131
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT
    ENDIF
    allfld(:,:,key%pos) = uout(:,:,i)
   
    key%ppp = 034
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) THEN
       key%ppp = 132
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT
    ENDIF
    allfld(:,:,key%pos) = vout(:,:,i)
   
    key%ppp = 051
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) THEN
       key%ppp = 133
       CALL soft_check_key(key,readkey,nreadkey)
       IF (key%pos == -1 ) CALL ABORT
    ENDIF
    allfld(:,:,key%pos) = qout(:,:,i)
    
    ! Copy model level scalars back
    IF ( npar_mlev > 4 ) THEN
       DO ii = nreadkey - npar_mlev + 5,nreadkey
          key%ppp = readkey(ii)%ppp
          CALL soft_check_key(key,readkey,nreadkey)
          allfld(:,:,key%pos) = mlev_scaout(:,:,i,ii - ( nreadkey - npar_mlev + 4))
       ENDDO
    ENDIF
   
 ENDDO

 !
 ! Copy surface pressure and orography
 !

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
  
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 152
    key%lll = 001
    key%ttt = 109
    CALL soft_check_key(key,readkey,nreadkey)
 ENDIF
 IF (key%pos == -1 ) CALL ABORT
 allfld(:,:,key%pos) = psout

 key%ppp = 006
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 129
    key%lll = 001
    key%ttt = 109
    CALL soft_check_key(key,readkey,nreadkey)
 ENDIF
 IF (key%pos == -1 ) THEN
    key%ppp = 129
    key%lll = 000
    key%ttt = 001
    CALL soft_check_key(key,readkey,nreadkey)
 ENDIF
 IF (key%pos == -1 ) CALL ABORT
 allfld(:,:,key%pos) = fiout

 ! Clear memory
 DEALLOCATE(fiin,      &
            psin,      &
             tin,      &
             qin,      &
             uin,      &
             vin,      &
      mlev_scain,      &
           psout,      &
            tout,      &
            uout,      &
            vout,      &
            qout,      &
     mlev_scaout,      &
          psprel,      &
           fi500)

RETURN

END SUBROUTINE vinterp
