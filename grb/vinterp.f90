SUBROUTINE vinterp(npar_mlev,nreadkey,nlevin,readkey,intpgeo,   &
                   allfld,inafull,inbfull,fiout)

 ! 
 ! Interpolate model level fields vertically
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE namelist_control, ONLY : afull,bfull,mlevkey,mars_oro_param
 USE griblist,         ONLY : soft_check_key
 USE konstants,        ONLY : refpres

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),       INTENT(IN   ) :: npar_mlev,nreadkey,nlevin
 TYPE(gribkey),            INTENT(INOUT) :: readkey(nreadkey)
 TYPE(geometry),           INTENT(INOUT) :: intpgeo
 REAL(KIND=jprb), TARGET,  INTENT(INOUT) :: allfld(intpgeo%nlon,intpgeo%nlat,nreadkey)
 REAL(KIND=jprb),          INTENT(IN   ) :: inafull(nlevin),inbfull(nlevin)
 REAL(KIND=jprb),          INTENT(INOUT) :: fiout(intpgeo%nlon,intpgeo%nlat)

 ! Local
 INTEGER(KIND=jpim) :: i,ii,ierr,nsca
 
 INTEGER(KIND=jpim), ALLOCATABLE :: intpm(:)

 REAL(KIND=jprb), POINTER ::               &
          fiin(:,:),		&
          psin(:,:),		&
           tin(:,:,:),		&
           qin(:,:,:),		&
           uin(:,:,:),		&
           vin(:,:,:)

 REAL(KIND=jprb), ALLOCATABLE ::           &
          psout(:,:),		&
           tout(:,:,:),	        &
           uout(:,:,:),	        &
           vout(:,:,:),	        &
           qout(:,:,:),	        &
     mlev_scain(:,:,:,:),       &
    mlev_scaout(:,:,:,:),       &
!
         psprel(:,:),		&
          fi500(:,:)

 TYPE(gribkey)  :: key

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
    WRITE(6,*)'Could no allocate enough memory in vinterp'
    CALL abort
 ENDIF

 !
 ! Set pointer to model level fields
 !

 key%name = '#'
 key%ttt  = 109
 key%lll  = 1

 key%ppp = 011
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 130
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) CALL ABORT
 ENDIF
 tin => allfld(:,:,key%pos:key%pos+nlevin-1)
   
 key%ppp = 033
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 131
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) CALL ABORT
 ENDIF
 uin => allfld(:,:,key%pos:key%pos+nlevin-1)
   
 key%ppp = 034
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 132
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) CALL ABORT
 ENDIF
 vin => allfld(:,:,key%pos:key%pos+nlevin-1)
   
 key%ppp = 051
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 133
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) CALL ABORT
 ENDIF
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

       key%ppp = mlevkey(ii)%ppp
       key%lll = 1
       key%ttt = 109
       CALL soft_check_key(key,readkey,nreadkey)

       IF ( mlevkey(ii)%intpm /= -1 ) THEN
          ! Copy for interpolation
                            i = i + 1
                     intpm(i) = mlevkey(ii)%intpm
          mlev_scain(:,:,:,i) = allfld(:,:,key%pos:key%pos + nlevin -1 )
       ENDIF

    ENDDO

 ENDIF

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
 ! Set pointer to surface pressure and orography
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

 psin =>  allfld(:,:,key%pos)

 ! Make sure pressure is not logarithmic
 IF ( MAXVAL(psin) < 100._jprb ) psin = EXP(psin)

 key%ppp = 006
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = mars_oro_param(1)
    key%lll = mars_oro_param(2)
    key%ttt = mars_oro_param(3)
    CALL soft_check_key(key,readkey,nreadkey)
 ENDIF
 IF (key%pos == -1 ) CALL ABORT

 fiin =>  allfld(:,:,key%pos)

 !
 ! Interpolate
 !

 CALL tabdef

 WRITE(6,*)'Interpolate between:',nlevin,'and',intpgeo%nlev,'levels'

 CALL etaeta_new(intpgeo%nlon*intpgeo%nlat,                             &
             intpgeo%nlon,intpgeo%nlat,nsca,                            &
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
 key%lll = 1

 key%ppp = 011
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 130
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) CALL ABORT
 ENDIF
 allfld(:,:,key%pos:key%pos + intpgeo%nlev - 1) = tout
   
 key%ppp = 033
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 131
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) CALL ABORT
 ENDIF
 allfld(:,:,key%pos:key%pos + intpgeo%nlev - 1) = uout
 
 key%ppp = 034
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 132
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) CALL ABORT
 ENDIF
 allfld(:,:,key%pos:key%pos + intpgeo%nlev - 1) = vout

 key%ppp = 051
 CALL soft_check_key(key,readkey,nreadkey)
 IF (key%pos == -1 ) THEN
    key%ppp = 133
    CALL soft_check_key(key,readkey,nreadkey)
    IF (key%pos == -1 ) CALL ABORT
 ENDIF
 allfld(:,:,key%pos:key%pos + intpgeo%nlev - 1) = qout
    
 !
 ! Copy model level scalars back
 !

 IF ( npar_mlev > 4 ) THEN

    i = 0    
    DO ii=5,npar_mlev

       key%ppp = mlevkey(ii)%ppp
       key%lll = 1
       key%ttt = 109
       CALL soft_check_key(key,readkey,nreadkey)

       IF ( mlevkey(ii)%intpm == -1 ) THEN
          ! Set constant
          allfld(:,:,key%pos:key%pos + intpgeo%nlev -1 ) = 0._jprb
       ELSE
          ! Copy for interpolation
          i = i + 1
          intpm(i) = mlevkey(ii)%intpm
          allfld(:,:,key%pos:key%pos + intpgeo%nlev -1 ) = mlev_scaout(:,:,:,i)
       ENDIF

    ENDDO

 ENDIF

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
    key%ppp = mars_oro_param(1)
    key%lll = mars_oro_param(2)
    key%ttt = mars_oro_param(3)
    CALL soft_check_key(key,readkey,nreadkey)
 ENDIF
 IF (key%pos == -1 ) CALL ABORT
 allfld(:,:,key%pos) = fiout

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
