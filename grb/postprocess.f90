SUBROUTINE postprocess(nreadkey,npppkey,do_plev,allfld)
 
 ! 
 ! Post process variables from a HARMONIE model state file
 ! or a HIRLAM grib file. The identificaion of paramters are
 ! done throught their GRIB1 paramID.
 ! 
 ! Ulf Andrae, SMHI, Jan 2012
 !

 USE typez,            ONLY: gribkey
 USE konstants,        ONLY: radi,gconv,rd1
 USE glkind,           ONLY: jpim,jprb
 USE griblist,         ONLY: glist,soft_check_key,print_gribkey
 USE namelist_control, ONLY: readkey,outgeo,rmisval, &
                             printlev,iforce

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey,npppkey
 LOGICAL,            INTENT(INOUT) :: do_plev
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local variable

 INTEGER(KIND=jpim) :: ikey,i,j,u_ind,v_ind,nreadkey_orig

 TYPE(gribkey) :: inkey,climkey

 !------------------------------------------------------------------------------
 !        
 ! Loop over all postprocessing variables.
 ! I.e. the ones that have been defined in the pppkey.
 ! Restore the old nreadkey for usage further down
 !

 nreadkey_orig = nreadkey-npppkey

 DO j=nreadkey_orig+1,nreadkey

   IF (readkey(j)%pos == -1 ) THEN

     SELECT CASE(readkey(j)%ppp)

     CASE(61)

        IF ( readkey(j)%lll /= 0 ) THEN
           inkey = readkey(j)
           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 .AND. inkey%pos /= j) THEN
              allfld(:,:,j) = allfld(:,:,inkey%pos)
           ENDIF
           CYCLE
        ENDIF

        !
        ! AROME and ALARO
        ! Calculate total precipitation from 
        ! rain + snow + graupel + hail
        ! We add both convective and stratiform since ALARO
        ! splits the output
        !

        inkey%ppp = 061
        inkey%lll = 000
        inkey%ttt = 105
        CALL soft_check_key(inkey,readkey,nreadkey)
        ikey = inkey%pos
        allfld(:,:,ikey)=0._jprb

        ! Stratiform precipitation
        inkey%ppp = 062
        inkey%lll = 000
        inkey%ttt = 105
        CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)

        IF ( inkey%pos /= -1 ) THEN

           ! ALARO and AROME before cy36h1
           
           allfld(:,:,ikey) = allfld(:,:,inkey%pos) 

           ! Convective precipitation
           inkey%ppp = 063
           inkey%lll = 000
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Stratiform snow
           inkey%ppp = 079
           inkey%lll = 000
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Convective snow
           inkey%ppp = 078
           inkey%lll = 000
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Stratiform graupel
           inkey%ppp = 201
           inkey%lll = 000
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF
   
           ! Stratiform hail
           inkey%ppp = 204
           inkey%lll = 000
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

        ELSE

           !
           ! AROME cy36h1 and forward
           ! Calculate total precipitation from
           ! rain + snow + graupel
           !

           IF ( printlev > 1 ) WRITE(6,*) ' Calculate total precip. from rain+snow+graupel for AROME '

           ! Accumulated rain
           inkey%ppp = 061
           inkey%lll = 457
           inkey%ttt = 105 
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated snow
           inkey%ppp = 062
           inkey%lll = 457
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated graupel
           inkey%ppp = 063
           inkey%lll = 457
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated hail
           inkey%ppp = 064
           inkey%lll = 457
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF


        ENDIF

     CASE(65)

        IF ( readkey(j)%lll /= 0 ) THEN
           inkey = readkey(j)
           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 .AND. inkey%pos /= j) THEN
              allfld(:,:,j) = allfld(:,:,inkey%pos)
           ENDIF
           CYCLE
        ENDIF

        !
        ! ALARO
        ! Calculate total snow precipitation from 
        ! snow + graupel + hail
        ! We add both convective and stratiform since ALARO
        ! splits the output
        !

        inkey%ppp = 065
        inkey%lll = 000
        inkey%ttt = 105
        CALL soft_check_key(inkey,readkey,nreadkey)
        ikey = inkey%pos
        allfld(:,:,ikey)=0._jprb

        inkey%ppp = 079
        inkey%lll = 000
        inkey%ttt = 105
        CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)

        IF ( inkey%pos /= -1 ) THEN

           ! ALARO and AROME before cy36h1

           allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)

           ! Accumulated snow
           inkey%ppp = 078
           inkey%lll = 000
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated graupel
           inkey%ppp = 201
           inkey%lll = 000
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF
   
           ! Accumulated hail
           inkey%ppp = 204
           inkey%lll = 000
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

        ELSE
   
           !
           ! AROME cy36h1 and forward(?)
           ! Calculate total snow from
           ! snow + graupel + hail
           !

           ! Accumulated snow
           inkey%ppp = 062
           inkey%lll = 457
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated graupel
           inkey%ppp = 063
           inkey%lll = 457
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

           ! Accumulated hail
           inkey%ppp = 064
           inkey%lll = 457
           inkey%ttt = 105
           CALL soft_check_key(inkey,readkey(1:nreadkey_orig),nreadkey_orig)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,ikey) = allfld(:,:,ikey) + allfld(:,:,inkey%pos)
           ENDIF

        ENDIF

     CASE(66)

        !
        ! Snow depth
        ! Rescale kg/m2 -> m3/m3
        !

        inkey = readkey(j)
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 ) THEN
           allfld(:,:,inkey%pos)  = allfld(:,:,inkey%pos) / gconv
           allfld(:,:,j) = allfld(:,:,inkey%pos)
           IF (printlev > 1 ) CALL print_gribkey('Rescale:',inkey)
        ENDIF

     CASE(86,193)

        !
        ! Rescale the surface soil wetness and ice
        ! Scale kg/m2 -> m3/m3
        !
        !

        inkey = readkey(j)

        IF ( inkey%lll == 000 ) THEN

           !
           ! Upper layer water and ice
           !
           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 ) THEN
              allfld(:,:,inkey%pos)  = allfld(:,:,inkey%pos) /(rd1 * gconv)
              allfld(:,:,j) = allfld(:,:,inkey%pos)
              IF (printlev > 1 ) CALL print_gribkey('Rescale:',inkey)
           ENDIF

        ELSE IF ( inkey%lll == 999 ) THEN

           !
           ! Bottom layer water and ice
           !
           ! First find the soil depth
           climkey%ppp = 237
           climkey%lll = 000
           climkey%ttt = 105
           CALL soft_check_key(climkey,readkey(1:nreadkey),nreadkey)
          
           IF ( climkey%pos /= -1 ) THEN
             CALL soft_check_key(inkey,readkey,nreadkey)
             IF ( inkey%pos /= -1 ) THEN
                allfld(:,:,inkey%pos)  = allfld(:,:,inkey%pos) /( allfld(:,:,climkey%pos) * gconv)
                allfld(:,:,j) = allfld(:,:,inkey%pos)
                IF (printlev > 1 ) CALL print_gribkey('Rescale:',inkey)
             ENDIF
           ELSE
             CALL print_gribkey('Missing:',climkey)
           ENDIF

        ENDIF

     CASE(131:134)

        !
        ! Create pseudo satellite variables
        !

        CALL pre_pseudo_sat(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(235:236)

        !
        ! Calculate cloud base or cloud top
        !
        CALL cloud_base_top(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE(77)

        !
        ! Calculate mask of significant cloud amount
        !

        CALL cloud_base_top(j,nreadkey,readkey(1:nreadkey),outgeo,allfld)

     CASE DEFAULT

        !
        ! If nothing special requested for this variable
        ! copy from a previous position. This allows us to extract 
        ! a subset of data from a file using pppkey only
        ! with lwrite_pponly = T
        !

        inkey = readkey(j)
        CALL soft_check_key(inkey,readkey,nreadkey)
        IF ( inkey%pos /= -1 .AND. inkey%pos /= j) THEN
           allfld(:,:,j) = allfld(:,:,inkey%pos)
        ENDIF
   
     END SELECT

     !
     ! Interpolate to pressure or z levels
     ! We loop over all variables inside
     ! the routine so this has to be called 
     ! only once
     !

     IF (  do_plev ) THEN

         CALL postp_pressure_level(nreadkey,readkey(1:nreadkey),   &
                                   outgeo,                         &
                                   glist%ahalf,glist%bhalf,        &
                                   glist%afull,glist%bfull,        &
                                   allfld)
         do_plev = .FALSE.

     ENDIF

      IF ( readkey(j)%ppp == 220 .AND.   &
           readkey(j)%lll == 1   .AND.   &
           readkey(j)%ttt == 109      ) THEN

           !
           ! Create log(ps)
           !

           inkey%ppp = 001
           inkey%lll = 000
           inkey%ttt = 105

           CALL soft_check_key(inkey,readkey,nreadkey)
           IF ( inkey%pos /= -1 ) allfld(:,:,j) = LOG(allfld(:,:,inkey%pos))

     ENDIF

     !
     ! Wind speed or direction
     !

     IF ( readkey(j)%ppp == 32 .OR. readkey(j)%ppp == 31 ) THEN
        inkey%ppp = 33
        inkey%lll = readkey(j)%lll
        inkey%ttt = readkey(j)%ttt
        CALL soft_check_key(inkey,readkey,nreadkey)
        u_ind=inkey%pos
        if (printlev > 1) PRINT *,' u_ind  ',u_ind

        inkey%ppp = 34
        inkey%lll = readkey(j)%lll
        inkey%ttt = readkey(j)%ttt
        CALL soft_check_key(inkey,readkey,nreadkey)
        v_ind=inkey%pos
        if (printlev > 1 ) PRINT *,' v_ind  ',v_ind
        IF ( u_ind /= -1 .AND. v_ind /= -1 ) THEN
           IF ( readkey(j)%ppp == 31 ) THEN
              allfld(:,:,j) = ATAN2(allfld(:,:,u_ind),allfld(:,:,v_ind))/radi + 180._jprb
           ELSE
              allfld(:,:,j) = SQRT(allfld(:,:,u_ind)**2 + allfld(:,:,v_ind)**2)
           END IF
        ELSE
           allfld(:,:,j) = rmisval
           WRITE(6,*)'Missing U or V for wind speed',u_ind,v_ind
        ENDIF

     END IF

     !
     ! Fill MUSC forcing fields by coupling them with
     ! their corresponding parameter
     !

     IF ( readkey(j)%name(5:8) == 'FORC' ) THEN
       READ(readkey(j)%name(9:11),'(I3.3)')i
       IF ( iforce(i) /= -1 ) THEN
         inkey = readkey(j)
         inkey%ppp = iforce(i)
         CALL soft_check_key(inkey,readkey,nreadkey)
         IF ( inkey%pos /= -1 ) allfld(:,:,j) = allfld(:,:,inkey%pos)
       ENDIF
     ENDIF

   ENDIF !  IF (readkey(j)%pos == -1 ) THEN

 ENDDO

 RETURN

END SUBROUTINE postprocess
