SUBROUTINE intp_ecmwf_surface(lunit,nreadkey,order,        &
                              npar_surf,npar_surf_clim,    &
                              lwrap,lswiconv,              &
                              filegeo,ingeo,intpgeo,outgeo,&
                              hgt,readkey,allfld)

 !
 ! Interpolate and translate ECMWF TESSEL surface scheme to 
 ! ALADIN 2L ISBA
 !
 ! Ulf Andrae, SMHI, 2010
 !

 ! Modules

 USE glkind,    ONLY : jpim,jprb
 USE typez,     ONLY : geometry,gribkey
 USE konstants, ONLY : gconv,rd1
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate,        &
                       int_print,clear_interpol,missing_data
 USE griblist,  ONLY : soft_check_key,glist,soft_check_key_name,        &
                       mclass,mexp,mstream,mtype,                       &
                       print_gribkey
 USE sections,  ONLY : isec1
 USE mars

 IMPLICIT NONE

 ! Parameters
 REAL(KIND=jprb), PARAMETER :: hgt_lim = 200._jprb         ! Maximum height difference for SST search in (gpm)

 LOGICAL,         PARAMETER :: fill_all = .TRUE.


 ! Input

 INTEGER(KIND=jpim),      INTENT(IN   ) :: lunit,nreadkey,order,     &
                                           npar_surf,npar_surf_clim
 LOGICAL,                 INTENT(IN   ) :: lwrap,lswiconv
 TYPE(geometry) ,         INTENT(IN   ) :: filegeo,ingeo,intpgeo,outgeo
 TYPE(gribkey),           INTENT(INOUT) :: readkey(1:nreadkey)
 REAL(KIND=jprb),         INTENT(IN   ) :: hgt(outgeo%nlon,outgeo%nlat)
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: i,j,k,lsm_pos,nradius,           &
                       iii(intpgeo%nlon,intpgeo%nlat),  &
                       lst_pos,sst_pos,slt_pos,         &
                       swvl1_pos,swvl2_pos,clay_pos


 REAL(KIND=jprb), ALLOCATABLE ::        &
                       oldfld(:,:),     &
                      fullfld(:,:),     &
                        inswi(:,:),     &
                       outswi(:,:),     &
                          lsm(:,:),     &
                          lst(:,:),     &
                          slt(:,:),     &
                          sst(:,:)

 LOGICAL :: still_fill,lsm_available,sst_is_not_lsm,sst_found

 LOGICAL, ALLOCATABLE :: llsm(:,:),     &
                       outlsm(:,:),     &
                        mask1(:,:),     &
                        mask2(:,:)

 CHARACTER(LEN=10) :: cmclass,cmstream,cmtype


 TYPE(gribkey) :: key,climkey

 !----------------------------------------------------------------------

 ! ALlocate
 ALLOCATE(fullfld(ingeo%nlon,ingeo%nlat),     &
              lsm(ingeo%nlon,ingeo%nlat),     &
             llsm(ingeo%nlon,ingeo%nlat),     &
              slt(ingeo%nlon,ingeo%nlat),     &
              lst(intpgeo%nlon,intpgeo%nlat), &
              sst(intpgeo%nlon,intpgeo%nlat), &
           oldfld(intpgeo%nlon,intpgeo%nlat), &
           outlsm(intpgeo%nlon,intpgeo%nlat), &
            mask1(intpgeo%nlon,intpgeo%nlat), &
            mask2(intpgeo%nlon,intpgeo%nlat))


 lst_pos = -1 

 key = readkey(1)

 !
 ! Find ALADIN lsm and clay
 !

 key%name='SURFIND.TERREMER'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) THEN
   WRITE(6,*)'Could not find lsm'
   CALL abort
 ENDIF
 lsm_pos = key%pos

 ! Translate lsm to logical mask
 outlsm = ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) >= 0.5_jprb ) 

 key%name = 'SURFPROP.ARGILE'
 CALL soft_check_key_name(key, readkey(1:nreadkey), nreadkey)
 IF (key%pos == -1 ) THEN
   WRITE(6,*)'Could not find clay'
   CALL abort
 ENDIF
 clay_pos = key%pos


 !
 ! Read the ECMWF Soil Texture Type field
 !

 key%name = '#'
 key%ppp  = 043
 key%lll  = 000
 key%ttt  = 001
 CALL soft_check_key(key,glist%key,glist%nkey)
 CALL gread(lunit,filegeo%nlon,filegeo%nlat,key, &
            slt(1:filegeo%nlon,1:filegeo%nlat))

 IF (lswiconv .AND. key%pos == -1 ) THEN
    write(6,*)'Soil Texture Type field not found: Soil Moisture conversion ', &
   &          'via Soil Wetness Index cannot proceed.'
    write(6,*)'Add " LSWICONV=.FALSE." to the naminterp namelist ',      &
   &          'in script gl_bd to turn the conversion off.'
    CALL abort
 ENDIF

 IF ( lwrap ) THEN
    slt(2:filegeo%nlon+1,:) = slt(1:filegeo%nlon  ,:)
    slt(1               ,:) = slt(  filegeo%nlon+1,:)
    slt(ingeo%nlon      ,:) = slt(2               ,:)
 ENDIF
 slt_pos = key%pos


 !
 ! Read the ECMWF SST field and use it as LSM
 ! Since LSM and SST from MARS are not consistent
 ! This only works if it is of MARS type an !
 !

 sst_is_not_lsm = .FALSE.
 sst_found      = .FALSE.
 key%name = '#'
 key%ppp  = 034
 key%lll  = 000
 key%ttt  = 001
 CALL soft_check_key(key,glist%key,glist%nkey)
 CALL gread(lunit,filegeo%nlon,filegeo%nlat,key, &
            lsm(1:filegeo%nlon,1:filegeo%nlat))

 IF (key%pos /= -1 ) THEN

    ! We have found the field
    sst_found = .TRUE.

    ! Store the data and use it for the sst interpolation
    fullfld(1:filegeo%nlon,1:filegeo%nlat) = lsm
    IF ( lwrap ) THEN
       fullfld(2:filegeo%nlon+1,:) = fullfld(1:filegeo%nlon  ,:)
       fullfld(1               ,:) = fullfld(  filegeo%nlon+1,:)
       fullfld(ingeo%nlon      ,:) = fullfld(2               ,:)
    ENDIF

    ! Check if this is really of TYPE=an
    mclass   = isec1(38)
    mtype    = isec1(39)
    mstream  = isec1(40)
    mexp     = TRANSFER(isec1(41),mexp)

    CALL check_stream(cmstream,mstream)
    CALL check_class(cmclass,mclass)
    CALL check_type(cmtype,mtype)

    IF ( TRIM(cmtype) /= 'an' ) THEN
   
       WRITE(6,*)
       WRITE(6,*)'Warning SST field cannot be used as LSM'
       WRITE(6,*)'No LSM checks are done'
       WRITE(6,*)'class  : ',TRIM(cmclass )
       WRITE(6,*)'type   : ',TRIM(cmtype  )
       WRITE(6,*)'stream : ',TRIM(cmstream)
       WRITE(6,*)'exp    : ',TRIM(mexp    )
       WRITE(6,*)

       sst_is_not_lsm = .TRUE.

    ELSE

      ! This is SST from an analysis, lets translate it
      ! to 1.0 for land and 0.0 for sea
      WHERE(lsm > 1.0_jprb ) 
        lsm = 0.0_jprb
      ELSEWHERE
        lsm = 1.0_jprb
      ENDWHERE
      lsm_available = .TRUE.

    ENDIF

 ELSE
    ! SST is not found 
    sst_is_not_lsm = .TRUE.
    sst_found = .FALSE.
 ENDIF


 IF ( sst_is_not_lsm ) THEN

   ! Try to read the real LSM
   key%name = '#'
   key%ppp  = 172
   key%lll  = 000
   key%ttt  = 001
   CALL soft_check_key(key,glist%key,glist%nkey)
   CALL gread(lunit,filegeo%nlon,filegeo%nlat,key, &
              lsm(1:filegeo%nlon,1:filegeo%nlat))

   IF (key%pos == -1 ) lsm_available = .FALSE.

 ENDIF

 IF ( lwrap ) THEN
    lsm(2:filegeo%nlon+1,:) = lsm(1:filegeo%nlon  ,:)
    lsm(1               ,:) = lsm(  filegeo%nlon+1,:)
    lsm(ingeo%nlon      ,:) = lsm(2               ,:)
 ENDIF

 ! Make sure we only use the lsm if the input grid and the output grid
 ! agrees if this is any land or not.

 lsm_available = ( lsm_available .AND. .NOT.                               &
                   ( ( ALL(lsm >= 0.5_jprb) .AND. ANY(.NOT.outlsm) ) .OR.  &
                     ( ALL(lsm <  0.5_jprb) .AND. ANY(     outlsm) ) )  )

 WRITE(6,*)'LSM_AVAILABLE IS',lsm_available


 ! Setup first set of interpolation weights for SST
 IF ( lsm_available ) THEN
   llsm = ( lsm < 0.5_jprb )
 ELSE
   ! No lsm is used
   llsm = .TRUE.
 ENDIF

 CALL clear_interpol
 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(order,intpgeo,ingeo,llsm)

 IF ( lsm_available ) THEN

   IF ( .NOT. sst_found ) THEN
      WRITE(6,*)'SST not found'
      CALL abort
   ENDIF
   !
   ! Interpolate ECMWF sst to sea points
   !

   sst = missing_data
   CALL interpolate(order,                     &
            ingeo%nlon, ingeo%nlat,fullfld,    &
           intpgeo%nlon,intpgeo%nlat,sst)

   !
   ! Remove missing sea surface temperature points
   !

   mask1 = .TRUE.
   mask2 = ( .NOT. outlsm )
   WHERE( ABS(sst-missing_data) < 1.e-6_jprb .AND. mask2 ) 
      mask1 = .FALSE.
   ENDWHERE

   CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,sst,  &
                     hgt(1:intpgeo%nlon,1:intpgeo%nlat),            &
                     .TRUE.,hgt_lim,.FALSE.,0)
 
   still_fill = ( .NOT. ALL(mask1) ) 

 ENDIF

 !
 ! Read the surface fields 
 ! Rescaling to fit ALADIN is done further down on the interpolated fields
 !
   
 DO j=npar_surf_clim+1,npar_surf_clim + npar_surf

    CALL gread(lunit,filegeo%nlon,filegeo%nlat,readkey(j),   &
               fullfld(1:filegeo%nlon,1:filegeo%nlat))

    IF ( (      readkey(j)%pos ==  -1   .OR.     &
                readkey(j)%pos == -99 ) .AND.    &
          .NOT. readkey(j)%loptional          ) THEN
      CALL print_gribkey('Missing:',readkey(j))
      CALL abort
    ENDIF

    IF ( lwrap ) THEN
        fullfld(2:filegeo%nlon+1,:) = fullfld(1:filegeo%nlon  ,:)
        fullfld(1               ,:) = fullfld(  filegeo%nlon+1,:)
        fullfld(ingeo%nlon      ,:) = fullfld(2               ,:)
    ENDIF

    SELECT CASE(readkey(j)%ppp)

    CASE(139,235)

       ! This is land surface temperature
       lst_pos = j

       IF ( .NOT. ALL (llsm .EQV. ( lsm >= 0.5_jprb ) ) .AND. lsm_available ) THEN

          llsm = ( lsm >= 0.5_jprb ) 

          WRITE(6,*)'Setup LST interpolation weights'
       
          ! This is land surface temperature
          CALL clear_interpol
          CALL setup_interpol(ingeo,intpgeo)
          CALL setup_weights(order,intpgeo,ingeo,llsm)

       ENDIF 

       ! This is land surface temperature
       lst = missing_data
       CALL interpolate(order,                         &
                ingeo%nlon, ingeo%nlat,fullfld,        &
               intpgeo%nlon,intpgeo%nlat,lst)

       IF ( lsm_available ) THEN

        !
        ! Remove missing land surface temperature points
        !

        mask1  = .TRUE.
        mask2 = outlsm
        WHERE( ABS(lst-missing_data) < 1.e-6_jprb .AND. mask2 ) 
           mask1 = .FALSE.
        ENDWHERE

        CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,lst,   &
                          hgt(1:intpgeo%nlon,1:intpgeo%nlat),             &
                          .FALSE.,100._jprb,fill_all,0)

       ENDIF

    CASE(039,040)

       IF ( .NOT. ALL (llsm .EQV. ( lsm >= 0.5_jprb ) ) .AND. lsm_available ) THEN

          llsm = ( lsm >= 0.5_jprb ) 

          WRITE(6,*)'Setup land interpolation weights'
    
          ! This is land soil moisture
          CALL clear_interpol
          CALL setup_interpol(ingeo,intpgeo)
          CALL setup_weights(order,intpgeo,ingeo,llsm)

       ENDIF 

       IF (lswiconv) THEN

          !
          ! Soil water conversion
          !
          ! Allocate temporary arrays for Soil Wetness Index

          ALLOCATE(inswi(ingeo%nlon,ingeo%nlat),     &
                  outswi(intpgeo%nlon,intpgeo%nlat))

          ! Compute SWI from Soil Moisture
          CALL ecswi(fullfld(1:ingeo%nlon,1:ingeo%nlat),     &
                         slt(1:ingeo%nlon,1:ingeo%nlat),     &
                       inswi(1:ingeo%nlon,1:ingeo%nlat),     &
                     ingeo%nlon, ingeo%nlat)

          !
          ! Interpolate to output grid, and fill missing data
          !

          outswi = missing_data
          CALL interpolate(order,                         &
                    ingeo%nlon,  ingeo%nlat,inswi,        &
                  intpgeo%nlon,intpgeo%nlat,outswi)


          IF ( lsm_available ) THEN

          !
          ! Remove missing land data
          !

          mask1 = .TRUE.
          mask2 = outlsm
          WHERE( ABS( outswi-missing_data) < 1.e-6_jprb .AND. mask2 ) 
             mask1 = .FALSE.
          ENDWHERE

          CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2, &
                            outswi(1:intpgeo%nlon,1:intpgeo%nlat),    &
                               hgt(1:intpgeo%nlon,1:intpgeo%nlat),    &
                            .FALSE.,1._jprb,fill_all,0)

          ! Set swi for seapoints
          WHERE( .NOT. mask2 ) outswi = 1.0_jprb

          ENDIF

          !
          ! Compute water content from SWI
          !

          CALL aldswi(outswi,                                       &
                   allfld(1:intpgeo%nlon,1:intpgeo%nlat,clay_pos),  &
                   allfld(1:intpgeo%nlon,1:intpgeo%nlat,j),         &
                   intpgeo%nlon, intpgeo%nlat)

          !
          ! Deallocate temporary fields
          !


          DEALLOCATE(inswi, outswi)

      ELSE   ! .NOT. lswiconv

         !
         ! Perform straightforward interpolation of soil moisture
         !

         write(6,*)'Soil Moisture conversion via Soil Wetness Index turned off by user'

         allfld(1:intpgeo%nlon,1:intpgeo%nlat,j) = missing_data
         CALL interpolate(order,                      &
              ingeo%nlon, ingeo%nlat,fullfld,         &
              intpgeo%nlon,intpgeo%nlat,              &
              allfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

         IF ( lsm_available ) THEN

         !
         ! Remove missing land data
         !

         mask1 = .TRUE.
         mask2 = outlsm
         WHERE( ABS( allfld(1:intpgeo%nlon,1:intpgeo%nlat,j)-missing_data) < 1.e-6_jprb .AND. mask2 ) 
            mask1 = .FALSE.
         ENDWHERE

         CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2, &
                           allfld(1:intpgeo%nlon,1:intpgeo%nlat,j),  &
                              hgt(1:intpgeo%nlon,1:intpgeo%nlat),    &
                           .FALSE.,1._jprb,fill_all,0)

         ENDIF

      ENDIF

    CASE DEFAULT

       ! Other variables are interpolated over land only
       ! Sea points are filled further down

       IF ( .NOT. ALL (llsm .EQV. ( lsm >= 0.5_jprb ) ) .AND. lsm_available ) THEN

          llsm = ( lsm >= 0.5_jprb ) 

          CALL clear_interpol
          CALL setup_interpol(ingeo,intpgeo)
          CALL setup_weights(order,intpgeo,ingeo,llsm)

       ENDIF 

       allfld(1:intpgeo%nlon,1:intpgeo%nlat,j) = missing_data
       CALL interpolate(order,                      &
            ingeo%nlon, ingeo%nlat,fullfld,         &
            intpgeo%nlon,intpgeo%nlat,              &
            allfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

       IF ( lsm_available ) THEN

       !
       ! Remove missing land data
       !

       mask1 = .TRUE.
       mask2 = outlsm
       WHERE( ABS( allfld(1:intpgeo%nlon,1:intpgeo%nlat,j)-missing_data) < 1.e-6_jprb .AND. mask2 ) 
          mask1 = .FALSE.
       ENDWHERE

       CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2, &
                         allfld(1:intpgeo%nlon,1:intpgeo%nlat,j),  &
                            hgt(1:intpgeo%nlon,1:intpgeo%nlat),    &
                         .FALSE.,1._jprb,fill_all,0)

       ENDIF

    END SELECT 

 ENDDO


 IF ( lsm_available ) THEN

  !
  ! Mix the sst/lst fields
  !

  IF ( lst_pos == -1 ) THEN
     WRITE(6,*)'SST or LST not found in file'
     CALL abort
  ENDIF
   
  WHERE ( outlsm )
    allfld(1:intpgeo%nlon,1:intpgeo%nlat,lst_pos) = lst
  ELSEWHERE
    allfld(1:intpgeo%nlon,1:intpgeo%nlat,lst_pos) = sst
  ENDWHERE

  IF ( still_fill ) THEN

    !
    ! Lakes at high ground may still be without values
    ! Give them the same value as the nearest points
    ! What else can we do?
    !

    WRITE(6,*)'Fill remaining missing points with neighbouring temperatures'

    mask1  = .TRUE.
    WHERE( ABS( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lst_pos)-missing_data) < 1.e-6_jprb )
       mask1 = .FALSE.
    ENDWHERE
    mask2 = mask1

    CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,       &
                      allfld(1:intpgeo%nlon,1:intpgeo%nlat,lst_pos),  &
                         hgt(1:intpgeo%nlon,1:intpgeo%nlat),          &
                      .FALSE.,1._jprb,fill_all,0)

    IF ( .NOT.ALL(mask1) ) WRITE(6,*)'Warning, still missing points'

  ENDIF ! still_fill

 ENDIF ! lsm_available
 
 ! ------------------------------------------
 ! ------- BEGINNING OF CONSTANT SETTINGS ---
 ! ------------------------------------------

 !
 !11 SURFRES.EVAPOTRA              240                Resistance to evapotranspiration
 !
 key%name = 'SURFRES.EVAPOTRA'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.1_jprb

 !
 ! 9 SURFRESERV.GLACE (kg/m2)      ??? (m3/m3)        Frozen superficial soil wetness 
 !
 key%name = 'SURFRESERV.GLACE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.0_jprb

 !
 !10 PROFRESERV.GLACE (kg/m2)      ??? (m3/m3)        Frozen deep soil wetness
 !
 key%name = 'PROFRESERV.GLACE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.0_jprb

 ! ------------------------------------------
 ! ---------- END OF CONSTANT SETTINGS ------
 ! ------------------------------------------

 !
 ! Do some rescaling and set values over sea
 !

 ! First find the soil depth
 climkey = key
 climkey%name = 'SURFEPAIS.SOL'
 CALL soft_check_key_name(climkey,readkey(1:nreadkey),nreadkey)


 !
 ! Surface soil wetness
 !

 key%name = 'SURFRESERV.EAU'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) =    &
 MAX(0.0_jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)*rd1*gconv)


 !
 ! Deep soil wetness
 !
 key%name = 'PROFRESERV.EAU'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = &
 MAX(0._jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = &
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) * &
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,climkey%pos) * gconv


 !
 ! Set values over sea for the following
 !

 !
 ! Snow depth
 !
 key%name = 'SURFRESERV.NEIGE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = 0.1_jprb
 ENDWHERE

 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) =   &
 MAX(0._jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)*gconv)

 !
 ! Canopy water
 !
 key%name = 'SURFRESERV.INTER'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = 0.0_jprb
 ENDWHERE

 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)  =   &
 MAX(0._jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))

 !
 ! Deep temperature
 !
 key%name = 'PROFTEMPERATURE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = &
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,lst_pos) 
 ENDWHERE

 !
 ! Snow albedo
 !

 key%name = 'SURFALBEDO NEIGE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = 0.85_jprb
 ENDWHERE

 !
 ! Snow density
 !

 key%name = 'SURFDENSIT.NEIGE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 WHERE ( .NOT. outlsm )
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = 100.0_JPRB
 ENDWHERE
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)  =   &
 MAX(0._jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))

 ! Clean memory
 DEALLOCATE(fullfld,lsm,lst,sst,llsm,mask1,mask2)

 RETURN

END SUBROUTINE intp_ecmwf_surface
