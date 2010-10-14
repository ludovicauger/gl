SUBROUTINE intp_ecmwf_surface(lunit,nreadkey,order,        &
                              npar_surf,npar_surf_clim,    &
                              lwrap,                       &
                              filegeo,ingeo,intpgeo,outgeo,&
                              hgt,readkey,allfld)

 ! Modules

 USE glkind,    ONLY : jpim,jprb
 USE typez,     ONLY : geometry,gribkey
 USE konstants, ONLY : gconv,rd1
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate,        &
                       int_print,clear_interpol,missing_data
 USE griblist,  ONLY : soft_check_key,glist

 IMPLICIT NONE

 ! Parameters
 REAL(KIND=jprb), PARAMETER :: mradius = 25.e3_jprb,   &   ! Maximum radius for SST search
                               hgt_lim = 100._jprb         ! Maximum height difference for SST search in (gpm)

 LOGICAL,         PARAMETER :: fill_all = .TRUE.


 ! Input

 INTEGER(KIND=jpim),      INTENT(IN   ) :: lunit,nreadkey,order,     &
                                           npar_surf,npar_surf_clim
 LOGICAL,                 INTENT(IN   ) :: lwrap
 TYPE(geometry) ,         INTENT(IN   ) :: filegeo,ingeo,intpgeo,outgeo
 TYPE(gribkey),           INTENT(INOUT) :: readkey(1:nreadkey)
 REAL(KIND=jprb),         INTENT(IN   ) :: hgt(outgeo%nlon,outgeo%nlat)
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: i,j,k,lsm_pos,nradius,        &
                       iii(intpgeo%nlon,intpgeo%nlat),  &
                       lst_pos,sst_pos

 REAL(KIND=jprb), ALLOCATABLE ::        &
                       oldfld(:,:),     &
                      fullfld(:,:),     &
                          lsm(:,:),     &
                          lst(:,:),     &
                          sst(:,:)

 LOGICAL :: still_fill

 LOGICAL, ALLOCATABLE :: llsm(:,:),     &
                        mask1(:,:),     &
                        mask2(:,:)

 TYPE(gribkey) :: key,climkey

 !----------------------------------------------------------------------

 ! Find the maximum radius in gridpoints
 ! 25km is assumed to be reasonable

 
 nradius = NINT(mradius/outgeo%dlon)
 WRITE(6,*)'mradius',nradius,mradius,outgeo%dlon
 

 ALLOCATE(fullfld(ingeo%nlon,ingeo%nlat),     &
              lsm(ingeo%nlon,ingeo%nlat),     &
             llsm(ingeo%nlon,ingeo%nlat),     &
              lst(intpgeo%nlon,intpgeo%nlat), &
              sst(intpgeo%nlon,intpgeo%nlat), &
           oldfld(intpgeo%nlon,intpgeo%nlat), &
            mask1(intpgeo%nlon,intpgeo%nlat), &
            mask2(intpgeo%nlon,intpgeo%nlat))

 llsm = .FALSE.

 key = readkey(1)

 !
 ! Find the ALADIN lsm
 !
 key%ppp = 081
 key%lll = 000
 key%ttt = 105
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) THEN
   WRITE(6,*)'Could not find lsm'
   CALL abort
 ENDIF
 lsm_pos = key%pos

 sst_pos = -1 
 lst_pos = -1 

 !
 ! Read the ECMWF SST field and use it as LSM
 ! Since LSM and SST from MARS are not consistent
 ! This only works if it is of MARS type an !
 !
 key%ppp = 034
 key%lll = 000
 key%ttt = 001
 CALL soft_check_key(key,glist%key,glist%nkey)
 CALL gread(lunit,filegeo%nlon,filegeo%nlat,key, &
            lsm(1:filegeo%nlon,1:filegeo%nlat))
 IF (key%pos == -1 ) CALL abort

 !
 ! Read the surface fields if it is not found in the fg file
 ! Rescaling to fit ALADIN is done further down on the interpolated fields
 ! when we have read the climate fields
 !
   
 ! 1 -                SST
 ! 2 SURFTEMPERATURE  Surface temperature  
 ! 3 SURFRESERV.EAU   Surface soil wetness  - Weight between tiles
 ! 4 SURFRESERV.GLACE Frozen superficial soil wetness 
 ! 5 PROFTEMPERATURE  Deep soil temperature  - Weight between tiles
 ! 6 PROFRESERV.EAU   Deep soil wetness  - Weight between tiles
 ! 7 PROFRESERV.GLACE Frozen deep soil wetness
 ! 8 SURFRESERV.INTER Interception content
 ! 9 SURFRESERV.NEIGE Snow depth

 DO j=npar_surf_clim+1,npar_surf_clim + npar_surf

    CALL gread(lunit,filegeo%nlon,filegeo%nlat,readkey(j),   &
               fullfld(1:filegeo%nlon,1:filegeo%nlat))

    IF ( lwrap ) THEN
        fullfld(2:filegeo%nlon+1,:) = fullfld(1:filegeo%nlon  ,:)
        fullfld(1               ,:) = fullfld(  filegeo%nlon+1,:)
        fullfld(ingeo%nlon      ,:) = fullfld(2               ,:)
    ENDIF

    SELECT CASE(readkey(j)%ppp)

    CASE(034)

       ! This is sea surface temperature
       sst_pos = j

       IF ( .NOT. ALL (llsm .EQV. ( lsm > 1.0 ) ) ) THEN

          WRITE(6,*)'Setup SST interpolation weights'

          llsm = ( lsm > 1.0 ) 
       
          CALL clear_interpol
          CALL setup_interpol(ingeo,intpgeo)
          CALL setup_weights(order,intpgeo,ingeo,llsm)

       ENDIF 

       sst = missing_data
       CALL interpolate(order,                         &
                ingeo%nlon, ingeo%nlat,fullfld,        &
               intpgeo%nlon,intpgeo%nlat,sst)

       readkey(j)%lwrite = .FALSE.

       !
       ! Remove missing sea surface temperature points
       !

       mask1 = .TRUE.
       mask2 = ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) < 0.5_jprb ) 
       WHERE( ABS(sst-missing_data) < 1.e-6_jprb .AND. mask2 ) 
          mask1 = .FALSE.
       ENDWHERE

       CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,sst,  &
                         hgt(1:intpgeo%nlon,1:intpgeo%nlat),            &
                         .TRUE.,hgt_lim,.FALSE.,0)
       
       still_fill = ( .NOT. ALL(mask1) ) 

    CASE(139,235)

       ! This is land surface temperature
       lst_pos = j

       IF ( .NOT. ALL (llsm .EQV. ( lsm < 1.0_jprb ) ) ) THEN

          llsm = ( lsm < 1.0_jprb ) 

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

       !
       ! Remove missing land surface temperature points
       !

       mask1  = .TRUE.
       mask2 = ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) >= 0.5_jprb ) 
       WHERE( ABS(lst-missing_data) < 1.e-6_jprb .AND. mask2 ) 
          mask1 = .FALSE.
       ENDWHERE

       CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,lst,   &
                         hgt(1:intpgeo%nlon,1:intpgeo%nlat),             &
                         .FALSE.,100._jprb,fill_all,0)

    CASE DEFAULT

       IF ( .NOT. ALL (llsm .EQV. ( lsm < 1.0_jprb ) ) ) THEN

          llsm = ( lsm < 1.0_jprb ) 
       
          llsm = .TRUE.
          CALL clear_interpol
          CALL setup_interpol(ingeo,intpgeo)
          CALL setup_weights(order,intpgeo,ingeo,llsm)

       ENDIF 

       oldfld = allfld(1:intpgeo%nlon,1:intpgeo%nlat,j)
       CALL interpolate(order,                      &
            ingeo%nlon, ingeo%nlat,fullfld,         &
            intpgeo%nlon,intpgeo%nlat,              &
            allfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

       !
       ! Remove missing land data
       !

       mask1 = .TRUE.
       mask2 = (   allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) >= 0.5_jprb ) 
       WHERE( ABS( allfld(1:intpgeo%nlon,1:intpgeo%nlat,j)-missing_data) < 1.e-6_jprb .AND. mask2 ) 
          mask1 = .FALSE.
       ENDWHERE

       CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2, &
                         allfld(1:intpgeo%nlon,1:intpgeo%nlat,j),  &
                            hgt(1:intpgeo%nlon,1:intpgeo%nlat),    &
                         .FALSE.,1._jprb,fill_all,0)

       WHERE (.NOT. mask1 ) allfld(1:intpgeo%nlon,1:intpgeo%nlat,j) = oldfld

    END SELECT 

 ENDDO

 !
 ! Mix the sst/lst fields
 !

 IF ( sst_pos == -1 .OR. lst_pos == -1 ) THEN
    WRITE(6,*)'SST or LST not found in file'
    CALL abort
 ENDIF

 WRITE(6,*)lst_pos,sst_pos

 WHERE ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) >= 0.5_jprb )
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

 ENDIF
 
 ! ------------------------------------------
 ! ------- BEGINNING OF CONSTANT SETTINGS ---
 ! ------------------------------------------

 !
 !11 SURFRES.EVAPOTRA              240                Resistance to evapotranspiration
 !
 key%ppp = 240
 key%lll = 000
 key%ttt = 105

 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.1_jprb

 !
 ! 9 SURFRESERV.GLACE (kg/m2)      ??? (m3/m3)        Frozen superficial soil wetness 
 !
 key%ppp = 193
 key%lll = 000
 key%ttt = 105
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.0_jprb

 !
 !10 PROFRESERV.GLACE (kg/m2)      ??? (m3/m3)        Frozen deep soil wetness
 !
 key%ppp = 193
 key%lll = 999
 key%ttt = 105
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.0_jprb

 ! ------------------------------------------
 ! ---------- END OF CONSTANT SETTINGS ------
 ! ------------------------------------------

 !
 ! Rescaling
 !

 ! First find the soil depth
 climkey = key
 climkey%ppp = 237
 climkey%lll = 000
 climkey%ttt = 105
 CALL soft_check_key(climkey,readkey(1:nreadkey),nreadkey)

 ! Surface soil wetness
 key%ppp = 039
 key%lll = 000
 key%ttt = 112
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) =    &
 MAX(0.0_jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)*rd1*gconv)

 ! Deep soil wetness
 key%ppp = 040
 key%lll = 007
 key%ttt = 112
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = &
 MAX(0._jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = &
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) * &
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,climkey%pos) * gconv

 ! Snow depth
 key%ppp = 141
 key%lll = 000
 key%ttt = 001
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) =   &
 MAX(0._jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)*gconv)

 ! Canopy water
 key%ppp = 198
 key%lll = 000
 key%ttt = 001
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)  =   &
 MAX(0._jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))

 ! Clean memory
 DEALLOCATE(fullfld,lsm,lst,sst,llsm,mask1,mask2)

 RETURN

END SUBROUTINE intp_ecmwf_surface
