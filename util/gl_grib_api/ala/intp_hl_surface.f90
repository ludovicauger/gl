SUBROUTINE intp_hl_surface(gid,nreadkey,maxkey,order, &
                           ingeo,intpgeo,             &
                           hgt,readkey,allfld)
 
 !
 ! Interpolate and interpret HIRLAM surface fields
 !
 ! Ulf Andrae, SMHI, 2010
 !

 ! Modules

 USE glkind,    ONLY : jpim,jprb
 USE typez,     ONLY : geometry,grib_api_key
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate,        &
                       int_print,clear_interpol,missing_data
 USE grib_api_list,  ONLY : soft_check_key,soft_check_key_name,glist
 USE konstants, ONLY : gconv,rd1

 IMPLICIT NONE

 ! Parameters

 INTEGER(KIND=jpim), PARAMETER :: ntyp = 5                ! Number of tiles in HIRLAM
 INTEGER(KIND=jpim), PARAMETER :: pid(2) = (/081,194/)    ! GRIB parameter for tile fractions

 REAL(KIND=jprb),    PARAMETER :: frac_limit = 0.4_jprb,& ! Minimum fraction for a tile
                                                          ! to be used for interpolation
                                  hgt_lim    = 100._jprb 

 LOGICAL, PARAMETER :: fill_all = .TRUE. ! Force fill_missing to fill all points


 ! Input

 INTEGER(KIND=jpim),  INTENT(IN   ) :: gid,nreadkey,maxkey,order
 TYPE(geometry),      INTENT(IN   ) :: ingeo,intpgeo
 TYPE(grib_api_key),  INTENT(IN   ) :: readkey(maxkey)
 REAL(KIND=jprb),     INTENT(IN   ) :: hgt(intpgeo%nlon,intpgeo%nlat)
 REAL(KIND=jprb),     INTENT(INOUT) :: allfld(intpgeo%nlon,intpgeo%nlat,nreadkey)

 ! Local

 INTEGER(jpim) :: j,lsm_pos,clay_pos,ts_pos

 REAL(KIND=jprb),    ALLOCATABLE ::          &
                         fracfld(:,:,:),     &
                         surffld(:,:,:),     &
                         soilfld(:,:,:),     &
                         inswifld(:,:),      &
                        outswifld(:,:),      &
                          fullfld(:,:),      &
                           wfrsum(:,:),      &
                              sst(:,:),      &
                              lst(:,:)

 LOGICAL              :: still_fill
 LOGICAL, ALLOCATABLE :: lsm(:,:),mask1(:,:),mask2(:,:),  &
                         mask3(:,:),mask4(:,:)

 TYPE(grib_api_key) :: key,climkey

 ! ----------------------------------------------------------------

 WRITE(6,*)
 WRITE(6,*)'Interpolate from HIRLAM surface'
 WRITE(6,*)

 !
 ! Copy date information to local keys
 !

 key     = readkey(1)
 climkey = readkey(1)

 !
 ! Read the surface fields if it is not found in the fg file
 ! Rescaling to fit ALADIN is done further down on the interpolated fields
 ! when we have read the climate fields
 !
 ! This is the tiling in HIRLAM
 !
 !     EACH GRID BOX CONSISTS OF A MIXTURE OF 5 SURFACE TYPES:
 !     1. WATER
 !     2. ICE
 !     3. BARE SOIL
 !     4. LOW VEGETATION
 !     5. FOREST
 !

 ALLOCATE(surffld(  ingeo%nlon,  ingeo%nlat,ntyp),    &
          fracfld(  ingeo%nlon,  ingeo%nlat,0:ntyp),  &
           wfrsum(  ingeo%nlon,  ingeo%nlat),         &
          soilfld(  ingeo%nlon,  ingeo%nlat,ntyp),    &
         inswifld(  ingeo%nlon,  ingeo%nlat),         &
          fullfld(  ingeo%nlon,  ingeo%nlat),         &
              lsm(  ingeo%nlon,  ingeo%nlat),         &
            mask1(intpgeo%nlon,intpgeo%nlat),         &
            mask2(intpgeo%nlon,intpgeo%nlat),         &
            mask3(intpgeo%nlon,intpgeo%nlat),         &
            mask4(intpgeo%nlon,intpgeo%nlat),         &
              sst(intpgeo%nlon,intpgeo%nlat),         &
        outswifld(intpgeo%nlon,intpgeo%nlat),         &
              lst(intpgeo%nlon,intpgeo%nlat))


 !
 ! Find ALADIN lsm and clay
 !

 key%faname='SURFIND.TERREMER'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) THEN
   WRITE(6,*)'Could not find lsm'
   CALL abort
 ENDIF
 lsm_pos = key%pos

 key%faname = 'SURFPROP.ARGILE'
 CALL soft_check_key_name(key, readkey(1:nreadkey), nreadkey)
 IF (key%pos == -1 ) THEN
   WRITE(6,*)'Could not find clay'
   CALL abort
 ENDIF
 clay_pos = key%pos

 !
 ! Read HIRLAM main fraction of land
 !

 key%shortname = 'lsm'
 key%level     = 000
 key%levtype   = 'heightAboveGround'
 CALL gread(gid,ingeo%nlon,ingeo%nlat,key,fracfld(:,:,0))
 IF (key%pos == -1 ) CALL abort

 !
 ! Read the tile fractions
 ! The grib number changed between 7.2 and 7.3
 ! so we have to check two cases
 !

 key%shortname = 'unknown'
 key%level     = 901
 key%levtype   = 'heightAboveGround'
 DO j=1,SIZE(pid)
   key%pid       = pid(j)
   CALL soft_check_key(key,glist(gid)%key,glist(gid)%nkey)
   IF ( key%pos /= -1 ) EXIT
 ENDDO
 IF ( key%pos == -1 ) THEN
   WRITE(6,*)'No information about fraction of tiles found'
   CALL abort
 ENDIF

 DO j=1,ntyp
    key%level = 900 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,fracfld(:,:,j))
 ENDDO


 ! Land and sea surface tempertures are stored in the same field, thus we must
 ! separate the interpolation.
 ! - First interpolate HIRLAM SST -> ALADIN seapoints
 ! - Second interpolate HIRLAM land temperature -> ALADIN land points
 ! - Third mix them.


 ! SURFTEMPERATURE  Surface temperature  - Weight between tiles

 key%shortname = 't'
 key%levtype   = 'heightAboveGround'
 DO j=1,ntyp
    key%level = 900 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
    IF ( key%pos == -1 ) THEN 
       WRITE(6,*)'COULD NOT FIND',key%level
    ENDIF
 ENDDO
 key%faname = 'SURFTEMPERATURE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 ts_pos = key%pos

 !
 ! Fill the sea points
 !

 CALL clear_interpol
 lsm = .FALSE.
 WHERE(fracfld(:,:,1) >= frac_limit) lsm = .TRUE.
 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(order,intpgeo,ingeo,lsm)

 sst = missing_data
 CALL interpolate(order,                             &
           ingeo%nlon,  ingeo%nlat,surffld(:,:,1),   &
         intpgeo%nlon,intpgeo%nlat,sst)

 !
 ! Fill the land points
 !

 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,1,1,1,999._jprb,            &
                surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL clear_interpol
 lsm = .FALSE.
 WHERE(fracfld(:,:,0) >= frac_limit) lsm = .TRUE.
 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(order,intpgeo,ingeo,lsm)

 lst = missing_data
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,lst)

 !
 ! Remove missing sea points
 !

 mask1  = .TRUE.
 mask2 = ( allfld(:,:,lsm_pos) < 0.5_jprb ) 
 WHERE( ABS(sst-missing_data) < 1.e-6_jprb .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,sst,   &
                   hgt(:,:),             &
                   .TRUE.,hgt_lim,.FALSE.,0)

 still_fill = ( .NOT.ALL(mask1) )


 !
 ! Remove missing land points
 !

 mask1  = .TRUE.
 mask2 = ( allfld(:,:,lsm_pos) >= 0.5_jprb ) 
 WHERE( ABS(lst-missing_data)<1.e-6_jprb .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE

 ! Missing mask, mask1, and land sea mask, mask2, will be used for the other fields as well.
 ! mask2 to will be reused so do not touch it.
 mask4 = mask1

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,lst,   &
                   hgt(:,:),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Mix the two fields
 WHERE ( mask2 )
   allfld(:,:,ts_pos) = lst
 ELSEWHERE
   allfld(:,:,ts_pos) = sst
 ENDWHERE
 WRITE(6,*)'MINVAL SST',MINVAL(sst,.NOT.mask2)
 WRITE(6,*)'MAXVAL SST',MAXVAL(sst,.NOT.mask2)

 WRITE(6,*)'MINVAL LST',MINVAL(lst,mask2)
 WRITE(6,*)'MAXVAL LST',MAXVAL(lst,mask2)

 WRITE(6,*)'MAXVAL TS',MAXVAL(allfld(:,:,ts_pos))
 WRITE(6,*)'MINVAL TS',MINVAL(allfld(:,:,ts_pos))

 IF ( still_fill ) THEN

    !
    ! Lakes at high ground may still be without values
    ! Give them the same value as the nearest points
    ! What else can we do?
    !

    WRITE(6,*)'Fill remaining missing points with neighbouring temperatures'

    mask1  = .TRUE.
    WHERE( ABS( allfld(:,:,key%pos)-missing_data) < 1.e-6_jprb )
       mask1 = .FALSE.
    ENDWHERE
    mask3 = mask1

    CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask3,       &
                      allfld(:,:,key%pos),  &
                         hgt(:,:),          &
                      .FALSE.,1._jprb,fill_all,0)

    IF ( .NOT.ALL(mask1) ) WRITE(6,*)'Warning, still missing points'

 ENDIF

 WRITE(6,*)'MAXVAL TS',MAXVAL(allfld(:,:,ts_pos))
 WRITE(6,*)'MINVAL TS',MINVAL(allfld(:,:,ts_pos))

 !
 ! PROFTEMPERATURE  Deep soil temperature  - Weight between tiles
 !

 key%shortname = 't'
 key%levtype   = 'heightAboveGround'
 DO j=3,ntyp
    key%level = 950 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO

 key%faname = 'PROFTEMPERATURE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort

 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,1,1,1,999._jprb,            &
                surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(:,:,key%pos))

 mask1 = mask4
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(:,:,key%pos),  &
                   hgt(:,:),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set seapoints
 WHERE ( .NOT. mask2 )
   allfld(:,:,key%pos) = &
   allfld(:,:, ts_pos)
 ENDWHERE


 !
 ! Interpolate soil water and ice through the soil wetness index
 !

 !
 ! Soil type (used to compute Soil Wetness Index)
 !

 key%shortname = 'unknown'
 key%pid       = 195
 key%levtype   = 'heightAboveGround'
 DO j=1,ntyp
    key%level = 900 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,soilfld(:,:,j))
 ENDDO

 !
 ! SURFRESERV.EAU   Surface soil wetness
 !

 key%shortname = 'sm'
 key%levtype   = 'heightAboveGround'
 DO j=1,ntyp
    key%level = 900 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
    IF ( key%level == 901 ) surffld(:,:,j) = 1.0_jprb
 ENDDO
 key%faname = 'SURFRESERV.EAU'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)

 !
 ! Compute Soil Wetness Index in each grid point
 !

 CALL hlswi(soilfld, surffld, fracfld, inswifld, ingeo%nlon, ingeo%nlat, ntyp)

 !
 ! Interpolate to output grid, and fill missing data
 !

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,inswifld,     &
         intpgeo%nlon,intpgeo%nlat,              &
         outswifld)

 mask1 = mask4
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                        &
                   -1,mask1,mask2,outswifld,                         &
                   hgt(:,:),               &
                   .FALSE.,hgt_lim,.TRUE.,0)

 WHERE( .NOT. mask2 ) outswifld = 1.0_jprb
 

 !
 ! Compute water content from it
 !
 CALL aldswi(outswifld,                                         &
             allfld(:,:,clay_pos),    &
             allfld(:,:,key%pos),     &
             intpgeo%nlon, intpgeo%nlat)

 !
 ! SURFRESERV.GLACE Frozen superficial soil wetness 
 !

 key%shortname = 'unknown'
 key%pid       = 193
 key%levtype   = 'heightAboveGround'
 DO j=1,ntyp
    key%level = 900 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO
 key%faname = 'SURFRESERV.GLACE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort

 !
 ! Compute Soil Wetness Index for each tile in each grid point
 !
 CALL hlswi(soilfld, surffld, fracfld, inswifld, ingeo%nlon, ingeo%nlat, ntyp)

 !
 ! Interpolate to output grid, and fill missing data
 !

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,inswifld,     &
         intpgeo%nlon,intpgeo%nlat,              &
         outswifld)

 mask1 = mask4
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                        &
                   -1,mask1,mask2,outswifld,                         &
                   hgt(:,:),               &
                   .FALSE.,hgt_lim,.TRUE.,0)

 WHERE( .NOT. mask2 ) outswifld = 0.0_jprb

 !
 ! Compute water content from it
 !
 CALL aldswi(outswifld,                                         &
             allfld(:,:,clay_pos),    &
             allfld(:,:,key%pos),     &
             intpgeo%nlon, intpgeo%nlat)

 !
 ! PROFRESERV.EAU   Deep soil wetness  - Weight between tiles
 !

 key%shortname = 'sm'
 key%levtype   = 'heightAboveGround'
 DO j=1,ntyp
    key%level = 950 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
    IF ( key%level == 951 ) surffld(:,:,j) = 1.0_jprb
 ENDDO


 !
 ! Compute Soil Wetness Index in each grid point
 !

 CALL hlswi(soilfld, surffld, fracfld, inswifld, ingeo%nlon, ingeo%nlat, ntyp)

 !
 ! Interpolate to output grid, and fill missing data
 !

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,inswifld,     &
         intpgeo%nlon,intpgeo%nlat,              &
         outswifld)

 mask1 = mask4
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                        &
                   -1,mask1,mask2,outswifld,                         &
                   hgt(:,:),               &
                   .FALSE.,hgt_lim,.TRUE.,0)

 WHERE( .NOT. mask2 ) outswifld = 1.0_jprb

 !
 ! Compute water content from it
 !

 key%faname = 'PROFRESERV.EAU'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort

 CALL aldswi(outswifld,                                         &
             allfld(:,:,clay_pos),    &
             allfld(:,:,key%pos),     &
             intpgeo%nlon, intpgeo%nlat)



 !
 ! PROFRESERV.GLACE Frozen deep soil wetness
 !

 key%shortname = 'unknown'
 key%pid       = 193
 key%levtype   = 'heightAboveGround'
 DO j=1,ntyp
    key%level = 950 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO

 !
 ! Compute Soil Wetness Index in each grid point
 !

 CALL hlswi(soilfld, surffld, fracfld, inswifld, ingeo%nlon, ingeo%nlat, ntyp)

 !
 ! Interpolate to output grid, and fill missing data
 !

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,inswifld,     &
         intpgeo%nlon,intpgeo%nlat,              &
         outswifld)

 mask1 = mask4
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                        &
                   -1,mask1,mask2,outswifld,                         &
                   hgt(:,:),               &
                   .FALSE.,hgt_lim,.TRUE.,0)

 WHERE( .NOT. mask2 ) outswifld = 0.0_jprb

 !
 ! Compute water content from it
 !
 key%faname = 'PROFRESERV.GLACE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort

 CALL aldswi(outswifld,                                         &
             allfld(:,:,clay_pos),    &
             allfld(:,:,key%pos),     &
             intpgeo%nlon, intpgeo%nlat)


 DEALLOCATE(inswifld,outswifld)


 !
 ! SURFRESERV.INTER Interception content
 !

 CALL clear_interpol
 lsm = .FALSE.
 WHERE(fracfld(:,:,4) >= frac_limit .OR.    &
       fracfld(:,:,5) >= frac_limit      ) lsm = .TRUE.
 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(order,intpgeo,ingeo,lsm)

 key%shortname = 'unknown'
 key%pid       = 192
 key%levtype   = 'heightAboveGround'
 DO j=4,ntyp
    key%level = 900 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO

 key%faname = 'SURFRESERV.INTER'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort

 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,0,1,1,0._jprb,              &
                surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(:,:,key%pos))

 mask1 = mask4
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(:,:,key%pos),  &
                   hgt(:,:),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set sea points interception water
 WHERE( .NOT. mask2 ) allfld(:,:,key%pos ) = 0.0_jprb
 
 !
 ! SURFRESERV.NEIGE Snow depth
 ! Use data from the snow tiles
 !

 CALL clear_interpol
 lsm = .FALSE.
 WHERE(fracfld(:,:,2) >= frac_limit .OR.    &
       fracfld(:,:,3) >= frac_limit .OR.    &
       fracfld(:,:,4) >= frac_limit .OR.    &
       fracfld(:,:,5) >= frac_limit      ) lsm = .TRUE.
 CALL setup_interpol(ingeo,intpgeo)
 CALL setup_weights(order,intpgeo,ingeo,lsm)

 key%shortname = 'sd'
 key%levtype   = 'heightAboveGround'
 DO j=2,ntyp
    key%level = 900 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO

 key%faname = 'SURFRESERV.NEIGE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort

 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,1,1,1,1,0._jprb,              &
                surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(:,:,key%pos))
 
 mask1 = mask4
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(:,:,key%pos),  &
                   hgt(:,:),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set sea points snow 
 WHERE( .NOT. mask2 ) allfld(:,:,key%pos ) = 0.0_jprb

 !
 ! SURFALBEDO NEIGE Snow albedo
 !
 key%shortname = 'unknown'
 key%pid       = 190
 key%levtype   = 'heightAboveGround'
 DO j=2,ntyp
    key%level = 900 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO

 key%faname = 'SURFALBEDO NEIGE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort

 CALL grweight(ingeo%nlon,ingeo%nlat,ntyp,     &
               0,1,1,1,1,0._jprb,              &
               surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                      &
        ingeo%nlon,  ingeo%nlat,fullfld,      &
      intpgeo%nlon,intpgeo%nlat,              &
      allfld(:,:,key%pos))

 mask1 = mask4
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(:,:,key%pos),  &
                   hgt(:,:),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set sea points snow albedo
 WHERE( .NOT. mask2 ) allfld(:,:,key%pos ) = 0.0_jprb


 !
 ! SURFDENSIT.NEIGE Snow density
 !

 key%shortname = 'unknown'
 key%pid       = 191
 key%levtype   = 'heightAboveGround'
 DO j=2,ntyp
    key%level = 900 + j
    CALL gread(gid,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO

 key%faname = 'SURFDENSIT.NEIGE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort

 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
      0,1,1,1,1,0._jprb,                        &
      surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                      &
        ingeo%nlon,  ingeo%nlat,fullfld,      &
      intpgeo%nlon,intpgeo%nlat,              &
      allfld(:,:,key%pos))

 mask1 = mask4
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(:,:,key%pos),  &
                   hgt(:,:),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set sea points snow density
 WHERE(  mask2 )
   allfld(:,:,key%pos) =                   &
   allfld(:,:,key%pos) * gconv
 ELSEWHERE
   allfld(:,:,key%pos ) = 0.0_jprb
 END WHERE


 ! Clear some memory
 DEALLOCATE(surffld,fracfld,wfrsum,fullfld,     &
            lsm,mask1,mask2,mask3,mask4,sst,lst)

 ! ------------------------------------------
 ! ------- BEGINNING OF HARD SETTINGS -------
 ! ------------------------------------------

 !
 ! Set Resistance to evapotranspiration to fixed value
 ! SURFRES.EVAPOTRA
 !
 key%faname = 'SURFRES.EVAPOTRA'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 allfld(:,:,key%pos ) = 0.1_jprb

 ! ------------------------------------------
 ! ---------- END OF HARD SETTINGS ----------
 ! ------------------------------------------

 !
 ! Now we can rescale the snow, surface soil wetness and ice
 ! Scale m3/m3 -> kg/m2
 !
 !

 !
 ! First find the soil depth
 !
 climkey%faname = 'SURFEPAIS.SOL'
 IF (key%pos == -1 ) CALL abort
 CALL soft_check_key_name(climkey,readkey(1:nreadkey),nreadkey)

 !
 ! Upper layer water and ice
 !

 key%faname = 'SURFRESERV.EAU'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 allfld(:,:,key%pos) =                   &
 allfld(:,:,key%pos) * rd1 * gconv

 key%faname = 'SURFRESERV.GLACE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 allfld(:,:,key%pos) =                   &
 MAX(0.0_jprb,allfld(:,:,key%pos) * rd1 * gconv)

 !
 ! Bottom layer water and ice
 !

 key%faname = 'PROFRESERV.EAU'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 allfld(:,:,key%pos) =                   &
 allfld(:,:,key%pos) *                   &
 allfld(:,:,climkey%pos) * gconv

 key%faname = 'PROFRESERV.GLACE'
 CALL soft_check_key_name(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 allfld(:,:,key%pos) =                   &
 MAX(0.0_jprb,allfld(:,:,key%pos) *      &
     allfld(:,:,climkey%pos) * gconv)

 WRITE(6,*)

 RETURN

END SUBROUTINE intp_hl_surface
