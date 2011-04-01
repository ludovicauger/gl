SUBROUTINE intp_hl_surface(lunit,nreadkey,order,&
                           ingeo,intpgeo,outgeo,&
                           hgt,readkey,allfld)
 
 !
 ! Interpolate and interpret HIRLAM surface fields
 !
 ! Ulf Andrae, SMHI, 2010
 !

 ! Modules

 USE glkind,    ONLY : jpim,jprb
 USE typez,     ONLY : geometry,gribkey
 USE interpol,  ONLY : setup_interpol,setup_weights,interpolate,        &
                       int_print,clear_interpol,missing_data
 USE griblist,  ONLY : soft_check_key
 USE konstants, ONLY : gconv,rd1

 IMPLICIT NONE

 ! Parameters

 INTEGER(KIND=jpim), PARAMETER :: ntyp = 5                ! Number of tiles in HIRLAM

 REAL(KIND=jprb),    PARAMETER :: frac_limit = 0.4_jprb,& ! Minimum fraction for a tile
                                                          ! to be used for interpolation
                                  hgt_lim    = 100._jprb 

 LOGICAL, PARAMETER :: fill_all = .TRUE. ! Force fill_missing to fill all points


 ! Input

 INTEGER(KIND=jpim),  INTENT(IN   ) :: lunit,nreadkey,order
 TYPE(geometry),      INTENT(IN   ) :: ingeo,intpgeo,outgeo
 TYPE(gribkey),       INTENT(IN   ) :: readkey(nreadkey)
 REAL(KIND=jprb),     INTENT(IN   ) :: hgt(outgeo%nlon,outgeo%nlat)
 REAL(KIND=jprb),     INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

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
 LOGICAL, ALLOCATABLE :: lsm(:,:),mask1(:,:),mask2(:,:),mask3(:,:)

 TYPE(gribkey) :: key,climkey

 ! ----------------------------------------------------------------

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
          soilfld(  ingeo%nlon,ingeo%nlat,ntyp),      &
         inswifld(  ingeo%nlon,ingeo%nlat),           &
          fullfld(  ingeo%nlon,  ingeo%nlat),         &
              lsm(  ingeo%nlon,  ingeo%nlat),         &
            mask1(intpgeo%nlon,intpgeo%nlat),         &
            mask2(intpgeo%nlon,intpgeo%nlat),         &
            mask3(intpgeo%nlon,intpgeo%nlat),         &
              sst(intpgeo%nlon,intpgeo%nlat),         &
        outswifld(intpgeo%nlon,intpgeo%nlat),         &
              lst(intpgeo%nlon,intpgeo%nlat))

 !
 ! Read HIRLAM main fraction of land
 !

 key%ppp = 081
 key%lll = 000
 key%ttt = 105
 CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,fracfld(:,:,0))
 IF (key%pos == -1 ) CALL abort

 !
 ! Find ALADIN lsm
 !
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 lsm_pos = key%pos

 !
 ! Read the tile fractions
 !

 DO j=1,ntyp
    key%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,fracfld(:,:,j))
 ENDDO


 ! Land and sea surface tempertures are stored in the same field, thus we must
 ! separate the interpolation.
 ! - First interpolate HIRLAM SST -> ALADIN seapoints
 ! - Second interpolate HIRLAM land temperature -> ALADIN land points
 ! - Third mix them.


 ! SURFTEMPERATURE  Surface temperature  - Weight between tiles

 key%ppp = 011
 DO j=1,ntyp
    key%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO
 key%lll = 0
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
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
 mask2 = ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) < 0.5_jprb ) 
 WHERE( ABS(sst-missing_data) < 1.e-6_jprb .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,sst,   &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),             &
                   .TRUE.,hgt_lim,.FALSE.,0)

 still_fill = ( .NOT.ALL(mask1) )


 !
 ! Remove missing land points
 !

 mask1  = .TRUE.
 mask2 = ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) >= 0.5_jprb ) 
 WHERE( ABS(lst-missing_data)<1.e-6_jprb .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask2,lst,   &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Mix the two fields
 WHERE ( mask2 )
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = lst
 ELSEWHERE
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = sst
 ENDWHERE

 IF ( still_fill ) THEN

    !
    ! Lakes at high ground may still be without values
    ! Give them the same value as the nearest points
    ! What else can we do?
    !

    WRITE(6,*)'Fill remaining missing points with neighbouring temperatures'

    mask1  = .TRUE.
    WHERE( ABS( allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)-missing_data) < 1.e-6_jprb )
       mask1 = .FALSE.
    ENDWHERE
    mask3 = mask1

    CALL fill_missing(intpgeo%nlon,intpgeo%nlat,-1,mask1,mask3,       &
                      allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),  &
                         hgt(1:intpgeo%nlon,1:intpgeo%nlat),          &
                      .FALSE.,1._jprb,fill_all,0)

    IF ( .NOT.ALL(mask1) ) WRITE(6,*)'Warning, still missing points'

 ENDIF

 !
 ! PROFTEMPERATURE  Deep soil temperature  - Weight between tiles
 !

 key%ppp = 011
 DO j=3,ntyp
    key%lll = 950 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO
 key%lll = 999
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,1,1,1,999._jprb,            &
                surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),  &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set seapoints
 WHERE ( .NOT. mask2 )
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) = &
   allfld(1:intpgeo%nlon,1:intpgeo%nlat, ts_pos)
 ENDWHERE


 !
 ! Interpolate soil water and ice through the soil wetness index
 !

 !
 ! Find the fraction of Clay in the climate fields
 !

 key%ppp = 225
 key%ttt = 105
 key%lll =   0
 CALL soft_check_key(key, readkey(1:nreadkey), nreadkey)
 clay_pos = key%pos



 !
 ! Soil type (used to compute Soil Wetness Index)
 !

 key%ppp = 195
 DO j=1,ntyp
    key%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,soilfld(:,:,j))
 ENDDO

 !
 ! SURFRESERV.EAU   Surface soil wetness
 !

 key%ppp = 086
 DO j=1,ntyp
    key%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
    IF ( key%lll == 901 ) surffld(:,:,j) = 1.0_jprb
 ENDDO
 key%lll = 0
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)

 !
 ! Compute Soil Wetness Index in each grid point
 !

 CALL hlswi(soilfld, surffld, fracfld, inswifld, ingeo%nlon, ingeo%nlat, ntyp)

 !
 ! Interpolate to output grid, and fill missing data
 !

 outswifld=missing_data
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,inswifld,     &
         intpgeo%nlon,intpgeo%nlat,              &
         outswifld)

 mask1  = .TRUE.
 WHERE( ABS(outswifld-missing_data) < 1.e-6_jprb .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                        &
                   -1,mask1,mask2,outswifld,                         &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),               &
                   .FALSE.,hgt_lim,.TRUE.,0)

 WHERE( .NOT. mask2 ) outswifld = 0.0_jprb

 !
 ! Compute water content from it
 !
 CALL aldswi(outswifld,                                         &
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,clay_pos),    &
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),     &
             intpgeo%nlon, intpgeo%nlat)

 !
 ! SURFRESERV.GLACE Frozen superficial soil wetness 
 !

 key%ppp = 193
 DO j=1,ntyp
    key%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO
 key%lll = 000
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)

 !
 ! Compute Soil Wetness Index for each tile in each grid point
 !
 CALL hlswi(soilfld, surffld, fracfld, inswifld, ingeo%nlon, ingeo%nlat, ntyp)

 !
 ! Interpolate to output grid, and fill missing data
 !

 outswifld=missing_data
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,inswifld,     &
         intpgeo%nlon,intpgeo%nlat,              &
         outswifld)

 mask1  = .TRUE.
 WHERE( ABS(outswifld-missing_data) < 1.e-6_jprb .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                        &
                   -1,mask1,mask2,outswifld,                         &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),               &
                   .FALSE.,hgt_lim,.TRUE.,0)

 WHERE( .NOT. mask2 ) outswifld = 1.0_jprb

 !
 ! Compute water content from it
 !
 CALL aldswi(outswifld,                                         &
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,clay_pos),    &
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),     &
             intpgeo%nlon, intpgeo%nlat)

 !
 ! PROFRESERV.EAU   Deep soil wetness  - Weight between tiles
 !

 key%ppp = 086
 DO j=1,ntyp
    key%lll = 950 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
    IF ( key%lll == 951 ) surffld(:,:,j) = 1.0_jprb
 ENDDO
 key%lll = 999
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)

 !
 ! Compute Soil Wetness Index in each grid point
 !

 CALL hlswi(soilfld, surffld, fracfld, inswifld, ingeo%nlon, ingeo%nlat, ntyp)

 !
 ! Interpolate to output grid, and fill missing data
 !

 outswifld=missing_data
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,inswifld,     &
         intpgeo%nlon,intpgeo%nlat,              &
         outswifld)

 mask1  = .TRUE.
 WHERE( ABS(outswifld-missing_data) < 1.e-6_jprb .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                        &
                   -1,mask1,mask2,outswifld,                         &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),               &
                   .FALSE.,hgt_lim,.TRUE.,0)

 WHERE( .NOT. mask2 ) outswifld = 0.0_jprb

 !
 ! Compute water content from it
 !
 CALL aldswi(outswifld,                                         &
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,clay_pos),    &
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),     &
             intpgeo%nlon, intpgeo%nlat)



 !
 ! PROFRESERV.GLACE Frozen deep soil wetness
 !

 key%ppp = 193
 DO j=1,ntyp
    key%lll = 950 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO
 key%lll = 999
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)

 !
 ! Compute Soil Wetness Index in each grid point
 !

 CALL hlswi(soilfld, surffld, fracfld, inswifld, ingeo%nlon, ingeo%nlat, ntyp)

 !
 ! Interpolate to output grid, and fill missing data
 !

 outswifld=missing_data
 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,inswifld,     &
         intpgeo%nlon,intpgeo%nlat,              &
         outswifld)

 mask1  = .TRUE.
 WHERE( ABS(outswifld-missing_data) < 1.e-6_jprb .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                        &
                   -1,mask1,mask2,outswifld,                         &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),               &
                   .FALSE.,hgt_lim,.TRUE.,0)

 WHERE( .NOT. mask2 ) outswifld = 0.0_jprb

 !
 ! Compute water content from it
 !
 CALL aldswi(outswifld,                                         &
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,clay_pos),    &
             allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),     &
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

 key%ppp = 192
 DO j=4,ntyp
    key%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO
 key%lll = 000
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,0,0,1,1,0.,                   &
                surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))

 mask1  = .TRUE.
 mask2 = ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) >= 0.5 ) 
 WHERE( ABS(allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)-missing_data)<1.e-6 .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE
 
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),  &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set sea points interception water
 WHERE( .NOT. mask2 ) allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.0
 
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

 key%ppp = 066
 DO j=2,ntyp
    key%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO
 key%lll = 000
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
                0,1,1,1,1,0.,                   &
                surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                         &
           ingeo%nlon,  ingeo%nlat,fullfld,      &
         intpgeo%nlon,intpgeo%nlat,              &
         allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))
 
 mask1  = .TRUE.
 mask2 = ( allfld(1:intpgeo%nlon,1:intpgeo%nlat,lsm_pos) >= 0.5 ) 
 WHERE( ABS(allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos)-missing_data)<1.e-6 .AND. mask2 ) 
    mask1 = .FALSE.
 ENDWHERE
 
 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),  &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set sea points snow 
 WHERE( .NOT. mask2 ) allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.0

 !
 ! SURFALBEDO NEIGE Snow albedo
 !
 key%ppp = 190
 DO j=2,ntyp
    key%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO
 key%lll = 000
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 CALL grweight(ingeo%nlon,ingeo%nlat,ntyp,     &
               0,1,1,1,1,0.,                   &
               surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                      &
        ingeo%nlon,  ingeo%nlat,fullfld,      &
      intpgeo%nlon,intpgeo%nlat,              &
      allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),  &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set sea points snow albedo
 WHERE( .NOT. mask2 ) allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.0


 !
 ! SURFDENSIT.NEIGE Snow density
 !

 key%ppp = 191
 DO j=2,ntyp
    key%lll = 900 + j
    CALL gread(lunit,ingeo%nlon,ingeo%nlat,key,surffld(:,:,j))
 ENDDO
 key%lll = 000
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 IF (key%pos == -1 ) CALL abort
 CALL grweight (ingeo%nlon,ingeo%nlat,ntyp,     &
      0,1,1,1,1,0.,                             &
      surffld,fullfld,fracfld(:,:,1:ntyp),wfrsum)

 CALL interpolate(order,                      &
        ingeo%nlon,  ingeo%nlat,fullfld,      &
      intpgeo%nlon,intpgeo%nlat,              &
      allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos))

 CALL fill_missing(intpgeo%nlon,intpgeo%nlat,                      &
                   -1,mask1,mask2,                                 &
                   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos),  &
                   hgt(1:intpgeo%nlon,1:intpgeo%nlat),             &
                   .FALSE.,hgt_lim,.TRUE.,0)

 ! Set sea points snow density
 WHERE(  mask2 )
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) =                   &
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) * gconv
 ELSEWHERE
   allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.0
 END WHERE


 ! Clear some memory
 DEALLOCATE(surffld,fracfld,wfrsum,fullfld,     &
            lsm,mask1,mask2,sst,lst)

 ! ------------------------------------------
 ! ------- BEGINNING OF HARD SETTINGS -------
 ! ------------------------------------------

 !
 ! Set Resistance to evapotranspiration to fixed value
 ! SURFRES.EVAPOTRA
 !
 key%ppp = 240
 key%lll = 000
 key%ttt = 105
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos ) = 0.1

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
 climkey%ppp = 237
 climkey%lll = 000
 climkey%ttt = 105
 CALL soft_check_key(climkey,readkey(1:nreadkey),nreadkey)

 !
 ! Upper layer water and ice
 !

 key%ppp = 086
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) =                   &
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) * rd1 * gconv

 key%ppp = 193
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) =                   &
 MAX(0.0_jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) * rd1 * gconv)

 !
 ! Bottom layer water and ice
 !

 key%ppp = 086
 key%lll = 999
 key%ttt = 105
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) =                   &
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) *                   &
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,climkey%pos) * gconv

 key%ppp = 193
 CALL soft_check_key(key,readkey(1:nreadkey),nreadkey)
 allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) =                   &
 MAX(0.0_jprb,allfld(1:intpgeo%nlon,1:intpgeo%nlat,key%pos) *      &
     allfld(1:intpgeo%nlon,1:intpgeo%nlat,climkey%pos) * gconv)

 RETURN

END SUBROUTINE intp_hl_surface
