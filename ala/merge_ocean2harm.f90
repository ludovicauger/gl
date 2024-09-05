SUBROUTINE MERGE_OCEAN2HARM(outfile)
 
 !
 ! Interpolation and merging of SST and SIC from different sources
 !
 ! MetCoOp, 2016
 ! 
 ! Model filenames and types to merge are given in namelist
 ! Default is interpolating + extrapolation of inputfile into outputfile
 !
 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : glist,print_grib_api_key
 USE interpol,         ONLY : missing_data
 USE namelist_control, ONLY : outgeo,readkey,climate_file,&
                              printlev,outkey,merge_ocean_files,&
                              merge_ocean_models,use_saved_cadre
 USE konstants,        ONLY : tzero

 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=*), INTENT(INOUT) :: outfile

 ! Local

 INTEGER(KIND=jpim) :: i,j,iret,faunit,nreadkey,ksst,kice,gid,imerge_model
 INTEGER(KIND=jpim) :: ibari,ibari2
 INTEGER(KIND=jpim) :: knrec,kngrib,knbits,kstron,puila,hnrec

 REAL(KIND=jprb),    ALLOCATABLE ::  allfld(:,:,:),frsea(:,:)

 LOGICAL, ALLOCATABLE :: seamap(:,:)
 LOGICAL :: lexist,lspectral

 TYPE (grib_api_key)  :: climkey
 TYPE (geometry) :: climgeo,intpgeo

#ifdef USE_NETCDF
INTERFACE merge_roms
SUBROUTINE MERGE_ROMS(mergefile,nreadkey,intpgeo,outgeo,allfld,seamap,ksst,kice)
 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry
 IMPLICIT NONE
 CHARACTER(LEN=*),   INTENT(IN)    :: mergefile
 INTEGER(KIND=jpim), INTENT(IN)    :: nreadkey
 TYPE (geometry),    INTENT(IN)    :: intpgeo,outgeo
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 LOGICAL,            INTENT(IN)    :: seamap(intpgeo%nlon,intpgeo%nlat)
 INTEGER(KIND=jpim), INTENT(IN)    :: ksst,kice
END SUBROUTINE MERGE_ROMS
END INTERFACE merge_roms
#endif

 ! ----------------------------------------------------------------

 ! Define output FA fields and position in alldfld array
 nreadkey=2
 readkey(1:2)%faname = (/'SURFSEA.ICECONC','SURFSEA.TEMPERA'/)
 readkey(1:2)%nnn    = (/0,0/)
 kice=1
 ksst=2

 ! Open and close the climate file to get the output geometry
 faunit = 23
 use_saved_cadre = .TRUE.
 CALL glopenfa(faunit,climate_file,climgeo,climkey,knrec,hnrec)
 climgeo%nlev = -1
 IF (printlev > 0 ) THEN
    WRITE(6,*)'Climate geometry:'
    CALL print_geo(climgeo)
 ENDIF

 outgeo         = climgeo
 outgeo%nlev    = 1
 outgeo%arakawa = 'A'

 intpgeo = outgeo
 intpgeo%nlon = outgeo%nlon - outgeo%nlon_e
 intpgeo%nlat = outgeo%nlat - outgeo%nlat_e
 
 !
 ! Allocate and initialize fields
 !
 ALLOCATE(allfld(outgeo%nlon,outgeo%nlat,nreadkey), &
           frsea(outgeo%nlon,outgeo%nlat),          &
          seamap(intpgeo%nlon,intpgeo%nlat))

  allfld = 0._jprb

 CALL faitou(iret,faunit,.true.,climate_file,'OLD', &
             .true.,.true.,0,ibari,ibari2,'CLIMATE')
 CALL lfinim(iret,faunit,0)         ! lower print level
 CALL lfimst(iret,faunit,.false.)   ! do not print stats

 CALL fanion(iret,faunit,'SFX.',0,'FRAC_SEA',&
             lexist,lspectral,       &
             kngrib,knbits,kstron,puila)

 CALL facile(iret,faunit,'SFX.',0,'FRAC_SEA',&
             frsea,.FALSE.)

 ! Translate lsm to logical mask which is true where
 ! we have sea points according to SURFEX
 seamap = ( frsea(1:intpgeo%nlon,1:intpgeo%nlat) >  0.0_jprb )

 DEALLOCATE(frsea)


 !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 !
 ! Merge various data sets
 !
 !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 WRITE(6,*)'Checking for data sources to merge...'

 DO imerge_model=1,SIZE(merge_ocean_files)

   IF (TRIM(merge_ocean_models(imerge_model)) == "#" ) CYCLE

   IF (TRIM(merge_ocean_files(imerge_model)) == "#" ) &
   WRITE(*,*) "Merge model is set to "//TRIM(merge_ocean_models(imerge_model))//" but no filename found"

   SELECT CASE (TRIM(merge_ocean_models(imerge_model)))
     CASE("ifs","IFS","ECE")

       CALL MERGE_IFS(merge_ocean_files(imerge_model),nreadkey,intpgeo,outgeo,allfld,seamap)

     CASE("RACMO")
       CALL MERGE_RACMO(merge_ocean_files(imerge_model),nreadkey,intpgeo,outgeo,allfld,seamap)

     CASE("NEMO","HIROMB")

       CALL MERGE_NEMO_OR_HIROMB(merge_ocean_files(imerge_model), &
                                 merge_ocean_models(imerge_model), &
                                 intpgeo,outgeo, &
                                 nreadkey,allfld,seamap, &
                                 ksst,kice)
     CASE("ARO","aro","SURFEX")

       CALL MERGE_SURFEX(merge_ocean_files(imerge_model),nreadkey,intpgeo,outgeo,allfld,seamap)


#ifdef USE_NETCDF
     CASE("ROMS")

         CALL MERGE_ROMS(merge_ocean_files(imerge_model),nreadkey, &
                         intpgeo,outgeo, &
                         allfld,seamap, &
                         ksst,kice)

#endif
     CASE DEFAULT
       WRITE(6,*)'No such model implemented',TRIM(merge_ocean_models(imerge_model))
       CALL abort

   END SELECT
 ENDDO

 !
 ! Consistency check for SIC
 ! Is this the correct location?
 !

 DO j = 1,intpgeo%nlat
   DO i = 1,intpgeo%nlon
     IF ( allfld(i,j,kice) > 0._jprb ) THEN
       IF ( allfld(i,j,kice) < 0.05 ) THEN
         allfld(i,j,kice) = 0.0_jprb
       ENDIF
     ENDIF
   ENDDO
 ENDDO

 !
 ! Final check on seamap
 !

 DO j=1,nreadkey
  WHERE( .NOT. seamap )
    allfld(1:intpgeo%nlon,1:intpgeo%nlat,j) = missing_data
  ENDWHERE
 ENDDO


 ! 
 ! Set data in E-zone to missing data
 !

 DO j=1,nreadkey

    IF (readkey(j)%nnn == 1) CYCLE
    allfld(  (outgeo%nlon-outgeo%nlon_e+1):outgeo%nlon,:, j) = missing_data
    allfld( :, (outgeo%nlat-outgeo%nlat_e+1):outgeo%nlat, j) = missing_data

    IF (printlev > 1 ) CALL print_grib_api_key('Fill extension zone:',readkey(j))

 ENDDO

 !        
 ! Output
 !

 gid=1
 IF (ASSOCIATED(glist(gid)%ahalf)) DEALLOCATE(glist(gid)%ahalf,glist(gid)%bhalf)
 IF (ASSOCIATED(glist(gid)%afull)) DEALLOCATE(glist(gid)%afull,glist(gid)%bfull)

 ALLOCATE(glist(gid)%ahalf(outgeo%nlev+1),glist(gid)%bhalf(outgeo%nlev+1))
 glist(gid)%ahalf = (/0.0_jprb,0.0_jprb/)
 glist(gid)%bhalf = (/0.5_jprb,1.0_jprb/)

 CALL  output_2_fa(outkey,        &
                   nreadkey,      &
                   outfile,       &
                   .FALSE.,       &
                   allfld,        &
                   outgeo%nlon,outgeo%nlat,gid)

 DEALLOCATE(allfld)

 RETURN

END SUBROUTINE MERGE_OCEAN2HARM

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#ifdef USE_NETCDF

SUBROUTINE MERGE_ROMS(mergefile,nreadkey,intpgeo,outgeo,allfld,seamap,ksst,kice)

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry
 USE interpol,         ONLY : setup_interpol,setup_weights,interpolate,&
                              clear_interpol,missing_data
 USE namelist_control, ONLY : order

 IMPLICIT NONE
 CHARACTER(LEN=*),   INTENT(IN)    :: mergefile
 INTEGER(KIND=jpim), INTENT(IN)    :: nreadkey
 TYPE (geometry),    INTENT(IN)    :: intpgeo,outgeo
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 LOGICAL,            INTENT(IN)    :: seamap(intpgeo%nlon,intpgeo%nlat)
 INTEGER(KIND=jpim), INTENT(IN)    :: ksst,kice
 CHARACTER(LEN=1024)               :: varname
 INTEGER(KIND=jpim)                :: nt,nx,ny,nz,ncid
 REAL(KIND=jprb),DIMENSION(:,:),ALLOCATABLE :: sst_roms
 REAL(KIND=jprb),DIMENSION(:,:),ALLOCATABLE :: sic_roms
 TYPE (geometry)                   :: ROMSgeo
 REAL(KIND=jprb)                   :: FMIN, FMAX, FMEAN
 REAL(KIND=jprb),DIMENSION(:,:),ALLOCATABLE :: wmask
 LOGICAL,DIMENSION(:,:),ALLOCATABLE :: lmask
 REAL(KIND=jprb)                   :: addfld(intpgeo%nlon,intpgeo%nlat,3)
 INTEGER(KIND=jpim)                :: old_order
 INTEGER(KIND=jpim)                :: max_radius, ifld, ipos
 INTEGER(KIND=jpim)                :: transition_zone

  ! ocean_avg_z.nc
  ! Temperature: short temperature(time, depth, Y, X) ;
  ! Sea ice: short aice(time, Y, X) ;

  CALL OPEN_ROMS_FILE(mergefile,ncid)

  ! Temperature short temperature(time, depth, Y, X) ;
  varname="temperature"
  CALL GET_ROMS_VAR_DIMENSION(ncid,varname,nx,ny,nz,nt)

  WRITE(6,*)'Fill geometry...'
  ! Set projection from temperature variable
  CALL READ_ROMS_PROJ(ncid,varname,ROMSgeo)

  WRITE(6,*)'Geometry of ROMSgeo'
  CALL print_geo(ROMSgeo)

  ! Read field
  ALLOCATE(sst_roms(nx,ny))
  CALL extract_roms_var(ncid,varname,sst_roms,[1,1,1,1],[nx,ny,1,1])

  ! Sea ice short aice(time, Y, X) ;
  varname="aice"
  CALL get_roms_var_dimension(ncid,varname,nx,ny,nz,nt)
  ALLOCATE(sic_roms(nx,ny))
  CALL extract_roms_var(ncid,varname,sic_roms,[1,1,1],[nx,ny,1])

  CALL close_roms_file(ncid)
  
  !-------------------------------------------------------------
  FMIN = MINVAL(sst_roms)
  FMAX = MAXVAL(sst_roms)
  FMEAN = SUM(sst_roms)/FLOAT(ROMSgeo%nlon*ROMSgeo%nlat)
  WRITE(6,*)' 1.  ROMS SST: '
  WRITE(6,*)' FMIN =', FMIN, ' FMEAN =', FMEAN, ' FMAX =', FMAX

  FMIN = MINVAL(sic_roms)
  FMAX = MAXVAL(sic_roms)
  FMEAN = SUM(sic_roms)/FLOAT(ROMSgeo%nlon*ROMSgeo%nlat)
  WRITE(6,*)'     ROMS SIC: '
  WRITE(6,*)' FMIN =', FMIN, ' FMEAN =', FMEAN, ' FMAX =', FMAX

  ! Define interpolation mask
  ALLOCATE(wmask(ROMSgeo%nlon,ROMSgeo%nlat))
  ALLOCATE(lmask(ROMSgeo%nlon,ROMSgeo%nlat))
  lmask = sst_roms < 1.E10
  WHERE( lmask )
    wmask=1
  ELSEWHERE
    wmask=0
  ENDWHERE
  wmask(1,:) = 0
  wmask(:,1) = 0
  wmask(ROMSgeo%nlon,:) = 0
  wmask(:,ROMSgeo%nlat) = 0

  transition_zone = 25
  DO ipos=1,transition_zone
    WHERE(wmask(ipos:ROMSgeo%nlon - ipos,ipos::ROMSgeo%nlat - 2*ipos) > 0)
      wmask(ipos:ROMSgeo%nlon - ipos,ipos::ROMSgeo%nlat - 2*ipos) = ipos/REAL(transition_zone, KIND=jprb)
    ENDWHERE
    WHERE(wmask(ipos::ROMSgeo%nlon - 2*ipos,ipos:ROMSgeo%nlat - ipos) > 0)
      wmask(ipos::ROMSgeo%nlon - 2*ipos,ipos:ROMSgeo%nlat - ipos) = ipos/REAL(transition_zone, KIND=jprb)
    ENDWHERE
  ENDDO

  ! Interpolation from ROMS domain to model domain 
  CALL clear_interpol
  CALL setup_interpol(ROMSgeo,intpgeo)
  CALL setup_weights(order,intpgeo,ROMSgeo,lmask)

  CALL interpolate(order, ROMSgeo%nlon, ROMSgeo%nlat,sst_roms, &
                          intpgeo%nlon, intpgeo%nlat,addfld(:,:,1))

  CALL interpolate(order, ROMSgeo%nlon, ROMSgeo%nlat,sic_roms, &
                          intpgeo%nlon, intpgeo%nlat,addfld(:,:,2))

  old_order = order
  order = 0

  CALL clear_interpol
  CALL setup_interpol(ROMSgeo,intpgeo)
  CALL setup_weights(order,intpgeo,ROMSgeo,lmask)

  CALL interpolate(order, ROMSgeo%nlon, ROMSgeo%nlat,wmask, &
                          intpgeo%nlon, intpgeo%nlat,addfld(:,:,3))
  order = old_order

  DEALLOCATE(lmask, wmask)
  ALLOCATE(lmask(intpgeo%nlon,intpgeo%nlat))
  ALLOCATE(wmask(intpgeo%nlon,intpgeo%nlat))

  max_radius = 20
  DO ifld=1,3

   IF ( ifld /= 3 ) THEN
    lmask = addfld(:,:,ifld) >= 0._jprb
    CALL fill_missing(intpgeo%nlon,intpgeo%nlat,max_radius, &
                    lmask,lmask,addfld(:,:,ifld), wmask,  &
                    .FALSE.,1.0_jprb,.FALSE.,0)
   ENDIF

   WHERE( .NOT. seamap )
    addfld(:,:,ifld) = missing_data
   ENDWHERE

  ENDDO

  DEALLOCATE(sst_roms, sic_roms)
  DEALLOCATE(lmask, wmask)

  WHERE(addfld(:,:,3) > 0)
    allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst) = &
    allfld(1:intpgeo%nlon,1:intpgeo%nlat,ksst)*(1 - addfld(:,:,3)) + addfld(:,:,1)*addfld(:,:,3)
    allfld(1:intpgeo%nlon,1:intpgeo%nlat,kice) = &
    allfld(1:intpgeo%nlon,1:intpgeo%nlat,kice)*(1 - addfld(:,:,3)) + addfld(:,:,2)*addfld(:,:,3)
  ENDWHERE
  CONTAINS

  SUBROUTINE check(status)
    USE netcdf, ONLY : nf90_noerr, nf90_strerror
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: status

    IF(STATUS /= nf90_noerr) THEN
       WRITE(6,*)TRIM(nf90_strerror(status))
       CALL FLUSH(6)
       CALL abort
    END IF
  END SUBROUTINE check

  SUBROUTINE OPEN_ROMS_FILE(mergefile,ncid)
    USE netcdf, ONLY : nf90_open,nf90_nowrite
    IMPLICIT NONE
    CHARACTER(LEN=*),   INTENT(IN) :: mergefile
    INTEGER(KIND=jpim),INTENT(OUT) :: ncid

    ! Open file
    CALL check(nf90_open(mergefile,nf90_nowrite,ncid))

  END SUBROUTINE OPEN_ROMS_FILE

  SUBROUTINE CLOSE_ROMS_FILE(ncid)
    USE netcdf, ONLY : nf90_close
    IMPLICIT NONE
    INTEGER(KIND=jpim),INTENT(IN) :: ncid

    ! Close file
    CALL check(nf90_close(ncid))

  END SUBROUTINE CLOSE_ROMS_FILE

  SUBROUTINE READ_ROMS_VAR_ATTS(ncid,varname,offset,scale_factor,units,fillValue)
    USE glkind,           ONLY : jpim,jprb
    USE netcdf,           ONLY : nf90_inquire_variable,nf90_inq_varid,nf90_inq_attname,nf90_get_att
    IMPLICIT NONE
    INTEGER(KIND=jpim), INTENT(IN)                 :: ncid
    CHARACTER(LEN=*),   INTENT(IN)                 :: varname
    REAL(KIND=jprb),    INTENT(OUT), OPTIONAL      :: offset
    REAL(KIND=jprb),    INTENT(OUT), OPTIONAL      :: scale_factor
    CHARACTER(LEN=*),   INTENT(OUT), OPTIONAL      :: units
    REAL(KIND=jprb),    INTENT(OUT), OPTIONAL      :: fillValue
    INTEGER(KIND=jpim),DIMENSION(:),ALLOCATABLE    :: atts
    INTEGER(KIND=jpim)                             :: jdim,varid,nAtts
    CHARACTER(LEN=1024)                            :: att_name

    REAL(KIND=jprb)                                :: loffset
    REAL(KIND=jprb)                                :: lscale_factor
    CHARACTER(LEN=1024)                            :: lunits
    REAL(KIND=jprb)                                :: lfillValue

    ! Find variable ID
    CALL check(nf90_inq_varid(ncid,varname,varid))

    ! How many attributs
    CALL check(nf90_inquire_variable(ncid,varid,nAtts=nAtts))

    ! Allocate dimensions and attributes
    ALLOCATE(atts(nAtts))

    loffset=0._jprb
    lscale_factor=1._jprb
    lfillValue=0._jprb
    lunits=''
    ! Find attributes
    DO jdim=1,nAtts
      CALL check(nf90_inq_attname(ncid,varid,jdim,att_name))
      SELECT CASE (TRIM(att_name))
        CASE ("add_offset")
          CALL check(nf90_get_att(ncid,varid,att_name,loffset))
        CASE ("scale_factor")
          CALL check(nf90_get_att(ncid,varid,att_name,lscale_factor))
        CASE ("_FillValue")
          CALL check(nf90_get_att(ncid,varid,att_name,lfillValue))
        CASE("units")
          CALL check(nf90_get_att(ncid,varid,att_name,lunits))
      END SELECT
    ENDDO

    IF(PRESENT(offset)) offset = loffset
    IF(PRESENT(scale_factor)) scale_factor = lscale_factor
    IF(PRESENT(fillValue)) fillValue = lfillValue
    IF(PRESENT(units)) units = TRIM(lunits)
  END SUBROUTINE READ_ROMS_VAR_ATTS

  SUBROUTINE EXTRACT_ROMS_VAR(ncid,varname,field,start,stride)
    USE netcdf,           ONLY : nf90_get_var,nf90_inq_varid
    USE konstants,        ONLY : tzero
    IMPLICIT NONE
    INTEGER(KIND=jpim), INTENT(IN)                 :: ncid
    CHARACTER(LEN=*),   INTENT(IN)                 :: varname
    REAL(KIND=jprb),DIMENSION(:,:),INTENT(OUT)     :: field
    INTEGER(KIND=jpim),DIMENSION(:),INTENT(IN)     :: start
    INTEGER(KIND=jpim),DIMENSION(:),INTENT(IN)     :: stride
    INTEGER(KIND=jpim)                             :: varid
    REAL(KIND=jprb)                                :: offset,scale_factor
    REAL(KIND=jprb)                                :: fillValue
    CHARACTER(LEN=1024)                            :: units

    ! Find variable ID
    CALL check(nf90_inq_varid(ncid,varname,varid))

    ! Find offset and scale
    CALL READ_ROMS_VAR_ATTS(ncid,varname,offset,scale_factor,units,fillValue)

    ! Read variable
    CALL check(nf90_get_var(ncid,varid,field,start,stride))

    ! Scale variable
    WHERE(field == fillValue)
      field = 1.E+20
    ELSEWHERE
      field=field*scale_factor + offset
    ENDWHERE
    IF ( TRIM(units) == "Celsius" ) THEN
      field=field+tzero
    ENDIF
  END SUBROUTINE EXTRACT_ROMS_VAR

  SUBROUTINE READ_ROMS_PROJ(ncid,varname,ROMSgeo)
    USE glkind,           ONLY : jpim,jprb
    USE typez,            ONLY : geometry
    USE netcdf,           ONLY : nf90_inquire_variable,nf90_inq_varid, &
                                 nf90_inq_attname,nf90_get_att,nf90_get_var
    IMPLICIT NONE
    INTEGER(KIND=jpim), INTENT(IN)                 :: ncid
    CHARACTER(LEN=*),   INTENT(IN)                 :: varname
    TYPE (geometry),    INTENT(INOUT)              :: ROMSgeo
    INTEGER(KIND=jpim),DIMENSION(:),ALLOCATABLE    :: atts
    INTEGER(KIND=jpim)                             :: jdim,varid,nProjAtts,iProj,nAtts,proj_id
    CHARACTER(LEN=1024)                            :: att_name,proj_name,proj_att_name,proj4_string,units
    INTEGER(KIND=jpim)                             :: nx,ny,nz,nt
    INTEGER(KIND=jpim)                             :: coord_id
    REAL(KIND=jprb), ALLOCATABLE, DIMENSION(:,:)   :: coord_2d
    REAL(KIND=jprb), DIMENSION(2)                  :: coord

    ! Find variable ID
    CALL check(nf90_inq_varid(ncid,varname,varid))

    ! How many attributs
    CALL check(nf90_inquire_variable(ncid,varid,nAtts=nAtts))

    ! Allocate dimensions and attributes
    ALLOCATE(atts(nAtts))

    ! Ask for information about attributes
    CALL check(nf90_inquire_variable(ncid,varid,nAtts=nAtts))

    ! Find attributes
    DO jdim=1,nAtts 
      CALL check(nf90_inq_attname(ncid,varid,jdim,att_name))
      SELECT CASE (TRIM(att_name))
        CASE ("grid_mapping")
          ! Read projection name
          CALL check(nf90_get_att(ncid,varid,att_name,proj_name))

          ! Find variable ID
          CALL check(nf90_inq_varid(ncid,proj_name,proj_id))
          CALL check(nf90_inquire_variable(ncid,proj_id,nAtts=nProjAtts))
          DO iProj=1,nProjAtts
            CALL check(nf90_inq_attname(ncid,proj_id,iProj,proj_att_name))
            SELECT CASE(TRIM(proj_att_name))
              CASE("proj4_string", "proj4")
                CALL check(nf90_get_att(ncid,proj_id,proj_att_name,proj4_string))
                CALL unwind_proj4(proj4_string, ROMSgeo)
            END SELECT
          ENDDO
      END SELECT
    ENDDO
    DEALLOCATE(atts)

    CALL get_roms_var_dimension(ncid, 'X', nx, ny, nz, nt)
    IF(ny == -1 .AND. nz == -1 .AND. nt == -1) THEN
      ROMSgeo%nlon = nx
    ELSE
      WRITE(6,*) 'Can not handle non-uniform grid'
      CALL ABORT
    ENDIF
    CALL get_roms_var_dimension(ncid, 'Y', nx, ny, nz, nt)
    IF(nx == -1 .AND. nz == -1 .AND. nt == -1) THEN
      ROMSgeo%nlat = ny
    ELSE
      WRITE(6,*) 'Can not handle non-uniform grid'
      CALL ABORT
    ENDIF

    CALL check(nf90_inq_varid(ncid, 'X', coord_id))
    CALL check(nf90_get_var(ncid, coord_id, coord, [1], [2]))
    CALL read_roms_var_atts(ncid,'X',UNITS=units)
    ROMSgeo%dlon = ABS(coord(2) - coord(1))
    IF(TRIM(units) == 'km') ROMSgeo%dlon = FLOOR(ROMSgeo%dlon*1000._jprb)

    CALL check(nf90_inq_varid(ncid, 'Y', coord_id))
    CALL check(nf90_get_var(ncid, coord_id, coord, [1], [2]))
    CALL read_roms_var_atts(ncid,'Y',UNITS=units)
    ROMSgeo%dlat = ABS(coord(2) - coord(1))
    IF(TRIM(units) == 'km') ROMSgeo%dlat = FLOOR(ROMSgeo%dlat*1000._jprb)

    ALLOCATE(coord_2d(ROMSgeo%nlon,ROMSgeo%nlat))
    CALL check(nf90_inq_varid(ncid, 'longitude', coord_id))
    CALL check(nf90_get_var(ncid, coord_id, coord_2d, [1,1], [ROMSgeo%nlon,ROMSgeo%nlat]))
    IF(coord_2d(1,1) < coord_2d(ROMSgeo%nlon,ROMSgeo%nlat)) THEN
      ROMSgeo%west = coord_2d(1,1)
      ROMSgeo%east = coord_2d(ROMSgeo%nlon,ROMSgeo%nlat)
    ELSE
      ROMSgeo%east = coord_2d(1,1)
      ROMSgeo%west = coord_2d(ROMSgeo%nlon,ROMSgeo%nlat)
    ENDIF

    CALL check(nf90_inq_varid(ncid, 'latitude', coord_id))
    CALL check(nf90_get_var(ncid, coord_id, coord_2d, [1,1],[ROMSgeo%nlon,ROMSgeo%nlat]))
    IF(coord_2d(1,1) < coord_2d(ROMSgeo%nlon,ROMSgeo%nlat)) THEN
      ROMSgeo%south = coord_2d(1,1)
      ROMSgeo%north = coord_2d(ROMSgeo%nlon,ROMSgeo%nlat)
    ELSE
      ROMSgeo%north = coord_2d(1,1)
      ROMSgeo%south = coord_2d(ROMSgeo%nlon,ROMSgeo%nlat)
    ENDIF
    DEALLOCATE(coord_2d)

    ! Make sure we are inside [-180,180]
    IF ( ROMSgeo%west <  -180._jprb ) ROMSgeo%west = ROMSgeo%west + 360._jprb
    IF ( ROMSgeo%west >=  180._jprb ) ROMSgeo%west = ROMSgeo%west - 360._jprb
    IF ( ROMSgeo%east <= -180._jprb ) ROMSgeo%east = ROMSgeo%east + 360._jprb
    IF ( ROMSgeo%east >   180._jprb ) ROMSgeo%east = ROMSgeo%east - 360._jprb

!    call check_geo(ROMSgeo)
  END SUBROUTINE READ_ROMS_PROJ

  SUBROUTINE UNWIND_PROJ4(proj4_string, geo)
    USE typez, ONLY : geometry, init_geo
    IMPLICIT NONE
    CHARACTER(LEN=*), INTENT(IN) :: proj4_string
    TYPE(geometry), INTENT(INOUT) :: geo

    INTEGER :: chunck_start, chunk_end
    INTEGER :: from, eq_sign_pos 
    LOGICAL :: end_of_input

    CHARACTER(LEN=128) :: key, key_value

    WRITE(*,*) 'Uwinding proj4 string:', TRIM(proj4_string)
    CALL init_geo(geo)

    end_of_input = .FALSE.
    from = 1
    DO WHILE(.NOT. end_of_input)
      chunck_start = INDEX(proj4_string(from:), '+')
      IF(chunck_start == 0) EXIT
      chunck_start = from + chunck_start - 1

      chunk_end =  INDEX(proj4_string(chunck_start + 1:), ' +')
      IF(chunk_end == 0) THEN
        chunk_end = LEN(proj4_string)
      ELSE
        chunk_end = chunck_start + chunk_end
      ENDIF

      eq_sign_pos = INDEX(proj4_string(chunck_start:chunk_end), '=')
      IF(eq_sign_pos == 0) THEN
        key = proj4_string(chunck_start + 1:chunk_end)
        key_value = ''
      ELSE
        key = TRIM(proj4_string(chunck_start + 1:chunck_start + eq_sign_pos - 2))
        key_value = TRIM(ADJUSTL(proj4_string(chunck_start + eq_sign_pos:chunk_end - 1)))
      END IF

      SELECT CASE(TRIM(key))
        CASE('proj')
          WRITE(*,*) 'proj=', TRIM(key_value)
          projection: SELECT CASE(TRIM(key_value))
            CASE('stere')
              geo%gridtype = 'polar_stereographic'
            CASE DEFAULT
              WRITE(*,*) 'Unknown projection: ', key_value
          END SELECT projection
        CASE('lat_0')
          WRITE(*,*) 'lat_0=', TRIM(key_value)
          READ(key_value, *) geo%polat
        CASE('lon_0')
          WRITE(*,*) 'lon_0=', TRIM(key_value)
          READ(key_value, *) geo%polon
          geo%projlon = geo%polon
        CASE('lat_ts')
          WRITE(*,*) 'lat_ts=', TRIM(key_value)
          READ(key_value, *) geo%projlat
        CASE DEFAULT
          WRITE(*,*) 'Skip key:', TRIM(key),'|', TRIM(key_value), '|'
      END SELECT
      from = chunk_end
      IF( FROM > LEN(proj4_string)) end_of_input = .TRUE.
    END DO
  END SUBROUTINE UNWIND_PROJ4

  SUBROUTINE GET_ROMS_VAR_DIMENSION(ncid,varname,nx,ny,nz,nt)
    USE glkind,           ONLY : jpim
    USE netcdf,           ONLY : nf90_inquire_variable,nf90_inquire_dimension,nf90_inq_varid
    IMPLICIT NONE
    INTEGER(KIND=jpim), INTENT(IN)    :: ncid
    CHARACTER(LEN=*),   INTENT(IN)    :: varname
    INTEGER(KIND=jpim), INTENT(OUT)   :: nx,ny,nz,nt
    INTEGER(KIND=jpim),DIMENSION(:),ALLOCATABLE :: dimids
    INTEGER(KIND=jpim)                :: jdim,varid,ndims
    CHARACTER(LEN=1024)               :: dim_name

    ! Find variable ID
    CALL check( nf90_inq_varid(ncid,varname,varid))

    ! How many dimensions and attributs
    CALL check(nf90_inquire_variable(ncid,varid,ndims=ndims))

    ! Allocate dimensions and attributes
    ALLOCATE(dimids(ndims))

    ! Ask for information about dimensions and attributes
    CALL check(nf90_inquire_variable(ncid,varid,dimids=dimids))
    nt=-1
    nx=-1
    ny=-1
    nz=-1
    ! Find dimensions
    DO jdim=1,ndims
      CALL check(nf90_inquire_dimension(ncid,dimids(jdim),name=dim_name))
      SELECT CASE (TRIM(dim_name))
        CASE ("time")
          CALL check(nf90_inquire_dimension(ncid,dimids(jdim),len=nt))
        CASE ("Y")
            CALL check(nf90_inquire_dimension(ncid,dimids(jdim),len=ny))
        CASE("X")
          CALL check(nf90_inquire_dimension(ncid,dimids(jdim),len=nx))
        CASE("Z", 'depth')
          CALL check(nf90_inquire_dimension(ncid,dimids(jdim),len=nz))
        CASE DEFAULT
          WRITE(6,*) "Unknown dimension: "//TRIM(dim_name)
      END SELECT
    ENDDO
    DEALLOCATE(dimids)
  END SUBROUTINE GET_ROMS_VAR_DIMENSION
END SUBROUTINE MERGE_ROMS
#endif
