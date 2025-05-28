SUBROUTINE prep_grib2(gid,key,geo)

  !
  ! Set the basic GRIB2 information assumed 
  ! valid for all fields in the output file.
  !
  ! Ulf Andrae, SMHI, 2013
  !

  USE glkind,           ONLY : jprb
  USE typez,            ONLY : geometry,grib_api_key
  USE namelist_control, ONLY : ahalf,bhalf,uvrelativetogrid
  USE grib_api, ONLY : grib_set

  IMPLICIT NONE

  ! Input
  INTEGER,            INTENT(IN   ) :: gid  
  TYPE(grib_api_key), INTENT(INOUT) :: key  
  TYPE(geometry),     INTENT(IN   ) :: geo

  ! Local
  REAL(KIND=jprb), ALLOCATABLE :: pv(:)
  REAL(KIND=jprb) :: projlon

  

  !-------------------------------------------------------------

  key%gv = 2

  ! Set GRIB1 basic stuff
  CALL grib_set(gid,'editionNumber'                ,key%gv        )
  CALL grib_set(gid,'tablesVersion'                ,21            )
  CALL grib_set(gid,'centre'                       ,geo%center    )
  CALL grib_set(gid,'subCentre'                    ,geo%subcenter )
  CALL grib_set(gid,'generatingProcessIdentifier'  ,geo%process   )

  ! Set general date/time information
  CALL grib_set(gid,'dataDate'            ,key%date      )
  CALL grib_set(gid,'dataTime'            ,key%time/100  )

  ! Set geometry and scanning direction
  CALL grib_set(gid,'iScansNegatively',geo%scani_neg)
  CALL grib_set(gid,'jScansPositively',geo%scanj_pos)
  CALL grib_set(gid,'uvRelativeToGrid',uvrelativetogrid)

  IF ( geo%scani_pos == 1 ) THEN
    CALL grib_set(gid,'longitudeOfFirstGridPointInDegrees',geo%west  )
    CALL grib_set(gid,'longitudeOfLastGridPointInDegrees' ,geo%east  )
  ELSE
    CALL grib_set(gid,'longitudeOfFirstGridPointInDegrees',geo%east  )
    CALL grib_set(gid,'longitudeOfLastGridPointInDegrees' ,geo%west  )
  ENDIF
  IF ( geo%scanj_pos == 1 ) THEN 
    CALL grib_set(gid,'latitudeOfFirstGridPointInDegrees' ,geo%south )
    CALL grib_set(gid,'latitudeOfLastGridPointInDegrees'  ,geo%north )
  ELSE
    CALL grib_set(gid,'latitudeOfFirstGridPointInDegrees' ,geo%north )
    CALL grib_set(gid,'latitudeOfLastGridPointInDegrees'  ,geo%south )
  ENDIF
  CALL grib_set(gid,'Nx'                                   ,geo%nlon  )
  CALL grib_set(gid,'Ny'                                   ,geo%nlat  )
  CALL grib_set(gid,'shapeOfTheEarth'                      ,6         )

  IF ( geo%gridtype_output /= "#" ) THEN

    CALL grib_set(gid,'gridType' ,geo%gridtype_output)
    IF ( geo%nlon_i >= 0 .AND. geo%nlat_i >= 0 ) THEN
      CALL grib_set(gid,'Nux',geo%nlon)
      CALL grib_set(gid,'Nuy',geo%nlat)
      CALL grib_set(gid,'Ncx',geo%nlon_i)
      CALL grib_set(gid,'Ncy',geo%nlat_i)
    ENDIF
  ELSE
    CALL grib_set(gid,'gridType' ,geo%gridtype)
  ENDIF

  SELECT CASE(TRIM(geo%gridtype))

    CASE('regular_ll')

      CALL grib_set(gid,'iDirectionIncrementInDegrees'      ,geo%dlon )
      CALL grib_set(gid,'jDirectionIncrementInDegrees'      ,geo%dlat )

    CASE('rotated_ll')

      CALL grib_set(gid,'iDirectionIncrementInDegrees'      ,geo%dlon )
      CALL grib_set(gid,'jDirectionIncrementInDegrees'      ,geo%dlat )
      CALL grib_set(gid,'latitudeOfSouthernPoleInDegrees'   ,geo%polat)
      CALL grib_set(gid,'longitudeOfSouthernPoleInDegrees'  ,geo%polon)

    CASE('polar_stereographic')

      CALL grib_set(gid,'orientationOfTheGridInDegrees',geo%projlon )
      CALL grib_set(gid,'LaDInDegrees',geo%projlat )
      CALL grib_set(gid,'DxInMetres',geo%dlon )
      CALL grib_set(gid,'DyInMetres',geo%dlat )

    CASE('lambert')

      projlon = geo%projlon
      IF ( projlon < 0._JPRB ) projlon = projlon + 360._jprb
      CALL grib_set(gid,'LoVInDegrees',    projlon )
      CALL grib_set(gid,'Latin1InDegrees', geo%projlat )
      CALL grib_set(gid,'Latin2InDegrees', geo%projlat2 )
      CALL grib_set(gid,'LaD', geo%projlat*1.e6_jprb )
      CALL grib_set(gid,'DxInMetres',      geo%dlon )
      CALL grib_set(gid,'DyInMetres',      geo%dlat )
      CALL grib_set(gid,'latitudeOfSouthernPoleInDegrees',-90._jprb)
      CALL grib_set(gid,'longitudeOfSouthernPoleInDegrees',0.0_jprb)

    CASE DEFAULT

       WRITE(6,*)'Cannot handle this projection',TRIM(geo%gridtype)
       CALL abort

  END SELECT

  ! Set vertical level information
  IF (ALL(ahalf < 1.e-6_jprb ) .AND. &
      ALL(bhalf < 1.e-6_jprb ) ) THEN
    CALL grib_set(gid,'PVPresent',0)
  ELSE

    ALLOCATE(pv((geo%nlev+1)*2))
    pv(1:geo%nlev+1) = ahalf(1:geo%nlev+1)
    pv(geo%nlev+2:)  = bhalf(1:geo%nlev+1)

    CALL grib_set(gid,'PVPresent',1)
    CALL grib_set(gid,'pv',pv)

    DEALLOCATE(pv)

  ENDIF

  RETURN

END SUBROUTINE prep_grib2
