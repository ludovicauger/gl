LOGICAL FUNCTION lget_proj_atts(geo, mxprojatts, projatts, nprojatts, cdprojname, cderr)
 !------------------------------------------------------------------------------
 !
 ! Fill array with projection attributes
 !
 ! Bert van Ulft, 2018, KNMI
 !
 !------------------------------------------------------------------------------
 ! Modules
 !------------------------------------------------------------------------------
 USE glkind,               ONLY : jpim, jprb
 USE typez,                ONLY : geometry, netcdf_att_type
 USE konstants,            ONLY : rearth
 USE namelist_control,     ONLY : printlev
 USE netcdf
 USE rotations,            ONLY : reglambert2, regpol
 
 !------------------------------------------------------------------------------
 ! Options
 !------------------------------------------------------------------------------
 IMPLICIT NONE
 
 !------------------------------------------------------------------------------
 ! Dummy variables
 !------------------------------------------------------------------------------
 TYPE(geometry),        INTENT(IN   ) :: geo                                    ! projection information
 INTEGER(KIND=JPIM),    INTENT(IN   ) :: mxprojatts                             ! size of projatts array
 TYPE(netcdf_att_type), INTENT(  OUT) :: projatts(mxprojatts)                   ! array with netcdf attributes
 INTEGER(KIND=jpim)   , INTENT(  OUT) :: nprojatts                              ! number of netcdf attributes for this projection
 CHARACTER(LEN=*),      INTENT(  OUT) :: cdprojname                             ! name of the projection for variable name
 CHARACTER(LEN=*),      INTENT(  OUT) :: cderr                                  ! a string for error handling
 
 !------------------------------------------------------------------------------
 ! Local variables
 !------------------------------------------------------------------------------
 CHARACTER(LEN=*),   PARAMETER     :: MYNAME    = "lget_proj_atts"              ! name of routine/function
 
 REAL(KIND=jprb)                   :: x0, y0                                    ! FE and FN, x and y of first proj grid point
 REAL(KIND=jprb)                   :: west, south                               ! temporary coordinates, needed because geo is intent(in), regpol expects inout
 CHARACTER(LEN=256)                :: clproj4                                   ! temporary string for proj4
 
 !------------------------------------------------------------------------------
 
 IF (printlev > 1) THEN
    WRITE(6,*) '+++ Entering ' // MYNAME
    WRITE(6,*) 'DEBUG gridtype  : ',geo%gridtype
    WRITE(6,*) 'DEBUG lonc      : ',geo%lonc
    WRITE(6,*) 'DEBUG latc      : ',geo%latc
    WRITE(6,*) 'DEBUG projlon   : ',geo%projlon
    WRITE(6,*) 'DEBUG projlat   : ',geo%projlat
 ENDIF
 
 ! Initialize
 lget_proj_atts = .FALSE.
 
 ! First settings
 ! NOTE: nprojatts must match the number of attributes set in the following SELECT statement
 SELECT CASE (TRIM(geo%gridtype))
    CASE('mercator')
       ! Mercator
       cdprojname = "Mercator"
       nprojatts = 4
    CASE('lambert')
       ! Lambert conformal
       cdprojname = "Lambert_Conformal"
       nprojatts = 8
    CASE('polar_stereographic')
       ! Polar stereographic
       cdprojname = "Polar_Stereographic"
       nprojatts = 8
    CASE DEFAULT
       ! unknown/unsupported grid projection
       WRITE(6, *) 'Unsupported projection: ', geo%gridtype
       cdprojname = "Unknown_Projection_" // TRIM(geo%gridtype)
       nprojatts = 0
 END SELECT
 
 ! Check projatts array is sufficiently large
 IF (nprojatts > mxprojatts) THEN
    WRITE (cderr, '(a, i3, a, i3)') ' ERROR: Number of projection attributes for ' // TRIM(cdprojname) // &
       & ' too large for array projatts, check code. ', nprojatts, ' > ', mxprojatts
    GOTO 9999
 ENDIF
 
 ! Projection attributes
 SELECT CASE (TRIM(geo%gridtype))
    CASE('mercator')
       ! Mercator, attributes not tested properly, false_easting and false_northing are missing
       ! Prepare proj4 string
       WRITE (clproj4, '("+proj=merc +lat_ts=",F0.6," +lon_0=",F0.6," +k_0=1.0" )') geo%projlat, geo%projlon
       
       ! Fill attributes
       projatts(1) = netcdf_att_type('grid_mapping_name', NF90_CHAR,  'mercator', 0, 0)
       projatts(2) = netcdf_att_type('longitude_of_projection_origin', NF90_FLOAT, '', 0, geo%projlon)
       projatts(3) = netcdf_att_type('standard_parallel', NF90_FLOAT, '', 0, geo%projlat)
       projatts(4) = netcdf_att_type('proj4', NF90_CHAR, TRIM(clproj4), 0, 0)
    CASE('lambert')
       ! Lambert conformal
       ! Currently only 1 standard parellel is supported
       IF (ABS(geo%projlat - geo%projlat2) > 1.e-6_jprb) THEN
          cderr = ' ERROR: geo%projlat and geo%projlat2 are not equal. ' // &
                & 'This is not supported yet, only one standard_parallel attribute is written.'
          GOTO 9999
       ENDIF
           
       ! Get false_easting and false_northing: x and y of first grid point southwest
       CALL reglambert2(geo%west, geo%south, x0, y0, geo%projlon, geo%projlat, geo%projlat2, 1)
       
       ! Prepare proj4 string
       WRITE (clproj4, '("+proj=lcc +lat_1=",F0.6," +lat_2=",F0.6," +lat_0=",F0.6," +lon_0=",F0.6,' // &
          & '" +k_0=1.0 +x_0=",F0.6," +y_0=",F0.6," +a=",F0.6," +b=",F0.6)') &
          & geo%projlat, geo%projlat2, geo%projlat, geo%projlon, -x0, -y0, rearth, rearth
       
       ! Fill attributes
       projatts(1) = netcdf_att_type('grid_mapping_name', NF90_CHAR,  'lambert_conformal_conic', 0, 0)
       projatts(2) = netcdf_att_type('standard_parallel', NF90_FLOAT, '', 0, geo%projlat)
       projatts(3) = netcdf_att_type('longitude_of_central_meridian', NF90_FLOAT, '', 0, geo%projlon)
       projatts(4) = netcdf_att_type('latitude_of_projection_origin', NF90_FLOAT, '', 0, geo%projlat)
       projatts(5) = netcdf_att_type('false_easting', NF90_FLOAT, '', 0, -x0)
       projatts(6) = netcdf_att_type('false_northing', NF90_FLOAT, '', 0, -y0)
       projatts(7) = netcdf_att_type('earth_radius', NF90_FLOAT, '', 0, rearth)
       projatts(8) = netcdf_att_type('proj4', NF90_CHAR, TRIM(clproj4), 0, 0)
    CASE('polar_stereographic')
       ! Polar stereographic
       ! Get false_easting and false_northing: x and y of first grid point southwest, relative to pole
       ! Returns index, so need to multiply with grid size to get metres
       west=geo%west
       south=geo%south
       CALL regpol(.FALSE., west, south, x0, y0, &
          & geo%dlon, geo%projlat, geo%projlon, geo%projlat, geo%projlon)
       x0 = (x0 - 1.0_jprb)*geo%dlon
       y0 = (y0 - 1.0_jprb)*geo%dlon
       
       ! Prepare proj4 string
       WRITE (clproj4, '("+proj=stere +lat_0=",F0.6," +lat_ts=",F0.6," +lon_0=",F0.6,' // &
          & '" +k_0=1.0 +x_0=",F0.6," +y_0=",F0.6," +a=",F0.6," +b=",F0.6)') &
          & geo%projlat, geo%projlat, geo%projlon, -x0, -y0, rearth, rearth
       
       ! Fill attributes
       projatts(1) = netcdf_att_type('grid_mapping_name', NF90_CHAR,'polar_stereographic', 0, 0)
       projatts(2) = netcdf_att_type('straight_vertical_longitude_from_pole',NF90_FLOAT, '', 0, geo%projlon)
       projatts(3) = netcdf_att_type('latitude_of_projection_origin',NF90_FLOAT, '', 0, geo%projlat)
       projatts(4) = netcdf_att_type('standard_parallel', NF90_FLOAT, '', 0,geo%projlat)
       projatts(5) = netcdf_att_type('false_easting', NF90_FLOAT, '', 0, -x0)
       projatts(6) = netcdf_att_type('false_northing', NF90_FLOAT, '', 0, -y0)
       projatts(7) = netcdf_att_type('earth_radius', NF90_FLOAT, '', 0, rearth)
       projatts(8) = netcdf_att_type('proj4', NF90_CHAR, TRIM(clproj4), 0, 0)
 END SELECT
 
 ! done
 lget_proj_atts = .TRUE.

9999 CONTINUE
 IF (.NOT. lget_proj_atts) THEN
    cderr = MYNAME // ' -> ' // TRIM(cderr)
 ENDIF
 IF (printlev > 1) THEN
    WRITE(6,*) '--- Exiting ' // MYNAME
 ENDIF
END FUNCTION lget_proj_atts
