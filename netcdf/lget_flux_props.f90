LOGICAL FUNCTION lget_flux_props(t, cderr)
 !------------------------------------------------------------------------------
 !
 ! Derive new netcdf names and units for flux fields from accumulated fields
 !
 ! Bert van Ulft, 2017, KNMI
 !
 !------------------------------------------------------------------------------
 ! Modules
 !------------------------------------------------------------------------------
 USE glkind,               ONLY : jpim
 USE typez,                ONLY : nctrans
 USE namelist_control,     ONLY : printlev
 
 !------------------------------------------------------------------------------
 ! Options
 !------------------------------------------------------------------------------
 IMPLICIT NONE
 
 !------------------------------------------------------------------------------
 ! Dummy variables
 !------------------------------------------------------------------------------
 TYPE(nctrans),    INTENT(INOUT)   :: t
 CHARACTER(LEN=*), INTENT(  OUT)   :: cderr                                     ! a string for error handling
 
 !------------------------------------------------------------------------------
 ! Local variables
 !------------------------------------------------------------------------------
 CHARACTER(LEN=*),   PARAMETER     :: MYNAME    = "lget_flux_props"             ! name of routine/function
 
 INTEGER(KIND=jpim)                :: ilen
 
 !------------------------------------------------------------------------------
 
 IF (printlev > 1) THEN
    WRITE(6,*) '+++ Entering ' // MYNAME
 ENDIF
 
 ! Initialize
 lget_flux_props = .FALSE.
 
 ! Derive new units, original divided by interval in seconds
 SELECT CASE (TRIM(t%unit))
    CASE ('J m-2')
       t%unit = 'W m-2'
    CASE ('kg m-2')
       t%unit = TRIM(t%unit) // ' s-1'
    CASE ('kg m-1 s-1')
       t%unit = 'kg m-1 s-2'
    CASE ('Pa s')
       t%unit = 'Pa'
    CASE ('s')
       t%unit = '1'
    CASE ('% s')
       t%unit = '%'
    CASE DEFAULT
       cderr = ' ERROR: Cannot derive flux units from accumulated units for ' // TRIM(t%full_name) // &
             & '; ncname: ' // TRIM(t%ncname) // '; original units: ' // TRIM(t%unit)
       GOTO 9999
 END SELECT
 
 ! Derive new standard name
 ilen = LEN_TRIM(t%s_name)
 IF (t%s_name(1:12) == 'accumulated_') THEN
    ! Strip "accumulated_" from start, e.g. accumulated_surface_net_shortwave_radiation_flux
    t%s_name = t%s_name(13:ilen)
 ELSEIF (t%s_name(ilen-6:ilen) == '_amount') THEN
    ! Strip "amount", append "flux", e.g. precipitation_amount
    t%s_name = t%s_name(1:ilen-6) // 'flux'
 ELSE
    cderr = ' ERROR: Cannot convert accumulated standard name to flux name for ' // TRIM(t%full_name) // &
          & '; Standard name: ' // TRIM(t%s_name) // &
          & '. Modify name in nc_tab.h or modify conversion in ' // MYNAME // '.'
    GOTO 9999
 ENDIF
 
 ! Derive new long name
 ilen = LEN_TRIM(t%l_name)
 IF (t%l_name(1:12) == 'Accumulated ') THEN
    ! Strip "Accumulated " from start
    t%l_name = t%l_name(13:ilen)
 ELSE
    cderr = ' ERROR: Cannot convert accumulated long name to flux name for ' // TRIM(t%full_name) // &
          & '; Long name: ' // TRIM(t%l_name) // &
          & '. Modify name in nc_tab.h or modify conversion in ' // MYNAME // '.'
    GOTO 9999
 ENDIF
 
 ! done
 lget_flux_props = .TRUE.

9999 CONTINUE
 IF (.NOT. lget_flux_props) THEN
    cderr = MYNAME // ' -> ' // TRIM(cderr)
 ENDIF
 IF (printlev > 1) THEN
    WRITE(6,*) '--- Exiting ' // MYNAME
 ENDIF
END FUNCTION lget_flux_props
