SUBROUTINE select_grib_field(gid,i)

 !
 ! Select a grib message from an index retrieveal
 !
 ! Ulf Andrae, SMHI, 2011-2017
 ! 

 USE glkind, ONLY : jpim
 USE typez, ONLY : grib_api_key
 USE grib_api, ONLY : grib_index_select
 USE grib_api_list, ONLY : glist,pertnum_in_index
 USE namelist_control, ONLY : lignore_shortname

 IMPLICIT NONE

 INTEGER(KIND=jpim), INTENT(IN   ) :: gid,i

 !------------------------------------------------

 CALL grib_index_select(glist(gid)%idx,'editionNumber',       glist(gid)%key(i)%gv       )
 CALL grib_index_select(glist(gid)%idx,'dataDate',            glist(gid)%key(i)%date     )
 CALL grib_index_select(glist(gid)%idx,'dataTime',            glist(gid)%key(i)%time     )
 CALL grib_index_select(glist(gid)%idx,'startStep',           glist(gid)%key(i)%startstep)
 CALL grib_index_select(glist(gid)%idx,'endStep',             glist(gid)%key(i)%endstep  )
 CALL grib_index_select(glist(gid)%idx,'timeRangeIndicator',  glist(gid)%key(i)%tri      )
 CALL grib_index_select(glist(gid)%idx,'typeOfLevel',         glist(gid)%key(i)%levtype  )
 CALL grib_index_select(glist(gid)%idx,'level',               glist(gid)%key(i)%level    )
 IF ( lignore_shortname ) THEN
   CALL grib_index_select(glist(gid)%idx,'indicatorOfParameter',glist(gid)%key(i)%pid)
 ELSE
   CALL grib_index_select(glist(gid)%idx,'shortName',           glist(gid)%key(i)%shortname)
 ENDIF

 IF ( pertnum_in_index ) THEN
   IF ( glist(gid)%key(i)%member /= -1 ) &
   CALL grib_index_select(glist(gid)%idx,'perturbationNumber'  , glist(gid)%key(i)%member)
 ENDIF

END SUBROUTINE select_grib_field
