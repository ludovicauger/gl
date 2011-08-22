SUBROUTINE select_grib_field(gid,i)

 !
 ! Select a grib message from an index retrieveal
 !
 ! Ulf Andrae, SMHI, 2011
 ! 

 USE grib_api, ONLY : grib_index_select
 USE grib_api_list, ONLY : glist

 IMPLICIT NONE

 INTEGER, INTENT(IN   ) :: gid,i

 !------------------------------------------------

 CALL grib_index_select(glist(gid)%idx,'editionNumber',       glist(gid)%key(i)%gv      )
 CALL grib_index_select(glist(gid)%idx,'shortName',           glist(gid)%key(i)%shortname)
 CALL grib_index_select(glist(gid)%idx,'dataDate',            glist(gid)%key(i)%date     )
 CALL grib_index_select(glist(gid)%idx,'dataTime',            glist(gid)%key(i)%time     )
 CALL grib_index_select(glist(gid)%idx,'startStep',           glist(gid)%key(i)%startstep)
 CALL grib_index_select(glist(gid)%idx,'endStep',             glist(gid)%key(i)%endstep  )
 CALL grib_index_select(glist(gid)%idx,'typeOfLevel',         glist(gid)%key(i)%levtype  )
 CALL grib_index_select(glist(gid)%idx,'level',               glist(gid)%key(i)%level    )

END SUBROUTINE select_grib_field
