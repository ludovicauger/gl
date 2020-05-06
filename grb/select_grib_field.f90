SUBROUTINE select_grib_field(gid,i)

 !
 ! Select a grib message from an index retreveal
 !
 ! Ulf Andrae, SMHI, 2011-2017
 ! 

 USE glkind,           ONLY : jpim
 USE typez,            ONLY : grib_api_key
 USE grib_api_list,    ONLY : glist,pertnum_in_index
 USE namelist_control, ONLY : lignore_shortname
 USE grib_api, ONLY : grib_index_select

 IMPLICIT NONE

 INTEGER(KIND=jpim), INTENT(IN   ) :: gid,i
 INTEGER(KIND=jpim) :: pdtn
 CHARACTER(LEN=10) :: cmember

 !------------------------------------------------

 CALL grib_index_select(glist(gid)%idx,'editionNumber',       glist(gid)%key(i)%gv       )
 CALL grib_index_select(glist(gid)%idx,'dataDate',            glist(gid)%key(i)%date     )
 CALL grib_index_select(glist(gid)%idx,'dataTime',            glist(gid)%key(i)%time     )
 CALL grib_index_select(glist(gid)%idx,'typeOfLevel',         glist(gid)%key(i)%levtype  )
 CALL grib_index_select(glist(gid)%idx,'level',               glist(gid)%key(i)%level    )
 IF ( lignore_shortname ) THEN
   CALL grib_index_select(glist(gid)%idx,'indicatorOfParameter',glist(gid)%key(i)%pid)
 ELSE
   CALL grib_index_select(glist(gid)%idx,'shortName',           glist(gid)%key(i)%shortname)
 ENDIF

 IF ( pertnum_in_index ) THEN
   cmember= ''
   SELECT CASE(glist(gid)%key(i)%member)
    CASE(0:9)
     WRITE(cmember(1:1),'(I1.1)') glist(gid)%key(i)%member
    CASE(10:99)
     WRITE(cmember(1:2),'(I2.2)') glist(gid)%key(i)%member
    CASE(100:999)
     WRITE(cmember(1:3),'(I3.3)') glist(gid)%key(i)%member
    CASE DEFAULT
    cmember = 'undef'
   END SELECT
   CALL grib_index_select(glist(gid)%idx,'perturbationNumber'  , cmember)
 ENDIF

END SUBROUTINE select_grib_field
