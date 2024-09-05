SUBROUTINE ncread(nid,nlon,nlat,inkey,fld)

  USE glkind,    ONLY: jpim,jprb
  USE grib_api_list,    ONLY : glist,lgribprint
  USE typez,    ONLY: grib_api_key
  USE netcdf,   ONLY : nf90_get_var,nf90_get_att,nf90_inq_varid
  USE nc_stuff, ONLY : check_fg_an
  USE namelist_control, ONLY : rmisval,printlev

  IMPLICIT NONE

  ! Input
  INTEGER(KIND=jpim), INTENT(IN   ) :: nid               ! File index
  INTEGER(KIND=jpim), INTENT(IN   ) :: nlon,nlat         ! Expected dimension of field
  TYPE(grib_api_key), INTENT(INOUT) :: inkey             ! Field id key
  REAL(KIND=jprb),    INTENT(OUT  ) :: fld(nlon,nlat)    ! Output field

  REAL(KIND=jprb) :: misval
  !----------------------------------

  ! Read the data.
  CALL check_fg_an(nf90_get_var(glist(nid)%unit,inkey%nmiss,fld))
  CALL check_fg_an(nf90_get_att(glist(nid)%unit,inkey%nmiss,'_FillValue',misval))

  WHERE( ABS(fld-misval)<1.e-6_jprb ) fld = rmisval

  IF ( printlev > 0 ) CALL print_grib_api_key('Read:',inkey,.FALSE.)

  RETURN

END SUBROUTINE ncread
