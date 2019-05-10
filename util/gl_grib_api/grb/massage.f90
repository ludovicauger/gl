SUBROUTINE massage(nreadkey,fld)

 !
 ! Massage arbitrary fields
 !
 ! Ulf Andrae, SMHI, 2019
 !

 USE glkind, ONLY : jprb,jpim
 USE namelist_control, ONLY : outgeo,readkey,printlev
 USE typez, ONLY : grib_api_key

 IMPLICIT NONE

 INTEGER(KIND=jpim),      INTENT(IN   ) :: nreadkey
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: fld(outgeo%nlon,outgeo%nlat,nreadkey)

 
 REAL(KIND=jprb), POINTER :: wrk(:,:) => NULL()
 REAL(KIND=jprb) :: tmp(outgeo%nlon,outgeo%nlat) 
 INTEGER(KIND=jpim) :: i,npt
 LOGICAL :: lfix


 npt = outgeo%nlon*outgeo%nlat

 DO i=1,nreadkey
  lfix = .FALSE.
  SELECT CASE(TRIM(readkey(i)%shortname))
   ! Remove values below zero
   CASE('ciwc_cond','cwat_cond', &
        'grpl_cond','rain_cond', &
        'snow_cond','r','q')

    lfix = .TRUE.
    wrk => fld(:,:,i)
    tmp = wrk
    WHERE( wrk < 1.e-15_jprb )
      wrk= 0.0_jprb
    END WHERE

  END SELECT

  IF ( lfix .AND. printlev > 1 ) THEN
   WRITE(6,*)'Massage done for:',TRIM(readkey(i)%shortname)
   WRITE(6,*)' old:',MINVAL(tmp),SUM(tmp)/FLOAT(npt),MAXVAL(tmp)
   WRITE(6,*)' new:',MINVAL(wrk),SUM(wrk)/FLOAT(npt),MAXVAL(wrk)
  ENDIF

 ENDDO

 NULLIFY(wrk)

END SUBROUTINE massage
SUBROUTINE massage1d(key,fld)

 !
 ! Massage arbitrary fields
 !
 ! Ulf Andrae, SMHI, 2019
 !

 USE glkind, ONLY : jprb,jpim
 USE namelist_control, ONLY : outgeo,printlev
 USE typez, ONLY : grib_api_key

 IMPLICIT NONE

 TYPE(grib_api_key),      INTENT(IN   ) :: key
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: fld(outgeo%nlon,outgeo%nlat)

 
 REAL(KIND=jprb), POINTER :: wrk(:,:) => NULL()
 REAL(KIND=jprb) :: tmp(outgeo%nlon,outgeo%nlat) 
 INTEGER(KIND=jpim) :: i,npt
 LOGICAL :: lfix

 npt = outgeo%nlon*outgeo%nlat

 lfix = .FALSE.
 SELECT CASE(TRIM(key%shortname))
   ! Remove values below zero
   CASE('ciwc_cond','cwat_cond', &
        'grpl_cond','rain_cond', &
        'snow_cond','r','q')

    lfix = .TRUE.
    wrk => fld(:,:)
    tmp = wrk
    WHERE( wrk < 1.e-15_jprb )
      wrk= 0.0_jprb
    END WHERE

 END SELECT

 IF ( lfix .AND. printlev > 1 ) THEN
  WRITE(6,*)'Massage done for:',TRIM(key%shortname)
  WRITE(6,*)' old:',MINVAL(tmp),SUM(tmp)/FLOAT(npt),MAXVAL(tmp)
  WRITE(6,*)' new:',MINVAL(wrk),SUM(wrk)/FLOAT(npt),MAXVAL(wrk)
 ENDIF

 NULLIFY(wrk)

END SUBROUTINE massage1d
