SUBROUTINE find_grib2_tol(faname,shortname,tol)

 IMPLICIT NONE

 CHARACTER(LEN=*), INTENT(IN   ) :: faname,shortname
 CHARACTER(LEN=*), INTENT(INOUT) :: tol

 IF ( TRIM(faname) /= '#' ) THEN
  SELECT CASE(TRIM(faname))
   CASE('SURFLIFTCONDLEV')
    tol = 'adiabaticCondensation'
   CASE('SURFFREECONVLEV')
    tol = 'levelFreeConvection'
   CASE('SURFEQUILIBRLEV')
    tol = 'levelNeutralBuoyancy'
  END SELECT
 ELSEIF ( TRIM(shortname) /= '#' ) THEN
  SELECT CASE(TRIM(shortname))
   CASE('lcl')
    tol = 'adiabaticCondensation'
   CASE('lfc')
    tol = 'levelFreeConvection'
   CASE('lnb')
    tol = 'levelNeutralBuoyancy'
  END SELECT
  RETURN
 ENDIF

END SUBROUTINE find_grib2_tol
