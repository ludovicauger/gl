SUBROUTINE ECSWI_TESSEL(MOIST, SWI, NLON, NLAT)

 ! Modules

 USE glkind, ONLY: jpim,jprb

 ! Compute Soil Wetness Index from Soil Moisture
 ! for ECMWF (TESSEL) soil parameters - compare the computation at
 ! http://www.ecmwf.int/products/changes/soil_hydrology_cy32r3/index.html

 IMPLICIT NONE

 ! Field Capacity and wilting point (Clapp-Hornberger)

 REAL(KIND=jprb), PARAMETER :: PFC = 0.323
 REAL(KIND=jprb), PARAMETER :: PWP = 0.171

 ! Input/Output arguments

 INTEGER(KIND=jpim), INTENT(IN) :: NLON, NLAT
 REAL(KIND=jprb), INTENT(IN)    :: MOIST(NLON, NLAT)
 REAL(KIND=jprb), INTENT(OUT)   :: SWI  (NLON, NLAT)

 ! Local variables

 INTEGER(KIND=jpim) :: JLON, JLAT
 REAL(KIND=jprb)    :: ZSWI

 DO JLAT = 1, NLAT
    DO JLON = 1, NLON

       ZSWI = (MOIST(JLON, JLAT) - PWP) / &
            & (PFC               - PWP)

       SWI(JLON, JLAT) = MAX(0._jprb, MIN(1._jprb, ZSWI))

    ENDDO
 ENDDO

RETURN
END
