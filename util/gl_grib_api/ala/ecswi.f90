SUBROUTINE ECSWI(MOIST, SLT, SWI, NLON, NLAT)

 ! Modules

 USE glkind, ONLY: jpim,jprb

 ! Compute Soil Wetness Index from Soil Type, Soil Moisture
 ! for ECMWF soil parameters - compare the computation at
 ! http://www.ecmwf.int/products/changes/soil_hydrology_cy32r3/index.html

 IMPLICIT NONE

 ! Field Capacity for the six Soil Texture Types

 REAL(KIND=jprb), PARAMETER :: PFC(6) = (/0.242,0.346,0.382,0.448,0.541,0.662/)

 ! Wilting Point for the six Soil Texture Types

 REAL(KIND=jprb), PARAMETER :: PWP(6) = (/0.059,0.151,0.133,0.279,0.335,0.267/)

 ! Input/Output arguments

 INTEGER(KIND=jpim), INTENT(IN) :: NLON, NLAT
 REAL(KIND=jprb), INTENT(IN)    :: MOIST(NLON, NLAT)
 REAL(KIND=jprb), INTENT(IN)    :: SLT  (NLON, NLAT)
 REAL(KIND=jprb), INTENT(OUT)   :: SWI  (NLON, NLAT)

 ! Local variables

 INTEGER(KIND=jpim) :: JLON, JLAT, ISLT
 REAL(KIND=jprb)    :: ZSWI

 DO JLAT = 1, NLAT
    DO JLON = 1, NLON

       ISLT = NINT(MAX(1._jprb, MIN(6._jprb, SLT(JLON, JLAT))))

       IF (MOIST(JLON, JLAT) >= PWP(ISLT)) THEN
          ZSWI = (MOIST(JLON, JLAT) - PWP(ISLT)) / &
               & (PFC(ISLT)         - PWP(ISLT))
       ELSE
          ZSWI = (MOIST(JLON, JLAT) - PWP(ISLT)) / PWP(ISLT)
       ENDIF

       SWI(JLON, JLAT) = MIN(1._jprb, ZSWI)

    ENDDO
 ENDDO

RETURN
END SUBROUTINE ECSWI
