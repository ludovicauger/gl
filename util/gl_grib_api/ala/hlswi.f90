SUBROUTINE HLSWI(SOIL, MOIST, FRAC, SWI, NLON, NLAT, NTYPE)

 ! Modules

 USE glkind, ONLY: jpim,jprb

 ! Compute Soil Wetness Index from Soil Type, Soil Wetness
 ! for HIRLAM soil parameters - compare the HIRLAM routine
 ! with the same name in library prpo.

 IMPLICIT NONE

 ! Constants for computing Soil Wetness Index
 ! First, the Clay fraction for each type of soil (1..11)

 REAL(KIND=jprb), PARAMETER :: &
    CLAY(1:11) = &
       (/ 3._jprb, 6._jprb,10._jprb,13._jprb,18._jprb, &
         27._jprb,34._jprb,34._jprb,42._jprb,47._jprb,58._jprb/)

 ! Coefficients for the analytical approximation of Field Capacity,
 ! Wilting Point, based on the fraction of Clay

 REAL(KIND=jprb), PARAMETER :: EFC    = 0.35_jprb
 REAL(KIND=jprb), PARAMETER :: GFC    = 89.0467E-3_jprb
 REAL(KIND=jprb), PARAMETER :: EWILT  = 0.5_jprb
 REAL(KIND=jprb), PARAMETER :: GWILT  = 37.1342E-3_jprb

 REAL(KIND=jprb), PARAMETER :: RFRLIM = 0.01_jprb

 ! Input/Output arguments

 INTEGER(KIND=jpim), INTENT(IN) :: NLON, NLAT, NTYPE
 REAL(KIND=jprb), INTENT(IN)    :: SOIL (NLON, NLAT, NTYPE)
 REAL(KIND=jprb), INTENT(IN)    :: MOIST(NLON, NLAT, NTYPE)
 REAL(KIND=jprb), INTENT(IN)    :: FRAC (NLON, NLAT, NTYPE)
 REAL(KIND=jprb), INTENT(OUT)   :: SWI  (NLON, NLAT)

 ! Local variables

 INTEGER(KIND=jpim) :: JLON, JLAT, JTYPE, JSOIL
 REAL(KIND=jprb)    :: SUMFRAC, ZFC, ZWILT

 ! Loop over the useful soil types
 !   3. Bare soil
 !   4. Low vegetation
 !   5. Forest

 DO JLAT = 1, NLAT
    DO JLON = 1, NLON
       SWI(JLON, JLAT) = 0._jprb
       SUMFRAC         = 0._jprb
       DO JTYPE = 3, 5
          IF (FRAC(JLON, JLAT, JTYPE) >= RFRLIM) THEN
             JSOIL = MAX(1, MIN(11, NINT(SOIL(JLON, JLAT, JTYPE))))

             ZFC   = GFC   * CLAY(JSOIL) ** EFC
             ZWILT = GWILT * CLAY(JSOIL) ** EWILT

             SUMFRAC = SUMFRAC + FRAC(JLON, JLAT, JTYPE)

             IF (MOIST(JLON, JLAT, JTYPE) >= ZWILT) THEN
                SWI(JLON, JLAT) = SWI(JLON, JLAT) +         &
                   FRAC(JLON, JLAT, JTYPE) *                &
                      (MOIST(JLON, JLAT, JTYPE) - ZWILT) /  &
                      (ZFC                      - ZWILT)
             ELSE
                SWI(JLON, JLAT) = SWI(JLON, JLAT) +         &
                   FRAC(JLON, JLAT, JTYPE) *                &
                      (MOIST(JLON, JLAT, JTYPE) - ZWILT) / ZWILT
             ENDIF
                
          ENDIF
       ENDDO

       IF (SUMFRAC >= RFRLIM) THEN
          SWI(JLON, JLAT) = SWI(JLON, JLAT) / SUMFRAC
       ENDIF

       SWI(JLON, JLAT) = MIN(1._jprb, SWI(JLON, JLAT))

    ENDDO
 ENDDO

RETURN
END SUBROUTINE HLSWI
