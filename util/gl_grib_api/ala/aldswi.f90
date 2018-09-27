SUBROUTINE ALDSWI(SWI, CLAY, MOIST, NLON, NLAT)

 ! Compute Soil Moisture from Soil Wetness Index
 ! for ALADIN - see routine cprep1.f90 in arp/control.

 USE glkind, ONLY: jpim,jprb

 ! Coefficients for the analytical approximation of Field Capacity,
 ! Wilting Point, based on the fraction of Clay

 REAL(KIND=jprb), PARAMETER :: EFC    = 0.3496_jprb
 REAL(KIND=jprb), PARAMETER :: GFC    = 89.0467E-3_jprb
 REAL(KIND=jprb), PARAMETER :: EWILT  = 0.5_jprb
 REAL(KIND=jprb), PARAMETER :: GWILT  = 37.1342E-3_jprb

 ! Arguments.

 INTEGER(KIND=jpim), INTENT(IN)  :: NLON, NLAT
 REAL(KIND=jprb),    INTENT(IN)  :: SWI(NLON, NLAT)
 REAL(KIND=jprb),    INTEnT(IN)  :: CLAY(NLON, NLAT)
 REAL(KIND=jprb),    INTENT(OUT) :: MOIST(NLON, NLAT)

 ! Local variables.

 INTEGER(KIND=jpim) :: JLON, JLAT
 REAL(KIND=jprb)    :: ZFC, ZWILT

 DO JLAT = 1, NLAT
    DO JLON = 1, NLON

 !     Calculate Field Capacity ZFC and Wilting Point ZWILT
 !     from fraction of CLAY(JLON, JLAT)

       ZFC   = GFC   * CLAY(JLON, JLAT) ** EFC
       ZWILT = GWILT * CLAY(JLON, JLAT) ** EWILT

       IF (SWI(JLON, JLAT) >= 0.0_jprb) THEN
          MOIST(JLON, JLAT) = SWI(JLON, JLAT) * (ZFC - ZWILT) + ZWILT
       ELSE
          MOIST(JLON, JLAT) = ZWILT * (1.0_jprb + SWI(JLON, JLAT))
       ENDIF

    ENDDO
 ENDDO

RETURN
END SUBROUTINE ALDSWI
