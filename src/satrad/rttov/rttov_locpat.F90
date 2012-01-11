!     Calculate the secant of the zenith angle at the lower boundary 
!     of each atmospheric layer.
      subroutine rttov_locpat(                                                       &
     &nprofiles,                                                               &
     &profiles,                                                                &
     &aux,                                                                     &
     &coef,                                                                    &
     &angles,                                                                  &
     &raytracing)

!     Description:
!     The calculation of the secant of the zenith angle at the lower
!     boundary of each atmospheric layer is performed by evaluating 
!     the height of the pressure levels.     
!
!     Method.
!     The calculation of the height of the pressure levels is based
!     on the hydrostatic equation. To account for the presence of
!     water vapour, virtual temperature are used. The variation of
!     gravity with latitude is introduced using the international
!     gravity formula. The bending of rays as they traverse the atmosphere
!     is fully accounted for applying the Snell's law. For the computation
!     of the refractive index of air, an updated version of Edlen's formula 
!     is used.              
!
!     K.P. Birch and M.J.Downs:'An Updated Edlen Equation for the
!     raefractive index of air'. Metrologia, 1993, 30, 155-162.
!
!     K.P. Birch and M.J.Downs:'Correction to the Updated Edlen Equation
!     for the refractive index of air'. Metrologia, 1994, 31, 315-316.
!
!     Owner:
!     EUMETSAT         
!
!     History:
!     Version      Date        Comment
!     1            14/02/2003  Oroginal code. RTIASI.4. Marco Matricardi. ECMWF.
!     2            30/07/2004  RTIASI.5. Marco Matricardi. ECMWF.
!                              Cloud variables removed
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".
!     Module used:


      Use rttov_const, Only :   &
!     Imported parameters:
     & deg2rad       ,   &
     & D1            ,   & !Coefficients used in the dispersion equation for the refractive index of air. 
     & D2            ,   & ! /                /                   /
     & D3            ,   & ! /                /                   /
     & D4            ,   & ! /                /                   /
     & D5            ,   & ! /                /                   /
     & DCO2          ,   & !Coeff used to compute correction factor to the dispersion equn to account for CO2.
     & ED1           ,   & !Coefficients used in the Edlen equation
     & ED2           ,   & ! /                /                   /
     & ED3           ,   & ! /                /                   /
     & ED4           ,   & ! /                /                   /
     & EW1           ,   & !Coefs used in the corrn factor to the Edlen equn to get refractive index of moist air.
     & EW2           ,   & ! /                /                   /
     & HTOP          ,   & !Pressure conversion factor from hPa to Pa
     & CTOM          ,   & !Wave-number conversion factor from 1/cm to 1/micron
     & WAVER         ,   & !Average wavelenght of the infrared spectrum
     & RGC           ,   &
     & MAIR          ,   & !Dry air molecular weight
     & MH2O          ,   & !Water molecular weight
     & FLATT         ,   & !Flattening of the Earth
     & EQRAD         ,   & !Equatorial radius of the earth          [km]
     & OMEGA         ,   & !Angular velocity of the Earth        [rad/s]
     & GRAVE         ,   & !Normal gravity at equator            [m/s^2]
     & T0
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK




      Use rttov_types, Only :   &
!     Imported Type Definitions:
     & rttov_coef           ,   &
     & profile_aux          ,   &
     & profile_Type         ,   &
     & geometry_Type        ,   &
     & raytracing_type


      Use parkind1   , Only :   &
!     Imported parameters:
     &jpim,jprb



USE PARKIND1  ,ONLY : JPRB
       IMPLICIT NONE

!       Scalar arguments with intent in:
      INTEGER (kind=jpim),INTENT(IN) :: NPROFILES 
!       Arrays arguments with intent in:
      TYPE(PROFILE_TYPE) , INTENT(IN)  :: PROFILES(NPROFILES) 
      TYPE(PROFILE_AUX)  , INTENT(IN)  :: AUX(NPROFILES)
      TYPE(GEOMETRY_TYPE), INTENT(IN)  :: ANGLES  (NPROFILES) 
      TYPE(RTTOV_COEF   ), INTENT(IN)  :: COEF                
      TYPE(RAYTRACING_TYPE),INTENT(INOUT):: RAYTRACING

!INTF
      
!     End of subroutine arguments

!       Local scalars:
      INTEGER(Kind=jpim) :: J,IR,I,K
      INTEGER(Kind=jpim) :: JPLEV
      REAL   (Kind=jprb) :: REARTH
      REAL   (Kind=jprb) :: GRAVL    ! Gravity at latitude LAT           [m/s^2]
      REAL   (Kind=jprb) :: GRAVH          
      REAL   (Kind=jprb) :: ETA,BETA ! Coefficients of the international gravity
                                     ! formula
      REAL   (Kind=jprb) :: DISP     ! The value of the refractive index given 
                                     ! by the dispersion equation.
      REAL   (Kind=jprb) :: RLH
      REAL   (Kind=jprb) :: LATR
      REAL   (Kind=jprb) :: DFLAT
      REAL   (Kind=jprb) :: FAC

!       Local arrays:
      REAL   (Kind=jprb) :: TEMPP    ((profiles(1)%NLEVELS)+1)
      REAL   (Kind=jprb) :: WATER    ((profiles(1)%NLEVELS)+1) 
      REAL   (Kind=jprb) :: PRES     ((profiles(1)%NLEVELS)  ) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
 


!-----End of header-------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_LOCPAT',0_jpim,ZHOOK_HANDLE)
      JPLEV=profiles(1)%nlevels
      DO J=1,NPROFILES

      RAYTRACING%PATHSUN(:,J)= 1.E+40_jprb

!-------1.  Caculate the earth's radius at latitude LAT assuming the-----------
!       Earth is an ellipsoid of revolution                                    |
!------------------------------------------------------------------------------

        DFLAT  = (1.0_jprb - FLATT)**2._jprb
        LATR   = DEG2RAD*ABS(PROFILES(J)%LATITUDE)
        REARTH = SQRT(EQRAD**2._jprb*DFLAT/(SIN(LATR)**2._jprb + DFLAT*COS(LATR)**2._jprb))


!-------2.  The valute of earth's gravity at surface at latitude LAT is--------
!       computed using the international gravity formula.                      |
!------------------------------------------------------------------------------

        FAC   = (omega**2._jprb*(EQRAD*1000._jprb))/(GRAVE)
        BETA  = 5._jprb*FAC/2._jprb-FLATT-17._jprb*FAC*FLATT/14._jprb
        ETA   = FLATT*(5._jprb*FAC-FLATT)/8._jprb
        GRAVL = GRAVE*(1._jprb+BETA*(SIN(DEG2RAD*PROFILES(J)%LATITUDE))**2._jprb         + &
       &        ETA*(SIN(2._jprb*DEG2RAD*PROFILES(J)%LATITUDE))**2._jprb)
  

!-------3.  The value of the gravity as a function of altitude H can be-------- 
!       expressed using the inverse-square law of gravitation:                 |
!                                                                              |
!       GRAVL(H)=GRAVL*(REARTH/(H+REARTH))**2=                                 |
!                GRAVL*(1-2*H/REARTH+3*H**2/REARTH**2+terms of higher order)   |
!                                                                              |
!       If we eliminate the second and higher order terms we can write:        |
!                                                                              |
!       GRAVL(H)=GRAVL-2*GRAVL*H/REARTH=GRAVL-GRAVH*H                          |
!------------------------------------------------------------------------------

        GRAVH = 2.0E-3_jprb*GRAVL/REARTH


!-------4.  Unpack input profile------------------------------------------------

        DO I=1,JPLEV
            PRES(I) =PROFILES(J) % P(profiles(1)%nlevels-I+1)
            WATER(I)=PROFILES(J) % Q(profiles(1)%nlevels-I+1)
            TEMPP(I)=PROFILES(J) % T(profiles(1)%nlevels-I+1)
        ENDDO


!-------5.  Calculate density for dry air (ideal gas)---------------------------

        DO IR=1,JPLEV
           RAYTRACING%DAIR(IR,J)=1.E+02_jprb*PRES(IR)*MAIR/(1000._jprb*RGC*TEMPP(IR))
        END DO


!-------6.  The density of dry air is adjusted to account for the presence ----
!       of water vapour by introducing a scaling factor (i.e. the              | 
!       temperature is replaced by the virtual temperature).The density        |  
!       for moist air is thus obtained. It is assumed that the partial         |    
!       pressure for water vapour can be written as PRES*WATER*1.E-6           |            
!------------------------------------------------------------------------------

        DO IR=1,JPLEV
          K         = JPLEV - IR + 1
          RAYTRACING%DMAIR(K,J)= RAYTRACING%DAIR(IR,J)                     * &
                                  (MAIR*(1.0E6_jprb - WATER(IR))+MH2O*WATER(IR))  / &
                                  (1.0E6_jprb*MAIR)
        ENDDO


!-------7.  Set up the height of the surface pressure level---------------------

        RAYTRACING%HGPL(JPLEV-AUX(J)%NEARESTLEV_SURF+1,J)                   = &
                                                         PROFILES(J)%ELEVATION               


!-------8  Compute height of pressure levels:levels above surface. ------------
!       The height of pressure levels H is obtained by integrating             | 
!       the hydrostatic equation dPRES=-GRAVL(H)*DMAIR*dH between              |  
!       two adjacent pressure levels                                           |
!                                                                              |
!           -P2         - H2                                                   |
!          |           |                                                       |
!          | dP/DMAIR= | GRAVL(H)*dH                                           |
!          |           |                                                       |
!         -  P1       -   H1                                                   |
!                                                                              |
!       The integration id DMAIR is carried out assuming this                  |      
!       quantity varies linearly with pressure. The integral is                |     
!       then computed applying the trapezoidal formula.                        |
!------------------------------------------------------------------------------

        DO IR = JPLEV-AUX(J)%NEARESTLEV_SURF+2,JPLEV
          RAYTRACING%INT(IR,J)     =- 0.5_jprb*(PRES(IR)-PRES(IR-1))             * &
                                     (1._jprb/RAYTRACING%DMAIR(JPLEV-IR+1,J)      + &
                                     1._jprb/RAYTRACING%DMAIR(JPLEV-IR+2,J))
          RAYTRACING%INT(IR,J)     =RAYTRACING%INT(IR,J)*1.0E2_jprb          
          RLH     =GRAVL/GRAVH
          RAYTRACING%HL(IR,J)=1.0E3_jprb*RAYTRACING%HGPL(IR-1,J)
          RAYTRACING%HGPL(IR,J)=(RLH -  SQRT(RLH**2._jprb - RAYTRACING%HL(IR,J)  * &
                                 (2.0_jprb*RLH - RAYTRACING%HL(IR,J))            - &
                                 2.0_jprb*RAYTRACING%INT(IR,J)/GRAVH))*1.0E-3_jprb  

        ENDDO


!-------8.1  Compute height of pressure levels:levels below surface-------------

        DO IR = JPLEV-AUX(J)%NEARESTLEV_SURF,1,-1
          RAYTRACING%INT(IR,J)     =0.5_jprb*(PRES(IR+1)-PRES(IR-1+1))           * &
                                     (1._jprb/RAYTRACING%DMAIR(JPLEV-IR,J)        + &
                                     1._jprb/RAYTRACING%DMAIR(JPLEV-IR+1,J))
          RAYTRACING%INT(IR,J)     =RAYTRACING%INT(IR,J)*1.0E2_jprb           
          RLH     =GRAVL/GRAVH
          RAYTRACING%HL(IR,J)      =1.0E3_jprb*RAYTRACING%HGPL(IR+1,J)
          RAYTRACING%HGPL(IR,J)=(RLH -  SQRT(RLH**2._jprb - RAYTRACING%HL(IR,J)  * &
                                 (2.0_jprb*RLH - RAYTRACING%HL(IR,J))            - &
                                 2.0_jprb*RAYTRACING%INT(IR,J)/GRAVH))*1.0E-3_jprb  

        ENDDO


!-------9.  Compute refractive index of air using a updated  version of Edlen -
!       equation.                                                              |
!------------------------------------------------------------------------------

        DO IR =1, JPLEV
          RAYTRACING%PPW(IR,J)   = PRES(IR)*WATER(IR)*1.0E-6_jprb     
!                       *(1._jprb/(1._jprb+WATER(IR)*1.0E-6_jprb*0.378_jprb))
  
!-------9.1  Compute the refractivity index as a function of wave-number ------- 
!       using the dispersion equation  

          DISP=1.0E-8_jprb*(D1+D2*(D3-(waver*CTOM)**2._jprb)**(-1._jprb)+D4*                    &
                      (D5-(waver*CTOM)**2._jprb)**(-1._jprb))

!-------9.2  A correction factor is applied to the dispersion equation to-------
!       account for the presence of carbon dioxide in the air
          IF ( PROFILES(J) % CO2_DATA )THEN
            RAYTRACING%DISPCO2(IR,J)=DISP*(1+DCO2*(PROFILES(J)%CO2(IR)*1E-6-0.0003))
          ELSE
            RAYTRACING%DISPCO2(IR,J)=DISP*(1._jprb+DCO2*(376._jprb*1E-6_jprb-0.0003_jprb))
          ENDIF

!-------9.3  Compute the refractivity index for dry air at temperature TEMPP  --
!       and pressure (PRES-PPW).

          RAYTRACING%R(IR,J) =RAYTRACING%DISPCO2(IR,J)*(PRES(IR)           - &
                               RAYTRACING%PPW(IR,J))*HTOP/ED1               * &
                               (1._jprb+1.0E-8_jprb*(ED2-ED3*(TEMPP(IR)-T0))            * &
                               (PRES(IR) - RAYTRACING%PPW(IR,J))*HTOP)      / &
                               (1._jprb+ED4*(TEMPP(IR)-T0))

!-------9.4  Compute the refractivity index for air containig a partial --------
!       pressure PPW of water vapour. 

          RAYTRACING%R(IR,J)  = RAYTRACING%R(IR,J) -RAYTRACING%PPW(IR,J)  * &
                                 HTOP*(EW1-EW2*(waver*CTOM)**2._jprb)*1.0E-10_jprb    
          RAYTRACING%R(IR,J)  = RAYTRACING%R(IR,J) +1._jprb
          

        ENDDO

!------------------------------------------------------------------------------


!-------10.  Compute secant of the zenith angle at the lower boundary of each -
!       layer for the satellite-to-surface line of view.                       |
!                                                                              |
!       The atmospheric layers are considered as concentric rings. If we trace |
!       a ray across these rings at any angle other than nadir, the local      | 
!       angle relative to the outward radial direction at the point of         | 
!       intersection will be different at each ring because due to the         | 
!       curvature of the Earth and to atmospheric refraction. The secant of    | 
!       the local zenith angle PATHSAT is thus computed taking into account    | 
!       the geometry of the situation and the bending of rays as they traverse | 
!       the atmosphere (by application of Snell's law).                        |
!------------------------------------------------------------------------------

        IF(PROFILES(J)%ADDREFRAC)THEN
          DO IR=1,JPLEV 
            RAYTRACING%RATOESAT(IR,J) = (REARTH+COEF%FC_SAT_HEIGHT)         / &
                            (REARTH+(RAYTRACING%HGPL(JPLEV+1-IR,J)))        * &       
                            (RAYTRACING%R(JPLEV,J)/RAYTRACING%R(JPLEV+1-IR,J))
            RAYTRACING%ZASAT(IR,J)    = SIN(ANGLES(J)%VIEWANG*DEG2RAD)      * &
                                         RAYTRACING%RATOESAT(IR,J)
            RAYTRACING%PATHSAT(IR,J)  = 1._jprb/SQRT(1._jprb-RAYTRACING%ZASAT(IR,J)  * &
                                         RAYTRACING%ZASAT(IR,J))
          ENDDO
        ELSE IF(.NOT.PROFILES(J)%ADDREFRAC)THEN
          DO IR=1,JPLEV
            RAYTRACING%RATOESAT(IR,J) = (REARTH+COEF%FC_SAT_HEIGHT)         / &
                             (REARTH+(RAYTRACING%HGPL(JPLEV+1-IR,J)))
            RAYTRACING%ZASAT(IR,J)    = SIN(ANGLES(J)%VIEWANG*DEG2RAD)      * &
                                         RAYTRACING%RATOESAT(IR,J)
            RAYTRACING%PATHSAT(IR,J)  = 1._jprb/SQRT(1._jprb-RAYTRACING%ZASAT(IR,J)  * &
                                         RAYTRACING%ZASAT(IR,J))
!            print*,acos(1/RAYTRACING%PATHSAT(IR,J))/deg2rad,IR
          ENDDO
        ENDIF


!-------10.1  Compute secant of the zenith angle at the lower boundary of each-
!       layer for the sun-to-surface line of view.                             |
!------------------------------------------------------------------------------

        IF(PROFILES(J)%ADDSOLAR)THEN
          IF(PROFILES(J)%ADDREFRAC)THEN
            DO IR=1,JPLEV
              IF(IR.NE.JPLEV)THEN
                RAYTRACING%RATOESUN(IR,J)     = (REARTH/(REARTH             + &
                                      RAYTRACING%HGPL(JPLEV+1-IR,J)))       * & 
                                (RAYTRACING%R(1,J)/RAYTRACING%R(JPLEV+1-IR,J))
                RAYTRACING%ZASUN(IR,J)        =                               &
                                     SIN(PROFILES(J)%SUNZENANGLE*DEG2RAD)    * &
                                     RAYTRACING%RATOESUN(IR,J)
                RAYTRACING%PATHSUN(IR,J)      =                               &
                   1._jprb/SQRT(1.-RAYTRACING%ZASUN(IR,J)*RAYTRACING%ZASUN(IR,J))
              ELSE
                RAYTRACING%RATOESUN(IR,J)     = REARTH                      / &
                                         (REARTH+RAYTRACING%HGPL(JPLEV+1-IR,J))
                RAYTRACING%ZASUN(IR,J)        =                               &
                                     SIN(PROFILES(J)%SUNZENANGLE*DEG2RAD)    * &
                                     RAYTRACING%RATOESUN(IR,J)
                RAYTRACING%PATHSUN(IR,J)      =                               &
                   1._jprb/SQRT(1.-RAYTRACING%ZASUN(IR,J)*RAYTRACING%ZASUN(IR,J))
              ENDIF
            ENDDO
          ELSE IF(.NOT.PROFILES(J)%ADDREFRAC)THEN
            DO IR=1,JPLEV
                RAYTRACING%RATOESUN(IR,J)     = (REARTH                     / &
                                        (REARTH+RAYTRACING%HGPL(JPLEV+1-IR,J)))               
                RAYTRACING%ZASUN(IR,J)        =                               &
                                     SIN(PROFILES(J)%SUNZENANGLE*DEG2RAD)    * & 
                                     RAYTRACING%RATOESUN(IR,J)
                RAYTRACING%PATHSUN(IR,J)      =                               &
                   1._jprb/SQRT(1._jprb-RAYTRACING%ZASUN(IR,J)*RAYTRACING%ZASUN(IR,J))
!            print*,acos(1/RAYTRACING%PATHSUN(IR,J))/deg2rad,IR
            ENDDO
          ENDIF
        ENDIF

!-------------------------------------------------------------------------------

        RAYTRACING%HGPL(JPLEV+1,J)=RAYTRACING%HGPL(JPLEV,J)

        DO IR=1,JPLEV
          RAYTRACING%LTICK(IR,J) = RAYTRACING%HGPL(IR+1,J)-RAYTRACING%HGPL(IR,J)
        ENDDO

        do ir=1,101
!        print*,IR,RAYTRACING%HGPL(101-IR+1,J)
        enddo


      ENDDO


IF (LHOOK) CALL DR_HOOK('RTTOV_LOCPAT',1_jpim,ZHOOK_HANDLE)
      END SUBROUTINE RTTOV_LOCPAT 
