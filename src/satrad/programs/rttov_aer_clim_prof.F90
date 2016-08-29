SUBROUTINE rttov_aer_clim_prof( &
        P,                      &
        T,                      &
        Q,                      &
        LEVSURF,                &
        LATITUDE,               &
        ELEVATION,              &
        SCALEFACTOR,            &
        AERPROF)

! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2010, EUMETSAT, All Rights Reserved.
!
!    Description:
!    Subroutine to return array containing 10 sets of
!    climatological aerosol profiles given input profile
!    and surface parameters.
!
!    History:
!    Version      Date        Comment
!    1           04/10/2007   Marco Matricardi. ECMWF.
!    2           22/02/2013   Updated for RTTOV v11 (JAH)
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".

  USE parkind1, ONLY : jprb, jpim
  USE rttov_const, ONLY: naer_max
!INTF_OFF
  USE rttov_const, ONLY: &
    flatt, &
    omega, &
    eqrad, &
    grave, &
    rgc,   &
    mair,  &
    mh2o,  &
    deg2rad
!INTF_ON
  IMPLICIT NONE

  REAL(jprb),    INTENT(IN)  :: P(:)                           ! Input pressure profile (hPa)
  REAL(jprb),    INTENT(IN)  :: T(SIZE(p))                     ! Input temperature profile (K)
  REAL(jprb),    INTENT(IN)  :: Q(SIZE(p))                     ! Input water vapour profile (ppmv)
  INTEGER(jpim), INTENT(IN)  :: LEVSURF                        ! Surface level
  REAL(jprb),    INTENT(IN)  :: LATITUDE                       ! Latitude for profiles
  REAL(jprb),    INTENT(IN)  :: ELEVATION                      ! Surface elevation (km)
  REAL(jprb),    INTENT(IN)  :: SCALEFACTOR                    ! Factor by which to scale profiles
  REAL(jprb),    INTENT(OUT) :: AERPROF(SIZE(p)-1,10,naer_max) ! Output aerosol profiles (nlayer, nclim, naertype)
!INTF_END

! Note: input/output profiles conform to RTTOV standard (descending levels).
! Internal profiles are in the reverse direction (similar to rttov_locpat).

  INTEGER(jpim) :: NLEV
  INTEGER(jpim) :: RLEVSURF             ! Surface level on reversed levels
  INTEGER(jpim) :: I, II, J, IR, ILAY, RILAY
  REAL(jprb)    :: RLH
  REAL(jprb)    :: HFACSL1
  REAL(jprb)    :: HFACSL2
  REAL(jprb)    :: HFACFT1
  REAL(jprb)    :: HFACFT2
  REAL(jprb)    :: DFLAT
  REAL(jprb)    :: FAC
  REAL(jprb)    :: ETA
  REAL(jprb)    :: BETA
  REAL(jprb)    :: GRAVL
  REAL(jprb)    :: GRAVH
  REAL(jprb)    :: LATR
  REAL(jprb)    :: NDENSST
  REAL(jprb)    :: REARTH
  REAL(jprb), ALLOCATABLE :: TEMPP(:)
  REAL(jprb), ALLOCATABLE :: PRES(:)
  REAL(jprb), ALLOCATABLE :: WATER(:)
  REAL(jprb), ALLOCATABLE :: DAIR(:)
  REAL(jprb), ALLOCATABLE :: DMAIR(:)
  REAL(jprb), ALLOCATABLE :: HGPL(:)
  REAL(jprb), ALLOCATABLE :: INT(:)
  REAL(jprb), ALLOCATABLE :: HL(:)
  REAL(jprb), ALLOCATABLE :: LTICK(:)
  REAL(jprb), ALLOCATABLE :: HFAC(:)
  REAL(jprb)    :: CHEIG   (10,3)
  REAL(jprb)    :: ZFAC    (10,4)
  REAL(jprb)    :: NDENS   (5,10)
  REAL(jprb)    :: NDENSFT (3)
  INTEGER(jpim) :: AFAC    (3)
  INTEGER(jpim) :: CCOMP   (5,10)
  INTEGER(jpim) :: CNUM    (10)

!-----End of header-------------------------------------------------------------

  DATA CHEIG/02_jprb,02_jprb,02_jprb,02_jprb,06_jprb,02_jprb,02_jprb,02_jprb,02_jprb,10_jprb,  &
             12_jprb,12_jprb,12_jprb,12_jprb,12_jprb,12_jprb,12_jprb,12_jprb,12_jprb,12_jprb,  &
             35_jprb,35_jprb,35_jprb,35_jprb,35_jprb,35_jprb,35_jprb,35_jprb,35_jprb,35_jprb/

  DATA ZFAC /8_jprb ,8_jprb ,8_jprb ,8_jprb ,2_jprb ,1_jprb ,1_jprb ,1_jprb ,99_jprb,8_jprb,   &
             8_jprb ,8_jprb ,8_jprb ,8_jprb ,8_jprb ,8_jprb ,8_jprb ,8_jprb ,8_jprb ,8_jprb,   &
             99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,  &
             99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb,99_jprb/

  DATA CCOMP/2,1,0,0,0,                                                    &
             2,1,3,0,0,                                                    &
             2,1,3,0,0,                                                    &
             2,1,3,0,0,                                                    &
             2,6,7,8,0,                                                    &
             2,4,5,0,0,                                                    &
             2,4,5,3,0,                                                    &
             2,4,5,0,0,                                                    &
             2,1,4,3,0,                                                    &
             10,4,9,0,0/

  DATA NDENS/2600_jprb , 0.15_jprb   , 0._jprb     , 0._jprb   , 0._jprb,            &
             7000_jprb , 0.4_jprb    , 8300_jprb   , 0._jprb   , 0._jprb,            &
             15700_jprb, 0.6_jprb    , 34300_jprb  , 0._jprb   , 0._jprb,            &
             28000_jprb, 1.5_jprb    , 130000_jprb , 0._jprb   , 0._jprb,            &
             2000_jprb , 269.5_jprb  , 30.5_jprb   , 0.142_jprb, 0._jprb,            &
             1500_jprb , 20_jprb     , 3.2e-3_jprb , 0._jprb   , 0._jprb,            &
             3800_jprb , 20_jprb     , 3.2e-3_jprb , 5180_jprb , 0._jprb,            &
             590_jprb  , 10_jprb     , 1.3e-3_jprb , 0._jprb   , 0._jprb,            &
             1300_jprb , 0.01_jprb   , 1.9_jprb    , 5300_jprb , 0._jprb,            &
             42.9_jprb , 0.47e-1_jprb, 0.53e-2_jprb, 0._jprb   , 0._jprb/

  DATA NDENSFT/438_jprb,0.1241_jprb,292_jprb/

  DATA NDENSST/3_jprb/

  DATA CNUM /2,3,3,3,4,3,4,3,4,3/


  NLEV = SIZE(P)
  ALLOCATE(TEMPP(NLEV), PRES(NLEV), WATER(NLEV), DAIR(NLEV), DMAIR(NLEV), &
           HGPL(NLEV), INT(NLEV), HL(NLEV), LTICK(NLEV), HFAC(NLEV))
  RLEVSURF = NLEV - LEVSURF + 1

  AERPROF(:,:,:)=0.


!---------Compute tickness of the layer----------------------------------------

!-------1.  Caculate the earth's radius at given latitude assuming the---------
!       Earth is an ellipsoid of revolution                                    |
!------------------------------------------------------------------------------

  DFLAT  = (1.0 - FLATT)**2
  LATR   = DEG2RAD*ABS(LATITUDE)
  REARTH = SQRT(EQRAD**2*DFLAT/(SIN(LATR)**2 + DFLAT*COS(LATR)**2))

!-------2.  The valute of earth's gravity at surface at given latitude is------
!       computed using the international gravity formula.                      |
!------------------------------------------------------------------------------

  FAC   = (OMEGA**2*(EQRAD*1000))/(GRAVE)
  BETA  = 5*FAC/2-FLATT-17*FAC*FLATT/14
  ETA   = FLATT*(5*FAC-FLATT)/8
  GRAVL = GRAVE*(1+BETA*(SIN(DEG2RAD*LATITUDE))**2+ETA*(SIN(2*DEG2RAD*LATITUDE))**2)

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

  GRAVH = 2.0E-3*GRAVL/REARTH

!-------4.  Unpack input profile------------------------------------------------

  DO I=1,NLEV
      PRES(I)  = P(NLEV-I+1)
      WATER(I) = Q(NLEV-I+1)
      TEMPP(I) = T(NLEV-I+1)
  ENDDO

!-------5.  Calculate density for dry air (ideal gas)---------------------------

  DO IR=1,NLEV
     DAIR(IR)=1.E+02*PRES(IR)*MAIR/(1000*RGC*TEMPP(IR))
  END DO


!-------6.  The density of dry air is adjusted to account for the presence ----
!       of water vapour by introducing a scaling factor (i.e. the              |
!       temperature is replaced by the virtual temperature).The density        |
!       for moist air is thus obtained. It is assumed that the partial         |
!       pressure for water vapour can be written as PRES*WATER*1.E-6           |
!------------------------------------------------------------------------------

  DO IR=1,NLEV
    DMAIR(IR)= DAIR(IR)*(MAIR*(1.0E6 - WATER(IR))+MH2O*WATER(IR))/(1.0E6*MAIR)
  ENDDO


!-------7.  Set up the height of the surface pressure level---------------------

  HGPL(RLEVSURF) = ELEVATION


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

  DO IR = RLEVSURF+1,NLEV
    INT(IR)     =- 0.5*(PRES(IR)-PRES(IR-1))*                          &
                   (1/DMAIR(IR)+1/DMAIR(IR-1))
    INT(IR)     =INT(IR)*1.0E2            ! Integral in units [m2.s-1]
    RLH     =GRAVL/GRAVH
    HL(IR)=1.0E3*HGPL(IR-1)
    HGPL(IR)=(RLH -  SQRT(RLH**2 - HL(IR)*(2.0*RLH - HL(IR))     - &
               2.0*INT(IR)/GRAVH))*1.0E-3
  ENDDO


!-------8.1  Compute height of pressure levels:levels below surface-------------

  DO IR =RLEVSURF-1,1,-1
    INT(IR)     =0.5*(PRES(IR+1)-PRES(IR-1+1))*                        &
                 (1/DMAIR(IR+1)+1/DMAIR(IR))
    INT(IR)     =INT(IR)*1.0E2            ! Integral in units [m2.s-1]
    RLH     =GRAVL/GRAVH
    HL(IR)      =1.0E3*HGPL(IR+1)
    HGPL(IR)=(RLH -  SQRT(RLH**2 - HL(IR)*(2.0*RLH - HL(IR))     - &
               2.0*INT(IR)/GRAVH))*1.0E-3
  ENDDO



!---------Compute tickness of the layer-----------------------------------------

  DO ILAY=1,NLEV-1
    LTICK(ILAY)=HGPL(ILAY+1)-HGPL(ILAY)
  ENDDO

!-------------------------------------------------------------------------------

!---------Compute aerosol number density in each layer for a given -------------
!         climatological composition:
!
!         J=1  -->Continental clean
!         J=2  -->Continental average
!         J=3  -->Continental polluted
!         J=4  -->Urban
!         J=5  -->Desert
!         J=6  -->Maritime clean
!         J=7  -->Maritime polluted
!         J=8  -->Maritime tropical
!         J=9  -->Arctic
!         J=10 -->Antarctic

  DO J=1,10

!-----------Nearest layer-------------------------------------------------------

    DO I=1,3
      DO ILAY=1,NLEV
        IF(HGPL(ILAY)>CHEIG(J,I))THEN
          AFAC(I)=ILAY
          EXIT
        ENDIF
      ENDDO
    ENDDO

!-----------Compute the average number density in each layer:planetary layer----

    DO ILAY=1,AFAC(1)-2
      RILAY = NLEV - ILAY
      IF(ZFAC(J,1   ) /= 99)THEN
        HFAC(ILAY)=ZFAC(J,1)                                         * &
                   (EXP(-HGPL(ILAY)/ZFAC(J,1))                       - &
                   EXP(-HGPL(ILAY+1)/ZFAC(J,1)))
      ELSE IF(ZFAC(J,1   ) == 99)THEN
        HFAC(ILAY)=LTICK(ILAY)
      ENDIF
        DO I=1,CNUM(J)
          II   =CCOMP(I,J)
          AERPROF(RILAY,J,II)=SCALEFACTOR*NDENS(I,J)*HFAC(ILAY)
        ENDDO
    ENDDO

    RILAY = NLEV - ILAY

    IF(ZFAC(J,1   ) /= 99)THEN
      HFACSL1     =ZFAC(J,1)                                         * &
                  (EXP(-HGPL(ILAY)/ZFAC(J,1))                        - &
                  EXP(-CHEIG(J,1)/ZFAC(J,1)))
    ELSE IF(ZFAC(J,1   ) == 99)THEN
      HFACSL1     =CHEIG(J,1)-HGPL(ILAY)
    ENDIF
    DO I=1,CNUM(J)
      II   =CCOMP(I,J)
      AERPROF(RILAY,J,II)=SCALEFACTOR*NDENS(I,J)*HFACSL1
    ENDDO

    IF(ZFAC(J,2   ) /= 99)THEN
      HFACSL2=ZFAC(J,2)                                              * &
              (EXP(-CHEIG(J,1)/ZFAC(J,2))                            - &
              EXP(-HGPL(ILAY+1)/ZFAC(J,2)))
    ELSE IF(ZFAC(J,2   ) == 99)THEN
      HFACSL2     =(HGPL(ILAY+1)-CHEIG(J,1))
    ENDIF
    DO I=1,CNUM(3)
      II   =CCOMP(I,3)
      AERPROF(RILAY,J,II)=SCALEFACTOR*NDENSFT(I)*HFACSL2
    ENDDO

!-----------Compute the average number density in each layer:free troposphere---

    DO ILAY=AFAC(1),AFAC(2)-2
      RILAY = NLEV - ILAY
      IF(ZFAC(J,2   ) /= 99)THEN
        HFAC(ILAY)=ZFAC(J,2)                                         * &
                   (EXP(-HGPL(ILAY)/ZFAC(J,2))                       - &
                   EXP(-HGPL(ILAY+1)/ZFAC(J,2   )))
      ELSE IF(ZFAC(J,2   ) == 99)THEN
        HFAC(ILAY)=LTICK(ILAY)
      ENDIF
      DO I=1,CNUM(3)
        II   =CCOMP(I,3)
        AERPROF(RILAY,J,II)=SCALEFACTOR*NDENSFT(I)*HFAC(ILAY)
      ENDDO
    ENDDO

    RILAY = NLEV - ILAY

    IF(ZFAC(J,2   ) /= 99)THEN
      HFACFT1     =ZFAC(J,2)                                         * &
                   (EXP(-HGPL(ILAY)/ZFAC(J,2))                       - &
                   EXP(-CHEIG(J,2)/ZFAC(J,2)))
    ELSE IF(ZFAC(J,2   ) == 99)THEN
      HFACFT1     =CHEIG(J,2)-HGPL(ILAY)
    ENDIF
    DO I=1,CNUM(3)
      II   =CCOMP(I,3)
      AERPROF(RILAY,J,II)=SCALEFACTOR*NDENSFT(I)*HFACFT1
    ENDDO

    IF(ZFAC(J,3   ) /= 99)THEN
      HFACFT2  =ZFAC(J,3)                                            * &
                (EXP(-CHEIG(J,2)/ZFAC(J,3))                          - &
                EXP(-HGPL(ILAY+1)/ZFAC(J,3)))
    ELSE IF(ZFAC(J,3   ) == 99)THEN
      HFACFT2     =(HGPL(ILAY+1)-CHEIG(J,2))
    ENDIF
    AERPROF(RILAY,J,10)=SCALEFACTOR*NDENSST*HFACFT2

!-----------Compute the average number density in each layer:stratosphere-------

    DO ILAY=AFAC(2),AFAC(3)-1
      RILAY = NLEV - ILAY
      IF(ZFAC(J,3   ) /= 99)THEN
        HFAC(ILAY)=ZFAC(J,3)                                         * &
                   (EXP(-HGPL(ILAY)/ZFAC(J,3))                       - &
                   EXP(-HGPL(ILAY+1)/ZFAC(J,3   )))
      ELSE IF(ZFAC(J,3   ) == 99)THEN
        HFAC(ILAY)=LTICK(ILAY)
      ENDIF
      AERPROF(RILAY,J,10)=SCALEFACTOR*NDENSST*HFAC(ILAY) !HFACFT2
    ENDDO

    DO ILAY=1,NLEV-1
      RILAY = NLEV - ILAY
      AERPROF(RILAY,J,:) = AERPROF(RILAY,J,:)/LTICK(ILAY)
    ENDDO

  ENDDO ! J

  DEALLOCATE(TEMPP, PRES, WATER, DAIR, DMAIR, HGPL, INT, HL, LTICK, HFAC)

END SUBROUTINE rttov_aer_clim_prof

