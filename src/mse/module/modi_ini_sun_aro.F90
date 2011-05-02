!     ######spl
      MODULE MODI_INI_SUN
!     ####################
!
INTERFACE
!
      SUBROUTINE INI_SUN (PGEMU, PGELAM, KYEAR, KMONTH, KDAY, PTIME, &
                           PSOVR, PSINDEL, PCOSDEL, &
                           PZENITH, PCOSZEN, PSINZEN, PAZIMSOL)
!
REAL, DIMENSION(:),           INTENT(IN)   :: PGEMU      ! sin of latitude
REAL, DIMENSION(:),           INTENT(IN)   :: PGELAM     ! longitude (radians)
INTEGER,                        INTENT(IN)   :: KYEAR      ! year
INTEGER,                        INTENT(IN)   :: KMONTH     ! month 
INTEGER,                        INTENT(IN)   :: KDAY       ! day
REAL,                           INTENT(IN)   :: PTIME      ! time
!
REAL,                           INTENT(IN)   :: PSOVR      ! true solar time
REAL,                           INTENT(IN)   :: PSINDEL    ! sine of the solar declination angle
REAL,                           INTENT(IN)   :: PCOSDEL    ! cosine of the solar declination angle
!
REAL, DIMENSION(:),           INTENT(OUT)  :: PZENITH    ! Solar zenithal angle
REAL, DIMENSION(:), OPTIONAL, INTENT(OUT)  :: PCOSZEN    ! Cosine of the solar zenithal angle
REAL, DIMENSION(:), OPTIONAL, INTENT(OUT)  :: PSINZEN    ! Sinus  of the solar zenithal angle
REAL, DIMENSION(:), OPTIONAL, INTENT(OUT)  :: PAZIMSOL   ! Solar azimuthal angle
!
END SUBROUTINE INI_SUN
!
END INTERFACE
!
END MODULE MODI_INI_SUN
