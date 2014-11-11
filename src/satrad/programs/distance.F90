SUBROUTINE DISTANCE (P_PI, P_RAD, P_RA, P_LA1, P_LO1, P_LA2, P_LO2, PDIST)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

! ======================================================================
!
!****  *DISTANCE*  - DISTANCE BETWEEN TWO LATITUDE-LONGITUDE POINTS.
!
!     B. HANSEN           ECMWF       MARCH   1993
!
!**   PURPOSE.
!     --------
!       COMPUTE THE DISTANCE BETWEEN TWO LATITUDE-LONGITUDE POINTS
!       IN KILOMETERS.
!
!**   INTERFACE.
!     ----------
!       DISTANCE (P_PI, P_RAD, P_RA, P_LA1, P_LO1, P_LA2, P_LO2)
!
!       I/   *P_PI*       PI.
!       I/   *P_RAD*      PI / 180.
!       I/   *P_RA*       EARTH RADIUS [M].
!       I/   *P_LA1*      LATITUDE  OF LOCATION A.
!       I/   *P_LO1*      LONGITUDE OF LOCATION A.
!       I/   *P_LA2*      LATITUDE  OF LOCATION B.
!       I/   *P_LO2*      LONGITUDE OF LOCATION B.
!        /O  *DISTANCE*   DISTANCE IN KILOMETRES.
!
!     EXTERNALS.
!     ----------
!       NONE.
!
!     METHOD.
!     -------
!       NONE.
!
!     REFERENCES.
!     -----------
!       NONE
!
! ----------------------------------------------------------------------
! Arguments
REAL (KIND=JPRB), INTENT(IN)  :: P_PI, P_RAD, P_RA
REAL (KIND=JPRB), INTENT(IN)  :: P_LA1, P_LO1, P_LA2, P_LO2
REAL (KIND=JPRB), INTENT(OUT) :: PDIST

! Local variables
REAL (KIND=JPRB) :: Z_LA1, Z_LA2
REAL (KIND=JPRB) :: Z_X1, Z_Y1, Z_Z1
REAL (KIND=JPRB) :: Z_X2, Z_Y2, Z_Z2
REAL (KIND=JPRB) :: ZDA, Z_ALFA, ZDIST

! ----------------------------------------------------------------------

Z_LA1 = 90.0_JPRB - P_LA1
Z_LA2 = 90.0_JPRB - P_LA2

Z_X1 = P_RA*(SIN(Z_LA1 * P_RAD)) * (COS(P_LO1 * P_RAD))
Z_Y1 = P_RA*(SIN(Z_LA1 * P_RAD)) * (SIN(P_LO1 * P_RAD))
Z_Z1 = P_RA*(COS(Z_LA1 * P_RAD))

Z_X2 = P_RA*(SIN(Z_LA2 * P_RAD)) * (COS(P_LO2 * P_RAD))
Z_Y2 = P_RA*(SIN(Z_LA2 * P_RAD)) * (SIN(P_LO2 * P_RAD))
Z_Z2 = P_RA*(COS(Z_LA2 * P_RAD))

ZDA  = SQRT((Z_X2 - Z_X1)**2 + &
            (Z_Y2 - Z_Y1)**2 + &
            (Z_Z2 - Z_Z1)**2  )
Z_ALFA = 2.0_JPRB * (ASIN((ZDA/2.0_JPRB) / P_RA)) / P_RAD
ZDIST = 2.0_JPRB * P_PI * P_RA * Z_ALFA/360.0_JPRB
PDIST = 0.001_JPRB * ZDIST 

RETURN
END SUBROUTINE DISTANCE
