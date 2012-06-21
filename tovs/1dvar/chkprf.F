      SUBROUTINE CHKPRF(PROF,PPSSAT,SATLIM,IFAIL)

! ROUTINE.
! --------
!     CHKPRF  

! PURPOSE.
! --------
!     ROUTINE TO CHECK ALL PROFILE VARIABLES WITHIN PHYSICALLY REASONABLE
!     LIMITS BEFORE ANY FURTHER ITERATION BY 1-D VAR. The TEMPERATURE 
!     PROFILE IS CHECKED FIRST TO BE PHYSICALLY REASONABLE (IE IN RANGE
!     150-350K) AND THEN MORE CAREFULLY CHECKED TO SEE IF IT IS IN THE
!     RANGE FOR WHICH THE RTTOV COEFFS ARE VALID. THE SURFACE TEMPERATURES
!     AND PRESSURES ARE ALSO CHECKED. THE HUMIDITY PROFILE IS CHECKED
!     AND IF LESS THAN AN UNREALISTIC VALUE IS ADJUSTED TO GIVE REASONABLE
!     MINIMUM VALUES AT EACH LEVEL. FOR LARGE VALUES THE SPECIFIC HUMIDITY
!     IS RESET TO SOME SUPER-SATURATION LIMIT SPECIFIED BY SATLIM.

! INTERFACE.
! ----------
!     CALL CHKPRF(PROF,PPSSAT,SATLIM,IFAIL)         

! INPUT.
! ------
!   PROF    - model background profile
!   PPSSAT  - model background surface pressure (Pa)
!   SATLIM  - Supersaturation limit (1=100%; 2=200%)

! OUTPUT.
! -------
!   PROF    - model background profile (adjusted)
!   IFAIL = 0 Good profile; 
!         = 887 Temp Profile outside RTTOV limits
!         = 888 Temp profile outside physically meaningful limits 

! EXTERNALS.
! ----------
!     ECSVP

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 by Brett Harris (Jun 97)

#include "param_1dvar.h"

!  Dummy Variables

      REAL,    INTENT(INOUT) :: PROF(JPTLNPF)
      REAL,    INTENT(IN)    :: PPSSAT, SATLIM
      INTEGER, INTENT(OUT)   :: IFAIL

!  External Functions

      REAL, EXTERNAL :: ECSVP

!  Common Blocks

#include "cplevs.h"

!  Local Variables

      REAL :: PROF0(JPTLNPF)

!     RTTOV profile limits

      REAL :: TMAX(JPRTLEV) = (/
     * 305.,301.,317.,323.,322.,322.,314.,302.,296.,292.,274.,268.,
     * 263.,261.,260.,258.,258.,257.,257.,256.,255.,254.,253.,255.,
     * 259.,264.,272.,279.,283.,288.,290.,296.,299.,304.,306.,312.,
     * 317.,320.,322.,350./)

      REAL :: TMIN(JPRTLEV) = (/
     * 180.,190.,193.,178.,179.,179.,178.,178.,178.,176.,172.,172.,
     * 168.,168.,168.,170.,172.,173.,171.,168.,173.,175.,175.,182.,
     * 185.,187.,193.,195.,198.,202.,204.,209.,212.,215.,217.,220.,
     * 221.,217.,216.,150./)

      REAL :: QMIN(JPHUMLV) = (/
     * -6.0,-6.0,-6.0,-6.0,-6.0,-6.0,-4.3,-4.1,-4.0,-3.9,-2.8,
     * -2.5,-2.5,-2.5,-2.5/)

      REAL :: HTOL = 0.0

      REAL    :: PSURF, A
      INTEGER :: I

! Start of routine
! ----------------

      PROF0 = PROF                    ! Save incoming profile

!  Check surface pressure within limits

      PSURF = PPSSAT/100.0
      IF ((PSURF > 1100.0) .OR. (PSURF < 400.0)) THEN
        IFAIL = 888
        RETURN
      ENDIF

!  Check temperature profile within hard limits, else fail

      DO I=1, JPRTLEV
        IF ((PROF(I) > 400.0) .OR. (PROF(I) < 150.0)) THEN
          IFAIL = 888
          RETURN
        ENDIF
      ENDDO
         
!  Check temperature profile within soft limits for rttov

      DO I=1, JPRTLEV
        IF ((PLEVS(I) < PSURF) .AND.
     *      ((PROF(I) > TMAX(I)) .OR. (PROF(I) < TMIN(I)))) THEN
          IFAIL = 887
        ENDIF
      ENDDO

!  Check surface temps within hard limits, else fail

      IF ((PROF(IOFS+1) > 400.0) .OR. (PROF(IOFS+1) < 150.0) .OR.
     *    (PROF(IOFS+3) > 400.0) .OR. (PROF(IOFS+3) < 150.0)) THEN
        IFAIL = 888
        RETURN
      ENDIF

!--------------------------------------------------------------------
! Check water mixing ratios for super-saturation and min value
! (and reset to SATLIM * 100pc  humidity if required)
!--------------------------------------------------------------------

!  Set min mix ratio and check not supersaturated

      DO I=JPRTLEV+1, JPRTLEV+JPHUMLV
        PROF(I) = MAX(PROF(I),QMIN(I-JPRTLEV))      ! Set min mix ratio
        A = ECSVP(PROF(I-JPHUMLV))*SATLIM/100.0
        A = 622.0*A/(PLEVS(I-JPHUMLV) - A)
        IF (A > 0.0) THEN
          A = LOG(A) + HTOL
        ELSE
          IFAIL = 888
          RETURN
        ENDIF
        IF (PROF(I) > A) PROF(I) = MIN(PROF(I),A) ! reset to sat value*satlim
      ENDDO

!  Check surface value and correct if necessary     

      A = ECSVP(PROF(IOFS+1))*SATLIM/100.0
      A = 622.0*A/(PROF(IOFS+4) - A)
      IF (A > 0.0) THEN
        A = LOG(A) + HTOL
      ELSE
        IFAIL = 888
        RETURN
      ENDIF
      IF (PROF(IOFS+2) > A) PROF(IOFS+2) = MIN(PROF(IOFS+2),A)
      IF (PROF(IOFS+2) < -3.0) PROF(IOFS+2) = -3.0

!---------------------------------------------------------------------
!    Check background ozone profile
!    (not coded yet)
!----------------------------------------------------------------------

! End of Routine
! --------------

      RETURN
      END SUBROUTINE CHKPRF
