      SUBROUTINE CHKPRF(ISERIES,ISATID,ISUBTYPE,PAV,
     *                  PSAV,PPRES,SATLIM,IFAIL)

! ROUTINE.
! --------
!     CHKPRF  

! PURPOSE.
! --------
!     ROUTINE TO CHECK THAT THE SURFACE TEMPERATURES PRESSURES ARE WITHIN 
!     PHYSICALLY REASONABLE BOUNDS. THE HUMIDITY AND OZONE PROFILES ARE 
!     ALSO CHECKED
!     AND IF LESS THAN AN UNREALISTIC VALUE IS ADJUSTED TO GIVE REASONABLE
!     MINIMUM VALUES AT EACH LEVEL. FOR LARGE VALUES THE SPECIFIC HUMIDITY
!     IS RESET TO SOME SUPER-SATURATION LIMIT SPECIFIED BY SATLIM.

! INTERFACE.
! ----------
!     CALL CHKPRF(ISERIES,ISATID,ISUBTYPE,PAV,
!    *            PSAV,PPRES,SATLIM,IFAIL)

! INPUT.
! ------
!   ISERIES  - pointer for series index in list
!   ISATID   - pointer for satid index in list
!   ISUBTYPE - pointer for subtype index in list
!   PAV      - model background air variable profiles
!   PSAV     - model background surface air variables
!   PPRES    - pressure levels to be used in RT calculations
!   SATLIM   - Supersaturation limit (1=100%; 2=200%)

! OUTPUT.
! -------
!   PAV   - model background air variable profiles (adjusted)
!   IFAIL = 0 Good profile; 
!         = 887 Temp Profile outside RTTOV limits
!         = 888 Temp profile outside physically meaningful limits 
!         = 999 Pointer for max and min limit profiles not valid

! EXTERNALS.
! ----------
!     ECSVP

! AUTHOR.
! -------
! Tony McNally (July 95)
! Modified by Roger Saunders (Jan 97)
! Converted to F90 by Brett Harris (Jun 97)
! Added ozone by Roger Saunders (Nov 97)
! Modified for new interface by Rose Munro (Aug 98)

      USE YOMLUN, ONLY : NULOUT

!  Common Blocks

#include "param_1dvar.h"
#include "comidsat.h"
#include "cparam.h"
#include "prflim.h"

!  Dummy Variables

      INTEGER, INTENT(IN)    :: ISERIES,ISATID,ISUBTYPE
      REAL,    INTENT(INOUT) :: PAV(JPRTLEV,JPRTAV)
      REAL,    INTENT(INOUT) :: PSAV(JPRTSAV)
      REAL,    INTENT(INOUT) :: PPRES(JPRTLEV)
      REAL,    INTENT(IN)    :: SATLIM
      INTEGER, INTENT(OUT)   :: IFAIL

!  External Functions

      REAL, EXTERNAL :: ECSVP

!  Local Variables

      REAL :: PAV0(JPRTLEV,JPRTAV)
      REAL :: HTOL = 0.0

      REAL    :: A
      INTEGER :: I, ID, ICOEF

! Start of routine
! ----------------

      ID    = 0
      ICOEF = 0

      CALL TRANSLATE_ID(JPTSERIES_USED,NSERIES,NSATID,NSUBTYPE,
     *                  KSERIES,ISERIES,ISATID,ISUBTYPE,
     *                  ID,ICOEF)

      IF (ID == 0) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - CHKPRF: ID PROBLEM')
      ENDIF
      IF (ICOEF == 0) THEN
        IFAIL = 999
        CALL ABOR1('TOVSCODE - CHKPRF: ICOEF PROBLEM')
      ENDIF

      PAV0 = PAV                    ! Save incoming profile

!--------------------------------------------------------------------
! Check water mixing ratios for super-saturation and min value
! (and reset to SATLIM * 100pc  humidity if required)
!--------------------------------------------------------------------

!  Set min mix ratio and check not supersaturated for pressures gt 50hPa      

      DO I=1,JPRTLEV
        PAV(I,2) = MAX(PAV(I,2),QMIN(I,ICOEF)/1000.0) ! Set min mix ratio
        IF (PPRES(I) > 50.0) THEN                     ! Convert QMIN from g/kg to kg/kg
          A = ECSVP(PAV(I,1))*SATLIM/100.0
          A = 0.622*A/(PPRES(I) - A)     ! convert to kg/kg
          IF (A < 0.0) THEN
            IFAIL = 888
            RETURN
          ENDIF
          IF (PAV(I,2) > A) PAV(I,2) = MIN(PAV(I,2),A) ! reset to sat value*satlim
        ENDIF
      ENDDO
      
!  Set min OZONE mix ratio       

      DO I=1,JPRTLEV
        IF(PAV(I,3) < 0.0)IFAIL = 888
        PAV(I,3) = MAX(PAV(I,3),1.E-9)                ! Set min mix ratio
        RETURN
      ENDDO

!  Check surface value and correct if necessary     

      A = ECSVP(PSAV(1))*SATLIM/100.0
      A = 0.622*A/(PSAV(3) - A)
      IF (A < 0.0) THEN
        IFAIL = 888
        RETURN
      ENDIF
      IF (PSAV(2) > A) PSAV(2) = MIN(PSAV(2),A)
      IF (PSAV(2) < 0.00005) PSAV(2) = 0.00005

! End of Routine
! --------------

      RETURN
      END SUBROUTINE CHKPRF
