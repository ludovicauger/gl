      REAL FUNCTION ECSVP(PTARG)

!     Function to compute saturated vapour pressure in pascals.
!     This is the same as the ifs routine based on the Smithsonian Table
!     but made standalone for TOVSCODE.
!     Input PTARG is temperature in deg K.

!     R. Saunders Mar 97
!     Converted to F90 Brett Harris Jun 97

#include "param_ecsvp.h"

!  Dummy Variables

      REAL, INTENT(IN) :: PTARG
      
!  External Functions

      REAL, EXTERNAL :: ALFA

! Start of Routine

      ECSVP = R1ES *
     *      (ALFA(PTARG)*EXP(R3LES*(PTARG-RTT)/(PTARG-R4LES)) +
     *      (1.0-ALFA(PTARG))*EXP(R3IES*(PTARG-RTT)/(PTARG-R4IES)))


! End of Routine

      RETURN
      END FUNCTION ECSVP


      REAL FUNCTION ALFA(PTARG)

! ALFA is calculated to distinguish the three cases:

!                   ALFA=1            water phase
!                   ALFA=0            ice phase
!                   0 < ALFA < 1      mixed phase

#include "param_ecsvp.h"

!  Dummy Variables

      REAL, INTENT(IN) :: PTARG

! Start of Routine

      ALFA = MIN(1.0,((MAX(RTICE,MIN(RTWAT,PTARG))-RTICE)
     *       /(RTWAT-RTICE))**2) 

! End of Routine

      RETURN
      END FUNCTION ALFA
