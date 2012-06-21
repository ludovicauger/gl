MODULE YEMDYN


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!===========   DIFFUSION      ===================
!           DIFFUSION FUNCTIONS

!  RDIVORE(NFLEV,NSECPL)  : DIFFUSION OF VORTICITY
!  RDIDIVE(NFLEV,NSECPL)  : DIFFUSION OF DIVERGENCE
!  RDITE  (NFLEV,NSECPL)  : DIFFUSION OF TEMPERATURE
!  RDIQE  (NFLEV,NSECPL)  : DIFFUSION OF HUMIDITY
!  RDIPDE (NFLEV,NSECPL)  : DIFFUSION OF PRESSURE DEPARTURE
!  RDIVDE (NFLEV,NSECPL)  : DIFFUSION OF VERTICAL DIVERGENCE
!  RDISVE (NFLEV,NSECPL)  : DIFFUSION OF PASSIVE SCALAR VAR.
!  RDISPE (NSECPL)        : DIFFUSION OF SURFACE PRESSURE

!===========   RADIATIVE      ===================
!           UPPER BOUNDARY CONDITION
!  XKCOEF (NSECPL)        : RUBC COEFFICIENT          


!=========== SEMI-IMPLICIT    ===================

! SIEHEL(NFLEV,NFLEV,NSECPL) : SOLUTION OF THE HELMHOLTZ EQUATION
!                                      FOR ALADIN
! ============ UPDATE FREQUENCY OF LBC

!    TEFRCL : Time interval between two updatings of the lateral boundary fields
!    NEFRCL : frequency of updating the lateral boundary coupling fields.
!             The LBC fields will be updated every NEFRCL time steps.

! ============ BELL SHAPE FILTER COEFFICIENTS

!    RBELL1, RBELL2: drive intensity of a smoothing effect. The filter acts
!                    on the spectrum as a very classical dumping modulation:
!                    ampl = ampl * e(-rbell((n/N)**2+(m/M)**2))
!                    RBELL1 all the fields but msl press (RBELL2)

!AB   REAL SIEHEL(NFLEV,NFLEV,NSECPL)
!AB   REAL RDIVORE(NFLEV,NSECPL)
!AB   REAL RDIDIVE(NFLEV,NSECPL)
!AB   REAL RDITE  (NFLEV,NSECPL)
!AB   REAL RDIQE  (NFLEV,NSECPL)
!AB   REAL RDIPDE (NFLEV,NSECPL)
!AB   REAL RDIVDE (NFLEV,NSECPL)
!AB   REAL RDISVE (NFLEV,NSECPL)
!AB   REAL RDISPE (NSECPL)
REAL_B,ALLOCATABLE:: SIEHEL(:,:,:)
REAL_B,ALLOCATABLE:: RDIVORE(:,:)
REAL_B,ALLOCATABLE:: RDIDIVE(:,:)
REAL_B,ALLOCATABLE:: RDITE(:,:)
REAL_B,ALLOCATABLE:: RDIQE(:,:)
REAL_B,ALLOCATABLE:: RDIPDE(:,:)
REAL_B,ALLOCATABLE:: RDIVDE(:,:)
REAL_B,ALLOCATABLE:: RDISVE(:,:)
REAL_B,ALLOCATABLE:: RDISPE(:)
REAL_B,ALLOCATABLE:: XKCOEF(:)
REAL_B :: RBELL1
REAL_B :: RBELL2

INTEGER_M :: NEFRCL
REAL_B :: TEFRCL




!        POINTER STATEMENTS

!AB   POINTER (MSIEHEL,SIEHEL )
!AB   POINTER (MDIVORE,RDIVORE),(MDIDIVE,RDIDIVE)
!AB   POINTER (MDITE  ,RDITE  ),(MDIQE  ,RDIQE  )
!AB   POINTER (MDIPDE ,RDIPDE ),(MDIVDE ,RDIVDE )
!AB   POINTER (MDISVE ,RDISVE )
!AB   POINTER (MDISPE ,RDISPE )

!     ------------------------------------------------------------------
END MODULE YEMDYN
