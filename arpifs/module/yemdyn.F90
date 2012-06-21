MODULE YEMDYN


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!===========   DIFFUSION      ===================
!           DIFFUSION FUNCTIONS

!  RDIVORE(NFLEVG,NSECPL)  : DIFFUSION OF VORTICITY
!  RDIDIVE(NFLEVG,NSECPL)  : DIFFUSION OF DIVERGENCE
!  RDITE  (NFLEVG,NSECPL)  : DIFFUSION OF TEMPERATURE
!  RDIQE  (NFLEVG,NSECPL)  : DIFFUSION OF HUMIDITY
!  RDIO3E (NFLEVG,NSECPL)  : DIFFUSION OF THERMODYNAMICAL OZONE
!  RDIPDE (NFLEVG,NSECPL)  : DIFFUSION OF PRESSURE DEPARTURE
!  RDIVDE (NFLEVG,NSECPL)  : DIFFUSION OF VERTICAL DIVERGENCE
!  RDISVE (NFLEVG,NSECPL)  : DIFFUSION OF PASSIVE SCALAR VAR.
!  RDISPE (NSECPL)        : DIFFUSION OF SURFACE PRESSURE

!===========   RADIATIVE      ===================
!           UPPER BOUNDARY CONDITION
!  XKCOEF (NSECPL)        : RUBC COEFFICIENT          
!  HDRUBC                 : DIFFUSION OF COUPLING GEOPOTENTIAL ON TOP OF ATM.

!=========== SEMI-IMPLICIT    ===================

! SIEHEL(NFLEVG,NFLEVG,NSECPL) : SOLUTION OF THE HELMHOLTZ EQUATION
!                                      FOR ALADIN
! ============ UPDATE FREQUENCY OF LBC

!    TEFRCL : Time interval between two updatings of the lateral boundary fields
!    NEFRCL : frequency of updating the lateral boundary coupling fields.
!             The LBC fields will be updated every NEFRCL time steps.
!    NDIMCPL: number of fields with true LCOUPLING attribute

REAL_B,ALLOCATABLE:: SIEHEL(:,:,:)
REAL_B,ALLOCATABLE:: RDIVORE(:,:)
REAL_B,ALLOCATABLE:: RDIDIVE(:,:)
REAL_B,ALLOCATABLE:: RDITE(:,:)
REAL_B,ALLOCATABLE:: RDIEGFL(:,:,:)
REAL_B,ALLOCATABLE:: RDIPDE(:,:)
REAL_B,ALLOCATABLE:: RDIVDE(:,:)
REAL_B,ALLOCATABLE:: RDISVE(:,:)
REAL_B,ALLOCATABLE:: RDISPE(:)
REAL_B,ALLOCATABLE:: XKCOEF(:)

INTEGER_M :: NEFRCL
INTEGER_M :: NDIMCPL
REAL_B :: TEFRCL
REAL_B :: HDRUBC
REAL_B :: TCDIS

!     ------------------------------------------------------------------
END MODULE YEMDYN
