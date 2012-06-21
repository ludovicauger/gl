      MODULE YOMSENS

      IMPLICIT NONE
      SAVE

!     --------------------------------------------------

!*    Control for SENSitivity job

!     LOROCTV = .T. : OROGRAPHY AS CONTROL VARIABLE (821 ONLY)
!     LSTEP   = .T. : COMPUTATION OF OPTIMAL STEP-SIZE IN FIRST AND ONLY STEP
!                     OF MINIMISATION (801)
!     LMINI   = .T. : OPTIMISATION (821/801)
!     NPSCAL        : COST FUNCTION AND RELATED SCALAR PRODUCT (821)
!                     1 - J = Energy of departures from a reference (DEFAULT)
!                     2 - J = Geopotential at a single point
!                     3 - J = Potential vorticity departures from a reference
!                             < Not yet implemented >
!     NGNMI         : USE OF INITIALIZATION ROUTINES (if LNMIRQ=.T.)
!     RPLON,RPLAT   : COORDINATES OF THE SINGLE POINT FOR NPSCAL=5
!     SIGOR         : COEFFICIENT FOR OROGRAPHY StDev. USED IN JG_orog
!     ESIGOR        : Min. VALUE FOR OROGRAPHY StDev. USED IN JG_orog
!     SCALOR        : SCALING COEFFICIENT FOR GRAD.JG / GRAD.J
!     LGRVOL = .T.  : ACTIVATE GRADIENT NORMALIZATION BY SIDELP TO WRITE
!                        FILES OF 3D DENSITY OF GRADIENT
!     NJROPT        : TYPE OF COST FUNCTION:
!                             1 - QUADRATIC DISTANCE TO A REFERENCE (DEFAULT)
!                             2 - LINEAR INTEGRAL OF PARAMETERS

      LOGICAL LGRVOL 
      INTEGER NPSCAL 
      INTEGER NGNMI 
      INTEGER NJROPT 
      REAL RPLON 
      REAL RPLAT 
      REAL SIGOR 
      REAL ESIGOR 
      REAL SCALOR 
      LOGICAL LOROCTV 
      LOGICAL LSTEP 
      LOGICAL LMINI 

!     --------------------------------------------------
      END MODULE YOMSENS
