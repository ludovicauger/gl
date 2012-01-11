!****--------------------------------------------------------------------
!**** NAMCUMF : Namelist for the massflux scheme
!**** 
!****  Author   : M. Leutbecher  ECMWF 01/2006 
!****
!****  Modifications:
!**** 
!****
!****--------------------------------------------------------------------
#ifdef DOC
!***
!***  RMFSOLUV: imlicitness factor for mass flux solver for momentum
!***  RMFSOLTQ: imlicitness factor for mass flux solver for T and q
!***  RMFSOLCT: imlicitness factor for chemical tracers
!***
!***---------------------------------------------------------------------
#endif
NAMELIST / NAMCUMF / RMFSOLUV, RMFSOLTQ, RMFSOLCT


