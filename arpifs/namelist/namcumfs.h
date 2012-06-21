!****--------------------------------------------------------------------
!**** NAMCUMFS : Namelist for the simplified convection scheme
!**** 
!****  Author   : P. Lopez  ECMWF 01/2002 
!****
!****  Modifications:
!**** 
!****  P. Lopez   06-oct-2005   Removed microphysics parameters
!****
!****--------------------------------------------------------------------
#ifdef DOC
!***
!***  LECUMFS  : SWITCH ON SIMPLIFIED CONVECTIVE MASS-FLUX SCHEME IN TRAJECTORY
!***  LECUMFS2 : SWITCH ON SIMPLIFIED CONVECTIVE MASS-FLUX SCHEME IN TL AND AD
!***  LREGCV   : SWITCH ON REGULARIZATIONS OF SIMPLIFIED CONVECTION SCHEME 
!***             IN TANGENT-LINEAR AND ADJOINT CALCULATIONS
!***
!***---------------------------------------------------------------------
#endif
NAMELIST / NAMCUMFS / LECUMFS, LECUMFS2, LREGCV


