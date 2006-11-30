!****--------------------------------------------------------------------
!**** NAMCUMFS : Namelist for the simplified convection scheme
!**** 
!****  Author   : P. Lopez  ECMWF 01/2002 
!****--------------------------------------------------------------------
#ifdef DOC
!***
!***  RENTRS   : COEFFICIENT FOR SIMPLIFIED ENTRAINMENT RATE (EPS=RENTRS/Z)
!***  RDETRS   : FRACTIONAL DETRAINMENT RATE (IN M-1) 
!***  RAUTCV   : AUTOCONVERSION COEFFICIENT FOR CONVECTIVE CLOUD WATER
!***  RDZAUT   : HEIGHT (W.R.T. CLOUD BASE) ABOVE WHICH AUTOCONVERSION  
!***             BECOMES ACTIVE.
!***  LECUMFS  : SWITCH ON SIMPLIFIED CONVECTIVE MASS-FLUX SCHEME IN TRAJECTORY
!***  LECUMFS2 : SWITCH ON SIMPLIFIED CONVECTIVE MASS-FLUX SCHEME IN TL AND AD
!***  LREGCV   : SWITCH ON REGULARIZATIONS OF SIMPLIFIED CONVECTION SCHEME 
!***             IN TANGENT-LINEAR AND ADJOINT CALCULATIONS
!***
!***---------------------------------------------------------------------
#endif
NAMELIST / NAMCUMFS / RAUTCV,  RDZAUT,  RENTRS, RDETRS, LECUMFS, LECUMFS2, LREGCV


