!****--------------------------------------------------------------------
!**** NAMCUMFS : Namelist for the simplified convection scheme
!**** 
!****  Author   : P. Lopez  ECMWF 01/2002 
!****--------------------------------------------------------------------
#ifdef DOC
!***
!***  RENTRS  : COEFFICIENT FOR SIMPLIFIED ENTRAINMENT RATE (EPS=RENTRS/Z)
!***  RDETRS  : FRACTIONAL DETRAINMENT RATE (IN M-1) 
!***  RAUTCV  : AUTOCONVERSION COEFFICIENT FOR CONVECTIVE CLOUD WATER
!***  RDZAUT  : HEIGHT (W.R.T. CLOUD BASE) ABOVE WHICH AUTOCONVERSION  
!***            BECOMES ACTIVE.
!***  LECUMFS : SWITCH FOR SIMPLIFIED CONVECTION SCHEME
!***
!***---------------------------------------------------------------------
#endif
NAMELIST / NAMCUMFS / RAUTCV,  RDZAUT,  RENTRS, RDETRS, LECUMFS


