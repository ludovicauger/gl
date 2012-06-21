FUNCTION EPSPP (T1, S, F) 

#include "tsmbkind.h" 
!
!-------------------------------------------------------------------
!
! THIS FUNCTION CALCULATES THE IMAGINAIR PART OF THE DIELECTRIC CONSTANT
! FOR SALINE WATER
!
! SOURCE : MICROWAVE REMOTE SENSING PAG 2022
! NOTE THAT THE TEMPERATURE (T) IS IN DEGREES CELSIUS
! SALINITY (S) PARTS PER THOUSAND

IMPLICIT NONE

REAL_B :: EPSPP
REAL_B :: T1, S, F
REAL_B :: T, T2, ESWI, EO, PI, ESWO, ESW, B, TSW, SSWO, D, FI, SSW, A, TSWO

T  = T1 - 273.0
T2 = T - 25.0

ESWI = 4.9
EO   = 8.854E-12
PI   = 4.0 * ATAN (1.0)
ESWO = 87.134 - 1.949E-1 * T - 1.276E-2 * T * T + 2.491E-4 * T * T * T
A    = 1.0 + 1.613E-5 * T * S - 3.656E-3 * S + 3.210E-5 * S * S - 4.232E-7 * S * S * S
ESW  = ESWO * A

TSWO = 1.1109E-10 - 3.824E-12 * T + 6.938E-14 * T * T - 5.096E-16 * T * T * T
B    = 1.0 + 2.282E-5 * T * S - 7.638E-4 * S - 7.760E-6 * S * S + 1.105E-8 * S * S * S
TSW  = TSWO * B 
SSWO = S * (0.18252 - 1.4619E-3 * S + 2.093E-5 * S * S - 1.282E-7 * S * S * S)

D    = 25.0 - T
FI   = D * (2.033E-2 + 1.266E-4*D + 2.464E-6 * D * D - S * (1.849E-5 - 2.551E-7 * D + 2.551E-8 * D * D))
SSW  = SSWO * EXP (-FI)

EPSPP = TSW * F *(ESW - ESWI) / (1.0 + (TSW * F) ** 2.0) + SSW / (2.0 * PI * EO * F)

RETURN

END FUNCTION EPSPP
