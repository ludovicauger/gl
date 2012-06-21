SUBROUTINE VAL923(LDNEW)


#include "tsmbkind.h"

USE YOMCLI   , ONLY : NTPMER   ,NTPGLA   ,SMASK    ,SMANQ    ,&
            &STHER    ,SALBN    ,SALBX    ,SALBM    ,SALBG    ,&
            &SALBB    ,SEMIN    ,SEMIX    ,SEMIM    ,SEMIG    ,&
            &SEMIB    ,SDEPN    ,SDEPX    ,SARGN    ,SARGX    ,&
            &SSABN    ,SSABX    ,SRSMN    ,SRSMX    ,SZZ0N    ,&
            &SZZ0M    ,SZZ0B    ,SZZ0U    ,SZZ0D

#ifdef DOC
!**** *GEO923*

!     PURPOSE.
!     --------
!      Compute the constants (YOMCLI) which are used by configuration 923.

!     INTERFACE.
!     ----------
!      CALL VAL923(LDNEW)
!        LDNEW = .FALSE. if old fields required
!        Results in YOMCLI.

!     AUTHORS.
!     --------
!      D. Giard 97-05-06

!     MODIFICATIONS.
!     --------------

#endif

IMPLICIT NONE


!     DUMMY LOGICAL SCALARS
LOGICAL LDNEW


!  Threshold defining the mask
SMASK= _HALF_
!  Value for missing data + 1
SMANQ=-9998._JPRB
!  Land-use types for sea and ice-cap
NTPMER= 1
NTPGLA= 2
!  Roughness length : minimum, sea, sea-ice, urban areas, desert
SZZ0N= 0.001_JPRB
SZZ0M= 0.001_JPRB
SZZ0B= 0.001_JPRB
SZZ0U= 2.500_JPRB
SZZ0D= 0.001_JPRB
!  Ration of thermal to kinetic roughness length
STHER= 0.10_JPRB
!  Albedo : minimum, maximum, sea, ice-cap, sea-ice
IF (LDNEW) THEN
  SALBN= 0.05_JPRB
  SALBX= 0.80_JPRB
ELSE
  SALBN= 0.07_JPRB
  SALBX= 0.70_JPRB
ENDIF
SALBM= 0.07_JPRB
SALBG= 0.75_JPRB
SALBB= 0.65_JPRB
!  Emissivity : minimum, maximum, sea, ice-cap, sea-ice
SEMIN= 0.90_JPRB
SEMIX= 1.00_JPRB
SEMIM= 0.96_JPRB
SEMIG= 0.98_JPRB
SEMIB= 0.97_JPRB
!  Soil depth : minimum, maximum
SDEPN= 0.10_JPRB
SDEPX= 8.00_JPRB
!  Percentage of clay : minimum, maximum
SARGN=  3._JPRB
SARGX= 58._JPRB
!  Percentage of sand : minimum, maximum
SSABN=  6._JPRB
SSABX= 92._JPRB
!  Minimum surface resistance : minimum, maximum
SRSMX=5000._JPRB
SRSMN=   _ONE_

RETURN
END SUBROUTINE VAL923
