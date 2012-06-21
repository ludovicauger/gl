MODULE YEMGSL


#include "tsmbkind.h"

IMPLICIT NONE

SAVE


!----- Comdeck YEMGSL  *** FOR SEMI-LAGRANGIAN

REAL_B :: RIPORE
REAL_B :: RJPORE
REAL_B :: REGPK
REAL_B :: RNOBILE
REAL_B :: RLON0R
REAL_B :: REBETA
REAL_B :: RHSUD
REAL_B :: RMERCAT
REAL_B :: RESBETA
REAL_B :: RECBETA

!      FOR EFFICIENT REVERSE PROJECTION    
!     ---------------------------------------
!     THIS  BLOCK SHOULD NOT BE CONFUSED WITH ANY OTHER    
!     GEOMETRICAL  BLOCK! IT HOLDS EFFECTIVE GEOMETRICAL
!     PARAMETERS NEEDED IN ALADIN. ININTIALIZED IN SUEGEO.  

!     RIPORE : COPY OF XIPORE, X-location of the pole (Stereo/Lambert)
!     RJPORE : COPY OF XJPORE, Y-location of the pole (Stereo/Lambert)
!     REGPK  : COPY OF XGGPK , effective projection parameter
!     RNOBILE: QUANTITY TO SCALE THE DISTANCE TO THE POLE
!              r**2 * RNOBILE = [(1-sin(phi))/(1+sin(phi))]**REGPK  
!     RLON0R : ROTATED PROJECTION REFERENCE LONGITUDE (COPY OF XLON0R)
!     REBETA : COPY OF XBETA                                     
!     RESBETA: sinus of beta                                     
!     RECBETA: cosinus of beta                                     
!     RHSUD  : COPY OF HSUD                                      
!     RMERCAT: QUANTITY TO SCALE THE DISTANCE IN MERCATOR PROJECTION
!              x * RMERCAT = lon - lon0
!              y * RMERCAT = - ln(cos(phi)/(1.+sin(phi)))

END MODULE YEMGSL
