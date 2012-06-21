MODULE PARFPOS

#include "tsmbkind.h"

USE PARDIM


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! === basic dimensions for Full POST-PROCESSING ===

!     JPOSDOM : Maximum number of horizontal (sub)domains
!     JPOSLEN : Maximum length of a (sub)domain name
!     JPOSLIS : Maximum number of groups of subdomains
!     JPOSDIR : Maximum length of the path (or prefix) for the output files
!     JPOSLE  : Maximum number of eta levels on the output subdomain
!     JPOSGL  : Maximum number of latitude rows of the output gaussian grid

!     JPOSSCVA: Maximum number of post-processable passive scalars
!     JPOSPHY : Maximum number of surface fields
!     JPOSCFU : Maximum number of cumulated fluxes
!     JPOSXFU : Maximum number of instantaneous fluxes
!     JPOS3P  : Maximum number of pp. pressure levels
!     JPOS3H  : Maximum number of pp. height (above orography) levels
!     JPOS3TH : Maximum number of pp. potential temperature levels
!     JPOS3PV : Maximum number of pp. potential vorticity levels
!     JPOS3S  : Maximum number of pp. eta levels
!     JPOSVSO : Maximum number of climatology fields of output format or auxilary fields
!     JPOSSCVA: Maximum number of passive scalars
!     JPOSVX2 : Maximum number of free gp/sp upper air fields or extra surface fields
!     JPOSFSU : Maximum number of free gp/sp surface fields 
!     JPOS3DF : Maximum number of 3D dynamic fields
!     JPOS2DF : Maximum number of 2D dynamic fields
!     JPOSDYN : Maximum number of dynamic fields 


INTEGER_M, PARAMETER :: JPOSDOM=15
INTEGER_M, PARAMETER :: JPOSLEN=10
INTEGER_M, PARAMETER :: JPOSLIS=10
INTEGER_M, PARAMETER :: JPOSDIR=180
INTEGER_M, PARAMETER :: JPOSLE=JPMXLE
INTEGER_M, PARAMETER :: JPOSGL=JPMXGL

INTEGER_M, PARAMETER :: JPOSCFU=63
INTEGER_M, PARAMETER :: JPOSXFU=63
INTEGER_M, PARAMETER :: JPOS3P=31
INTEGER_M, PARAMETER :: JPOS3H=127
INTEGER_M, PARAMETER :: JPOS3TH=15
INTEGER_M, PARAMETER :: JPOS3PV=15
INTEGER_M, PARAMETER :: JPOS3S=JPOSLE
INTEGER_M, PARAMETER :: JPOSVSO=31
INTEGER_M, PARAMETER :: JPOSSCVA=5
INTEGER_M, PARAMETER :: JPOSVX2=70
INTEGER_M, PARAMETER :: JPOSFSU=15
INTEGER_M, PARAMETER :: JPOSPHY=157+JPOSVX2+JPOSFSU+JPOSCFU+JPOSXFU
INTEGER_M, PARAMETER :: JPOS3DF=63+JPOSSCVA+JPOSVX2
INTEGER_M, PARAMETER :: JPOS2DF=63+JPOSFSU
INTEGER_M, PARAMETER :: JPOSDYN=JPOS3DF+JPOS2DF

!     ------------------------------------------------------------------
END MODULE PARFPOS
