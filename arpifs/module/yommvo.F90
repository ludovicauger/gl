MODULE YOMMVO

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!*

!     /YOMMVO/  J. PAILLEUX 90/03/28
!                     P. MOLL     90/04/04
!                     J. PAILLEUX 90/04/09
!                     P. MOLL     90/04/10
!                     J. PAILLEUX 90/04/12
!                     P. MOLL     90/04/13
!                     J. PAILLEUX 90/06/09 CHANGE OF NAMES
!                     J. PAILLEUX 91/05/06 ADDITION OF TS,WS,SNOW.
!                     J. PAILLEUX 91/09/08 FIELDS FOR SCATTEROMETER.
!                     E.ANDERSSON 92/03/04 LOWEST LEVEL U & V FOR TOVS
!                     E.ANDERSSON 97/11/14 GOM-VARIABLES MORE FLEXIBLE

! Conventional upperair
LOGICAL :: LGOMU
LOGICAL :: LGOMV
LOGICAL :: LGOMT
LOGICAL :: LGOMQ
LOGICAL :: LGOMO3
LOGICAL :: LGOMCLW
LOGICAL :: LGOMCIW
LOGICAL :: LGOMCC

! TOVS/SATEM upperair
LOGICAL :: LGSMU
LOGICAL :: LGSMV
LOGICAL :: LGSMT
LOGICAL :: LGSMQ
LOGICAL :: LGSMO3
LOGICAL :: LGSMCLW
LOGICAL :: LGSMCIW
LOGICAL :: LGSMCC

!     ------------------------------------------------------------------

END MODULE YOMMVO
