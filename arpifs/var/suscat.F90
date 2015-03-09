SUBROUTINE SUSCAT

!**** *SUSCAT  - Set up JOT array for SCAT observations.
!****              
!
!     Purpose.
!     -------
!           Prepare the logistic parameters needed:
!                For the diagnostic cost function table.
!
!**   Interface.
!**   ---------
!**   *CALL* * SUSCAT *
!**         The common in YOMERERSCA 
!**
!
!     Author: Giovanna De Chiara & Anne Fouilloux
!     Date  : 22/02/2012
!
!     Externals.
!     ----------
!  
!     Modifications
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARDIMO  , ONLY : JPXVAR
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT

USE YOMERSCA , ONLY : NSCATSNS
USE YOMCOCTP , ONLY : NSCATT, CCMOOTP
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR
USE YOMCOSJO , ONLY : JOT, NJOTTSZ, NJOTISZ, NPRTBINS
USE YOMNMEV  , ONLY : NODEV1
USE YOMDB

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL :: LLP

INTEGER(KIND=JPIM) :: IU

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSCAT',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLP = NPRINTLEV >= 1 .OR. LALLOPR
IU = NULOUT

!     ------------------------------------------------------------------

!*       1. SET UP LOGISTIC PARAMETERS FOR SCAT COMPUTATIONS
!           ------------------------------------------------

NSCATSNS=  9
! Fill JO-Table structure JOT
JOT(NSCATT)%size = NSCATSNS
JOT(NSCATT)%name = CCMOOTP(NSCATT)
IF( NSCATSNS > 0 ) ALLOCATE(JOT(NSCATT)%jost(NSCATSNS))
NJOTTSZ = NJOTTSZ + NSCATSNS*NJOTISZ

ALLOCATE(JOT(NSCATT)%jost( 1 )%cost (JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 1 )%count(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 1 )%countall(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 1 )%event1(JPXVAR,NODEV1))
ALLOCATE(JOT(NSCATT)%jost( 1 )%obimpact(JPXVAR,NPRTBINS))

JOT(NSCATT)%jost( 1 )%codetype    =  8
JOT(NSCATT)%jost( 1 )%cost(:,:)   = 0.0_JPRB
JOT(NSCATT)%jost( 1 )%obserr(:)   = 0.0_JPRB
JOT(NSCATT)%jost( 1 )%bgerr(:)    = 0.0_JPRB
JOT(NSCATT)%jost( 1 )%obimpact(:,:) = 0.0_JPRB
JOT(NSCATT)%jost( 1 )%count(:,:)    = 0
JOT(NSCATT)%jost( 1 )%countall(:,:) = 0
JOT(NSCATT)%jost( 1 )%status(:,:)   = 0
JOT(NSCATT)%jost( 1 )%event1(:,:)   = 0
JOT(NSCATT)%jost( 1 )%sname(1:32) = " Old ERS 1 Scatterometer "

ALLOCATE(JOT(NSCATT)%jost( 2 )%cost (JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 2 )%count(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 2 )%countall(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 2 )%event1(JPXVAR,NODEV1))
ALLOCATE(JOT(NSCATT)%jost( 2 )%obimpact(JPXVAR,NPRTBINS))

JOT(NSCATT)%jost( 2 )%codetype    =  122
JOT(NSCATT)%jost( 2 )%cost(:,:)   = 0.0_JPRB
JOT(NSCATT)%jost( 2 )%obserr(:)   = 0.0_JPRB
JOT(NSCATT)%jost( 2 )%bgerr(:)    = 0.0_JPRB
JOT(NSCATT)%jost( 2 )%obimpact(:,:) = 0.0_JPRB
JOT(NSCATT)%jost( 2 )%count(:,:)    = 0
JOT(NSCATT)%jost( 2 )%countall(:,:) = 0
JOT(NSCATT)%jost( 2 )%status(:,:)   = 0
JOT(NSCATT)%jost( 2 )%event1(:,:)   = 0
JOT(NSCATT)%jost( 2 )%sname(1:32) = " New ERS 1 Scatterometer "

ALLOCATE(JOT(NSCATT)%jost( 3 )%cost (JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 3 )%count(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 3 )%countall(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 3 )%event1(JPXVAR,NODEV1))
ALLOCATE(JOT(NSCATT)%jost( 3 )%obimpact(JPXVAR,NPRTBINS))

JOT(NSCATT)%jost( 3 )%codetype    =  122
JOT(NSCATT)%jost( 3 )%cost(:,:)   = 0.0_JPRB
JOT(NSCATT)%jost( 3 )%obserr(:)   = 0.0_JPRB
JOT(NSCATT)%jost( 3 )%bgerr(:)    = 0.0_JPRB
JOT(NSCATT)%jost( 3 )%obimpact(:,:) = 0.0_JPRB
JOT(NSCATT)%jost( 3 )%count(:,:)    = 0
JOT(NSCATT)%jost( 3 )%countall(:,:) = 0
JOT(NSCATT)%jost( 3 )%status(:,:)   = 0
JOT(NSCATT)%jost( 3 )%event1(:,:)   = 0
JOT(NSCATT)%jost( 3 )%sname(1:32) = " ERS 2 Scatterometer "

ALLOCATE(JOT(NSCATT)%jost( 4 )%cost (JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 4 )%count(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 4 )%countall(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 4 )%event1(JPXVAR,NODEV1))
ALLOCATE(JOT(NSCATT)%jost( 4 )%obimpact(JPXVAR,NPRTBINS))

JOT(NSCATT)%jost( 4 )%codetype    =  301
JOT(NSCATT)%jost( 4 )%cost(:,:)   = 0.0_JPRB
JOT(NSCATT)%jost( 4 )%obserr(:)   = 0.0_JPRB
JOT(NSCATT)%jost( 4 )%bgerr(:)    = 0.0_JPRB
JOT(NSCATT)%jost( 4 )%obimpact(:,:) = 0.0_JPRB
JOT(NSCATT)%jost( 4 )%count(:,:)    = 0
JOT(NSCATT)%jost( 4 )%countall(:,:) = 0
JOT(NSCATT)%jost( 4 )%status(:,:)   = 0
JOT(NSCATT)%jost( 4 )%event1(:,:)   = 0
JOT(NSCATT)%jost( 4 )%sname(1:32) = " QuickSCAT SeaWind "

ALLOCATE(JOT(NSCATT)%jost( 5 )%cost (JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 5 )%count(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 5 )%countall(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 5 )%event1(JPXVAR,NODEV1))
ALLOCATE(JOT(NSCATT)%jost( 5 )%obimpact(JPXVAR,NPRTBINS))

JOT(NSCATT)%jost( 5 )%codetype    =  139
JOT(NSCATT)%jost( 5 )%cost(:,:)   = 0.0_JPRB
JOT(NSCATT)%jost( 5 )%obserr(:)   = 0.0_JPRB
JOT(NSCATT)%jost( 5 )%bgerr(:)    = 0.0_JPRB
JOT(NSCATT)%jost( 5 )%obimpact(:,:) = 0.0_JPRB
JOT(NSCATT)%jost( 5 )%count(:,:)    = 0
JOT(NSCATT)%jost( 5 )%countall(:,:) = 0
JOT(NSCATT)%jost( 5 )%status(:,:)   = 0
JOT(NSCATT)%jost( 5 )%event1(:,:)   = 0
JOT(NSCATT)%jost( 5 )%sname(1:32) = " METOP-A ASCAT "


ALLOCATE(JOT(NSCATT)%jost( 6 )%cost (JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 6 )%count(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 6 )%countall(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 6 )%event1(JPXVAR,NODEV1))
ALLOCATE(JOT(NSCATT)%jost( 6 )%obimpact(JPXVAR,NPRTBINS))

JOT(NSCATT)%jost( 6 )%codetype    =  302
JOT(NSCATT)%jost( 6 )%cost(:,:)   = 0.0_JPRB
JOT(NSCATT)%jost( 6 )%obserr(:)   = 0.0_JPRB
JOT(NSCATT)%jost( 6 )%bgerr(:)    = 0.0_JPRB
JOT(NSCATT)%jost( 6 )%obimpact(:,:) = 0.0_JPRB
JOT(NSCATT)%jost( 6 )%count(:,:)    = 0
JOT(NSCATT)%jost( 6 )%countall(:,:) = 0
JOT(NSCATT)%jost( 6 )%status(:,:)   = 0
JOT(NSCATT)%jost( 6 )%event1(:,:)   = 0
JOT(NSCATT)%jost( 6 )%sname(1:32) = " OceanSat-2 Scatterometer "


ALLOCATE(JOT(NSCATT)%jost( 7 )%cost (JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 7 )%count(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 7 )%countall(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 7 )%event1(JPXVAR,NODEV1))
ALLOCATE(JOT(NSCATT)%jost( 7 )%obimpact(JPXVAR,NPRTBINS))

JOT(NSCATT)%jost( 7 )%codetype    =  139
JOT(NSCATT)%jost( 7 )%cost(:,:)   = 0.0_JPRB
JOT(NSCATT)%jost( 7 )%obserr(:)   = 0.0_JPRB
JOT(NSCATT)%jost( 7 )%bgerr(:)    = 0.0_JPRB
JOT(NSCATT)%jost( 7 )%obimpact(:,:) = 0.0_JPRB
JOT(NSCATT)%jost( 7 )%count(:,:)    = 0
JOT(NSCATT)%jost( 7 )%countall(:,:) = 0
JOT(NSCATT)%jost( 7 )%status(:,:)   = 0
JOT(NSCATT)%jost( 7 )%event1(:,:)   = 0
JOT(NSCATT)%jost( 7 )%sname(1:32) = " METOP-B ASCAT "

ALLOCATE(JOT(NSCATT)%jost( 8 )%cost (JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 8 )%count(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 8 )%countall(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 8 )%event1(JPXVAR,NODEV1))
ALLOCATE(JOT(NSCATT)%jost( 8 )%obimpact(JPXVAR,NPRTBINS))

JOT(NSCATT)%jost( 8 )%codetype    =  302
JOT(NSCATT)%jost( 8 )%cost(:,:)   = 0.0_JPRB
JOT(NSCATT)%jost( 8 )%obserr(:)   = 0.0_JPRB
JOT(NSCATT)%jost( 8 )%bgerr(:)    = 0.0_JPRB
JOT(NSCATT)%jost( 8 )%obimpact(:,:) = 0.0_JPRB
JOT(NSCATT)%jost( 8 )%count(:,:)    = 0
JOT(NSCATT)%jost( 8 )%countall(:,:) = 0
JOT(NSCATT)%jost( 8 )%status(:,:)   = 0
JOT(NSCATT)%jost( 8 )%event1(:,:)   = 0
JOT(NSCATT)%jost( 8 )%sname(1:32) = " ISS RapidSCAT "

ALLOCATE(JOT(NSCATT)%jost( 9 )%cost (JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 9 )%count(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 9 )%countall(JPXVAR,NPRTBINS))
ALLOCATE(JOT(NSCATT)%jost( 9 )%event1(JPXVAR,NODEV1))
ALLOCATE(JOT(NSCATT)%jost( 9 )%obimpact(JPXVAR,NPRTBINS))

JOT(NSCATT)%jost( 9 )%codetype    =  302
JOT(NSCATT)%jost( 9 )%cost(:,:)   = 0.0_JPRB
JOT(NSCATT)%jost( 9 )%obserr(:)   = 0.0_JPRB
JOT(NSCATT)%jost( 9 )%bgerr(:)    = 0.0_JPRB
JOT(NSCATT)%jost( 9 )%obimpact(:,:) = 0.0_JPRB
JOT(NSCATT)%jost( 9 )%count(:,:)    = 0
JOT(NSCATT)%jost( 9 )%countall(:,:) = 0
JOT(NSCATT)%jost( 9 )%status(:,:)   = 0
JOT(NSCATT)%jost( 9 )%event1(:,:)   = 0
JOT(NSCATT)%jost( 9 )%sname(1:32) = " HY-2A Scatterometer "


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSCAT',1,ZHOOK_HANDLE)
END SUBROUTINE SUSCAT
