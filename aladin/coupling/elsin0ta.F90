SUBROUTINE ELSIN0TA

!**** *ELSIN0TA* - Initialize the coupling gridpoint buffer to 0
!                  and set up properly coupling parameters for AD model

!     Purpose : In the cases where the coupling routines are formally
!     -------   needed, but where the coupling information itself is
!               devoted to be lost, this routine nullifies the GT3BUF array
!               The routine is called at control level 4 as a substitute to
!               the "true" routine ELSRW (TL and AD models, eg.)

!               Furthermore, elsin0ta recomputes timestep dependent
!               coupling parameters for the simple Davies relaxation
!               (inspired from elsrw)

!**   Interface :
!     ----------
!              *CALL* *ELSIN0TA

!     Explicit arguments :
!     -------------------
!                none

!     Implicit arguments :  Not that much ...
!     -------------------

!     Method.
!     ------

!     Externals.
!     ---------

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN

!     Author.
!     ------
!        C. Fischer   *Meteo-France / CNRM / GMAP*
!        Original : 98-11-20

!     Modifications.
!     -------------
!      G. Radnoti,03-10-07: GT3BUF-->GMVCPL and its brothers
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF   ,NSTOP
USE YOMCT2   , ONLY : NSTAR2
USE YOMCT3   , ONLY : NSTEP
USE YOMINI   , ONLY : NEINI   ,LBIAS
USE YOMDFI   , ONLY : NEDFI
USE YOMLUN   , ONLY : NULOUT
USE ELBC0A_MOD,ONLY : LQCPL   ,NECOAD  ,NECOTL  ,LE0COTA  ,LTENC
USE ELBC0B_MOD,ONLY : NEFRCL  ,GMVCPL  ,GMVSCPL ,GFLCPL   ,GMVSTENC
USE ELBC3_MOD, ONLY : EWB1    ,EWB2    ,NETLS1  ,NETLS2   ,LESWLS

!----------------------------------------------------------------------

IMPLICIT NONE

LOGICAL :: LLCONF, LLSWAP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSIN0TA',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!*   1. Test logical switches to prevent unforeseen use
!       -----------------------------------------------

IF (LE0COTA.AND.(.NOT.ALLOCATED(GMVCPL))) THEN
  WRITE(NULOUT,*) 'THE ATTEMPT WAS MADE TO NULLIFY ARRAY GMVCPL and the ',&
   & 'other 2 cpl buffers but GMVCPL IS NOT YET ALLOCATED'  
  CALL ABOR1('ELSIN0TA: GMVCPL NOT ALLOCATED')
ENDIF

IF ((NECOAD >= 1).OR.(NECOTL >= 1)) THEN
  WRITE(NULOUT,*) ' --- WARNING IN ELSIN0TA --- '
  WRITE(NULOUT,*) 'THE CHOICE FOR THE COUPLING IN TL/AD MODELS ',&
   & 'MIGHT NOT BE CONSISTENT WITH LE0COTA=',LE0COTA  
ENDIF

LLCONF=(NCONF == 401).OR.(NCONF == 501).OR.(NCONF == 601).OR.&
 & (NCONF == 801).OR.(NCONF/100 == 1)  

IF (.NOT.LLCONF) THEN
  WRITE(NULOUT,*) 'THE CONFIGURATION ',NCONF,' SHOULD NOT USE ',&
   & 'THE ROUTINE ELSIN0TA'  
  CALL ABOR1('ELSIN0TA: BAD CONFIGURATION')
ENDIF

IF (LQCPL) THEN
  WRITE(NULOUT,*) 'ERROR IN ELSIN0TA: LQCPL NOT IMPLEMENTED'
  CALL ABOR1('ELSIN0TA: LQCPL=TRUE')
ENDIF

IF (LBIAS) THEN
  WRITE(NULOUT,*) 'ERROR IN ELSIN0TA: LBIAS NOT IMPLEMENTED'
  CALL ABOR1('ELSIN0TA: LBIAS=TRUE')
ENDIF

IF (NEINI == 2.AND.NEDFI == 6) THEN
  WRITE(NULOUT,*) 'WARNING IN ELSIN0TA: DFI COUPLING WEIGHTS',&
   & ' EWB1/EWB2 AND TL/AD WEIGHTS WILL BE DIFFERENT'  
ENDIF

!*   2. Setup time dependent coupling parameters
!       ----------------------------------------

!       First time step
IF (NSTEP == NSTAR2) THEN
  NETLS1=NSTEP
  NETLS2=NETLS1+NEFRCL
ENDIF
!       Swapping time step
LLSWAP=((NSTEP == NETLS2).AND.(NSTEP /= NSTOP))
IF (LLSWAP) THEN
  NETLS1=NETLS2
  NETLS2=NETLS1+NEFRCL
  LESWLS=.NOT.LESWLS
ENDIF
!       Compute the weights EWB1 and EWB2
IF((NSTEP == NSTOP).AND.(NSTEP == NETLS2))THEN
  EWB1=0.0_JPRB
  EWB2=1.0_JPRB
ELSE
  EWB1=REAL(NETLS2-NSTEP,JPRB)/REAL(NEFRCL,JPRB)
  EWB2=REAL(NSTEP-NETLS1,JPRB)/REAL(NEFRCL,JPRB)
ENDIF

!*   3. Set gt3buf to zero (no perturbation - no sensitivity on LBC)
!       ------------------

IF (LE0COTA) THEN
  GMVCPL(:,:,:,:) = 0.0_JPRB
  GMVSCPL(:,:,:) = 0.0_JPRB
  GFLCPL(:,:,:,:) = 0.0_JPRB
  IF (LTENC) GMVSTENC(:,:,:) = 0.0_JPRB
  WRITE(NULOUT,*) ' NSTEP = ',NSTEP,' --- GMVCPL and its brothers  SET TO ZERO'
ENDIF

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSIN0TA',1,ZHOOK_HANDLE)
END SUBROUTINE ELSIN0TA
