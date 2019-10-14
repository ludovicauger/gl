SUBROUTINE ELSIN0TA(YDRIP, YDML_LBC, YDELBC_FIELDS)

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
!      B. Bochenek (Oct 2013): computations of EWB1 and EWB2 removed
!                              LLSWAP -> LLREADCOU
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF
USE YOMCT2   , ONLY : NSTAR2
USE YOMCT3   , ONLY : NSTEP
USE YOMINI   , ONLY : LDFI    ,LBIAS
USE YOMDFI   , ONLY : NEDFI
USE YOMLUN   , ONLY : NULOUT
USE YEMLBC_INIT,ONLY : LQCPL   ,NECOAD  ,NECOTL  ,LE0COTA  ,LTENC
USE YEMLBC_MODEL,ONLY : TELBC_MODEL
USE YEMLBC_FIELDS,ONLY : TELBC_FIELDS
USE YOMRIP   , ONLY : TRIP
!----------------------------------------------------------------------

IMPLICIT NONE

TYPE(TRIP),INTENT(INOUT):: YDRIP
TYPE(TELBC_MODEL),INTENT(INOUT):: YDML_LBC
TYPE(TELBC_FIELDS),INTENT(INOUT):: YDELBC_FIELDS 
LOGICAL :: LLCONF, LLREADCOU
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSIN0TA',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NSTOP=>YDRIP%NSTOP)
!----------------------------------------------------------------------

!*   1. Test logical switches to prevent unforeseen use
!       -----------------------------------------------

IF (LE0COTA.AND.(.NOT.ALLOCATED(YDELBC_FIELDS%GMVCPL))) THEN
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

IF (LDFI.AND.NEDFI == 6) THEN
  WRITE(NULOUT,*) 'WARNING IN ELSIN0TA: DFI COUPLING WEIGHTS',&
   & ' EWB AND TL/AD WEIGHTS WILL BE DIFFERENT'  
ENDIF

!*   2. Setup time dependent coupling parameters
!       ----------------------------------------

!       First time step
IF (NSTEP == NSTAR2) THEN
  YDML_LBC%NETLS1=NSTEP
ENDIF

!       Swapping time step
LLREADCOU=((NSTEP == (YDML_LBC%NETLS1+YDML_LBC%NEFRCL)).AND.(NSTEP /= NSTOP))
IF (LLREADCOU) THEN
  YDML_LBC%NETLS1=YDML_LBC%NETLS1+YDML_LBC%NEFRCL
ENDIF


!*   3. Set gt3buf to zero (no perturbation - no sensitivity on LBC)
!       ------------------

IF (LE0COTA) THEN
  YDELBC_FIELDS%GMVCPL(:,:,:,:) = 0.0_JPRB
  YDELBC_FIELDS%GMVSCPL(:,:,:) = 0.0_JPRB
  YDELBC_FIELDS%GFLCPL(:,:,:,:) = 0.0_JPRB
  IF (LTENC) YDELBC_FIELDS%GMVSTENC(:,:,:) = 0.0_JPRB
  WRITE(NULOUT,*) ' NSTEP = ',NSTEP,' --- GMVCPL and its brothers  SET TO ZERO'
ENDIF

!----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ELSIN0TA',1,ZHOOK_HANDLE)
END SUBROUTINE ELSIN0TA
