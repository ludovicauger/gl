SUBROUTINE ELSCOT1AD (PGM,PALFA,PGT1GMV,PGT1GMVS,PGT1GFL) 

!**** *ELSCOT1AD* - Adjoint of the Coupling and Doubly-periodicisation
!                   on time level t1

!     Purpose : compute adresses of XT3 in  GT3 (meant to be the sensitivity
!     -------   to the external forcing solution in the Davies formulation)
!               initialize GT3
!               Relaxation and  doubly-periodicisation on time-level t1
!---------------------------------------------------------------------- 
!     Reference.
!     ---------
!     Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                         lateral boundary conditions"
!     in Tellus, vol. 50A, pp 167-185, 1998
!     Author.
!     ------
!        C. Fischer   *CNRM/GMAP*    METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 98-11-19
!                   after elscot1 from cycle AL09
!        Claude Fischer 99-08-02  modified esc2rad (according ryad)
!        G. Radnoti   01-04-18 : make sure coupling with zeros in iter step
!        R. El Khatib : 01-08-07 Pruning options
!        J .Vivoda  03-2002    PC schemes for NH dynamics (LPC_XXXX keys)
!        P.Smolikova 02-09-30 : interface to SC2CGAP for d4 in NH
!        P. Termonia 03-04-03 : implement Radnoti's new coupling design
!        R.Brozkova 03-05-16 : coupling of the grid-point UA arrays
!        G. Radnoti 03-10-07 : adaptation to GMV/GFL
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!---------------------------------------------------------------------- 
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMCT0   , ONLY :      LNHDYN   , &
 & LPC_OLD  ,LPC_NOTR   
USE YOMDYN   , ONLY : NCURRENT_ITER 
USE YEMCT0   , ONLY : NECOAD 
USE YOMDIM   , ONLY : NFLEVG  
USE YEMDIM   , ONLY : NGALEF 
USE YEMGT3B  , ONLY : NEDLST 
USE YEMDYN   , ONLY : NDIMCPL
USE YOMGMV   , ONLY :  YT0 
  
!---------------------------------------------------------------------- 
 
IMPLICIT NONE 
 
! * DUMMY: 
 
REAL(KIND=JPRB)                  :: PGM(NEDLST) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PALFA(NEDLST,NGALEF) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGT1GMV(NEDLST,NFLEVG,YT0%NDIM) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGT1GMVS(NEDLST,YT0%NDIMS) ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PGT1GFL(NEDLST,NFLEVG,NDIMCPL) ! UNDETERMINED INTENT
!---------------------------------------------------------------------- 
 
 
REAL(KIND=JPRB) :: ZGT3GMV(NEDLST,NFLEVG,YT0%NDIM), &
 & ZGT3GMVS(NEDLST,YT0%NDIMS), &
 & ZGT3GFL(NEDLST,NFLEVG,NDIMCPL)   
 
INTEGER(KIND=JPIM) :: ITIMLEV
            
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "esc2rad.intfb.h"
#include "esrlxt1ad.intfb.h"
 
!------------------------------------------------------------------------ 
!*     2. COMPUTE ADRESSES 
!        ---------------- 

!----------------------------------------------------------------------- 
 
!          4.2  RELAXATION 
!               ---------- 

IF (LHOOK) CALL DR_HOOK('ELSCOT1AD',0,ZHOOK_HANDLE)
CALL ESRLXT1AD(NGALEF,PALFA,PGM,ZGT3GMV,ZGT3GMVS,ZGT3GFL,PGT1GMV, &
 & PGT1GMVS,PGT1GFL)   
 
!--------------------------------------------------------------- 
!*     3. COPY INTO GT3
IF (NCURRENT_ITER>0.AND.((LPC_OLD.AND.LNHDYN).OR.LPC_NOTR)) THEN
  ZGT3GMV=0.0_JPRB
  ZGT3GMVS=0.0_JPRB
  ZGT3GFL=0.0_JPRB
ENDIF
IF (NECOAD == -1) THEN
  ITIMLEV=1
  CALL ESC2RAD(ITIMLEV,ZGT3GMV,ZGT3GMVS,ZGT3GFL,NEDLST)
ENDIF
IF (LHOOK) CALL DR_HOOK('ELSCOT1AD',1,ZHOOK_HANDLE)
END SUBROUTINE ELSCOT1AD 
