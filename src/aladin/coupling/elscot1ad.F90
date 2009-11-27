SUBROUTINE ELSCOT1AD(PGM,PALFA,PGT1GMV,PGT1GMVS,PGT1GFL) 

! ELSCOT1AD - Adjoint of the Coupling and Doubly-periodicisation
!             on time level t1

! Purpose
! -------
!   compute adresses of XT3 in  GT3 (meant to be the sensitivity
!   to the external forcing solution in the Davies formulation)
!   initialize GT3
!   Relaxation and  doubly-periodicisation on time-level t1

! Reference
! ---------
!   Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                       lateral boundary conditions"
!   in Tellus, vol. 50A, pp 167-185, 1998

! Author
! ------
!   19-Nov-1998 C. Fischer (CNRM/GMAP, METEO-FRANCE)
!               after elscot1 from cycle AL09

! Modifications
! -------------
!   02-Aug-1999 C. Fischer    modified esc2rad (according ryad)
!   18-Apr-2001 G. Radnoti    make sure coupling with zeros in iter step
!   07-Aug-2001 R. El Khatib  Pruning options
!      Mar-2002 J. Vivoda     PC schemes for NH dynamics (LPC_XXXX keys)
!   30-Sep-2002 P. Smolikova  interface to SC2CGAP for d4 in NH
!   03-Apr-2003 P. Termonia   implement Radnoti's new coupling design
!   16-May-2003 R. Brozkova   coupling of the grid-point UA arrays
!   07-Oct-2003 G. Radnoti    adaptation to GMV/GFL
!   01-Oct-2003 M. Hamrud     CY28 Cleaning
!   10-Jun-2004 J. Masek      NH cleaning (LPC_NOTR)
!   10-Apr-2007 S. Ivatek-S.  Initialisation for NEC
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB 
USE YEMCT0   , ONLY : NECOAD 
USE YEMDIM   , ONLY : NGALEF 
USE YEMDYN   , ONLY : NDIMCPL
USE YEMGT3B  , ONLY : NEDLST 
USE YOMCT0   , ONLY : LNHDYN   ,LPC_OLD
USE YOMDIM   , ONLY : NFLEVG  
USE YOMDYN   , ONLY : NCURRENT_ITER 
USE YOMGMV   , ONLY : YT0 
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
  
!------------------------------------------------------------------------------
 
IMPLICIT NONE 
 
REAL(KIND=JPRB)        :: PGM(NEDLST) ! UNDETERMINED INTENT
REAL(KIND=JPRB)        :: PALFA(NEDLST,NGALEF) ! UNDETERMINED INTENT
REAL(KIND=JPRB)        :: PGT1GMV(NEDLST,NFLEVG,YT0%NDIM) ! UNDETERMINED INTENT
REAL(KIND=JPRB)        :: PGT1GMVS(NEDLST,YT0%NDIMS) ! UNDETERMINED INTENT
REAL(KIND=JPRB)        :: PGT1GFL(NEDLST,NFLEVG,NDIMCPL) ! UNDETERMINED INTENT

!------------------------------------------------------------------------------
 
REAL(KIND=JPRB) :: ZGT3GMV(NEDLST,NFLEVG,YT0%NDIM), &
 & ZGT3GMVS(NEDLST,YT0%NDIMS), &
 & ZGT3GFL(NEDLST,NFLEVG,NDIMCPL)   
 
INTEGER(KIND=JPIM) :: ITIMLEV
            
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "esc2rad.intfb.h"
#include "esrlxt1ad.intfb.h"
 
!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELSCOT1AD',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

!      1. INITIALISATION
!         --------------

ZGT3GMV(:,:,:)=0.0_JPRB
ZGT3GMVS(:,:)=0.0_JPRB
ZGT3GFL(:,:,:)=0.0_JPRB

!      4. RELAXATION 
!         ---------- 

CALL ESRLXT1AD(NGALEF,PALFA,PGM,ZGT3GMV,ZGT3GMVS,ZGT3GFL,PGT1GMV, &
 & PGT1GMVS,PGT1GFL)   
 
!------------------------------------------------------------------------------

!*     3. COPY INTO GT3
!         -------------

IF (NCURRENT_ITER>0.AND.LPC_OLD.AND.LNHDYN) THEN
  ZGT3GMV=0.0_JPRB
  ZGT3GMVS=0.0_JPRB
  ZGT3GFL=0.0_JPRB
ENDIF

IF (NECOAD == -1) THEN
  ITIMLEV=1
  CALL ESC2RAD(ITIMLEV,ZGT3GMV,ZGT3GMVS,ZGT3GFL,NEDLST)
ENDIF

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELSCOT1AD',1,ZHOOK_HANDLE)
END SUBROUTINE ELSCOT1AD 
