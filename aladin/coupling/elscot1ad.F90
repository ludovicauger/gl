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
!---------------------------------------------------------------------- 
#include "tsmbkind.h" 
 
USE YOMCT0   , ONLY :  NCONF    ,LNHDYN   ,& 
            &LPC_OLD  ,LPC_NOTR 
USE YOMDYN   , ONLY : NCURRENT_ITER 
USE YEMCT0   , ONLY : NECOTL,NECOAD 
USE YOMDIM   , ONLY : NFLEVG  
USE YEMDIM   , ONLY : NGALEF 
USE YEMGT3B  , ONLY : NEDLST 
USE YOMLUN   , ONLY : NULOUT 
USE YEMDYN   , ONLY : NDIMCPL
USE YOMGMV   , ONLY :  YT0 
  
!---------------------------------------------------------------------- 
 
IMPLICIT NONE 
 
 
! * DUMMY: 
 
 
REAL_B  :: PGT1GMV(NEDLST,NFLEVG,YT0%NDIM),& 
         &   PGT1GMVS(NEDLST,YT0%NDIMS), &
         &   PGT1GFL(NEDLST,NFLEVG,NDIMCPL) 
 
REAL_B :: PGM(NEDLST) 
REAL_B :: PALFA(NEDLST,NGALEF) 
 
!---------------------------------------------------------------------- 
 
! * LOCAL REAL ARRAYS: 
 
REAL_B :: ZGT3GMV(NEDLST,NFLEVG,YT0%NDIM),& 
         &   ZGT3GMVS(NEDLST,YT0%NDIMS), &
         &   ZGT3GFL(NEDLST,NFLEVG,NDIMCPL) 
 
! * LOCAL INTEGER SCALARS: 
INTEGER_M :: ITIMLEV
            
! * LOCAL LOGICAL SCALARS: 
LOGICAL ::   LLNO_TIME_INTER 
 
!------------------------------------------------------------------------ 
!*     2. COMPUTE ADRESSES 
!        ---------------- 


 
!----------------------------------------------------------------------- 
 
!          4.2  RELAXATION 
!               ---------- 

 
CALL ESRLXT1AD(NGALEF,PALFA,PGM,ZGT3GMV,ZGT3GMVS,ZGT3GFL,PGT1GMV,& 
  &   PGT1GMVS,PGT1GFL) 
 
!--------------------------------------------------------------- 
!*     3. COPY INTO GT3
IF (NCURRENT_ITER>0.AND.((LPC_OLD.AND.LNHDYN).OR.LPC_NOTR)) THEN
  ZGT3GMV=_ZERO_
  ZGT3GMVS=_ZERO_
  ZGT3GFL=_ZERO_
ENDIF
IF (NECOAD == -1) THEN
  ITIMLEV=1
    CALL ESC2RAD(ITIMLEV,ZGT3GMV,ZGT3GMVS,ZGT3GFL,NEDLST)
ENDIF
RETURN 
END SUBROUTINE ELSCOT1AD 
