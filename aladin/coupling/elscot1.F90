SUBROUTINE ELSCOT1 (PGM,PALFA,PGT1GMV,PGT1GMVS,PGT1GFL) 
 
!**** *ELSCOT1* - Coupling and Doubly-periodicisation on time level t1 
 
!     Purpose : 
!     -------   initialize GT3GMV,GT3GMVS, GT3GFL 
!               Relaxation and  doubly-periodicisation on time-level t1 
 
!** Interface : 
!   ---------- 
!              *CALL* *ELSCOT1(....) 
!              Explicit arguments : 
!              ------------------- 

!        PGT1GMV   : 
!        PGT1GMVS  : 
!        PGT1GFL   : 
     
!              PGT1      : gridpoint array time t1 (generic) 

!          Implicit arguments :  Plenty : dimensions, I/O control, scan 
!          -------------------   control, etc 
!     Method. 
!     ------ 
!     Externals. 
!     --------- 

!            ESC2R   : Put large scale fields into GT3GMV,GT3GMVS,GT3GFL
!            ESRLXT1 : Relaxation and Doubly-periodicisation 
!     Reference. 
!     --------- 
!     Documentation of ARPEGE/ALADIN 
!     Author. 
!     ------ 
!        G. Radnoti   *CNRM/GMAP*    METEO-FRANCE 
!         /Entirely following the structure in ELSCO by V.D. and A.J./ 
!     Modifications. 
!     ------------- 
!        Original : 94-01-13 
!        95-02-10 : R. Bubnova: new variables 
!        Modified : 95-06-03  F90-LD 
!        Modified : 96-06-11  L.D. ->AL06 
!        Modified 98-06-15 : P. Le Moigne (AL09, add pointers for ozone) 
!        Modified 98-12-02: C. Fischer - test the call to ESC2R for TL model 
!        R. El Khatib 99-04-07 : modified ESC2R 
!        Modified : 01-03-15 M. Szczech thermodynamical O3 
!        G. Radnoti   01-04-18 : make sure coupling with zeros in iter step 
!        J .Vivoda  03-2002    PC schemes for NH dynamics (LPC_XXXX keys) 
!        R. El Khatib : 01-08-07 Pruning options 
!        P.Smolikova 02-09-30 : interface to SC2CGAP for d4 in NH 
!        P.Termonia 03-04-03 : implement Radnoti's new coupling design 
!        A. Bogatchev : 03-05-01 B-level - add npsp in sc2cgap 
!        R.Brozkova 03-05-16 : coupling of the grid-point UA arrays  
!        C. Moussy  03-10-01 :   GT1GMV,GT1GMVS, GT1GFL
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!---------------------------------------------------------------------- 
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMCT0   , ONLY :  NCONF    ,LNHDYN   , &
 & LPC_OLD  ,LPC_NOTR   
USE YOMDYN   , ONLY : NCURRENT_ITER 
USE YEMCT0   , ONLY : NECOTL 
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
            
LOGICAL ::   LLNO_TIME_INTER 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "esc2r.intfb.h"
#include "esrlxt1.intfb.h"
 
!------------------------------------------------------------------------ 
!*     2. COMPUTE ADRESSES 
!        ---------------- 

!----------------------------------------------------------------------- 
!*     3. INITIALIZE GT3 
!        -------------- 
 
IF (LHOOK) CALL DR_HOOK('ELSCOT1',0,ZHOOK_HANDLE)
ITIMLEV=1 
LLNO_TIME_INTER=(NECOTL /= -1).AND.(NCONF == 401.OR. &
 & NCONF == 501.OR.NCONF == 601)   
 
IF (.NOT.LLNO_TIME_INTER) THEN 

  CALL ESC2R(ITIMLEV,ZGT3GMV,ZGT3GMVS,ZGT3GFL,NEDLST)
ENDIF 
IF (NCURRENT_ITER>0.AND.((LPC_OLD.AND.LNHDYN).OR.LPC_NOTR))THEN 
  ZGT3GMV=0.0_JPRB 
  ZGT3GMVS=0.0_JPRB 
  ZGT3GFL=0.0_JPRB 
 
ENDIF 
!----------------------------------------------------------------------- 
!*     4. RELAXATION AND DOUBLY PERIODICISATION 
!        ------------------------------------- 
 
!          4.1  INTERFACE TO GLOBAL RELAXATION COEFFICIENT ARRAY 
!               -------------------------------------------------- 
 
!          4.2  RELAXATION 
!               ---------- 

CALL ESRLXT1(NGALEF,PALFA,PGM,ZGT3GMV,ZGT3GMVS,ZGT3GFL,PGT1GMV, &
 & PGT1GMVS,PGT1GFL)   
 
!--------------------------------------------------------------- 
 
IF (LHOOK) CALL DR_HOOK('ELSCOT1',1,ZHOOK_HANDLE)
END SUBROUTINE ELSCOT1 
