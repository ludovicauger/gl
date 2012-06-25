SUBROUTINE EPAK3W (PGT3GMV,PGT3GMVS,PGT3GFL) 
 
!**** EPAK3W 
!     ------- 
 
!     Purpose 
!     ------- 
!       Tranferring one packet of the gridpoint state variables to GMVCPL,GMVSCPL,GFLCPL 
!       holding the E+I area only 
!       or 
!       Tranferrring spectral data variables to SP3UBC 
!       for coupling on spectral data 
 
!**   Interface. 
!     ---------- 
 
!        Explicit arguments : 
!        -------------------- 
!        PGT3GMV : 
!           PGT3GMVS: 
!           PGT3GFL : 
 
!        Implicit arguments :  Dimensions, scanning parameters 
!        --------------------  description of E+I area 
 
!     Method. 
!     -------  Complete latitude by latitude transfer of points belonging to 
!             the E+I zone only. Points in C zone are dropped. 
 
!     Externals. 
!     ---------- 
!               none 
 
!     Reference. 
!     ---------- 
!        Arpege/Aladin documentation and also documentation of Arepeg/IFS 
 
!     Author. 
!     ------- 
!        Alain Joly, CNRM/GMAP 
 
!     Modifications. 
!     -------------- 
!        2/10/92, original 
!        Modified 96-05-22 : V.I. & L.D.  clean coupling 
!        Modified 96-06-10 : L.D. -> AL06 rewrited 
!        Modified 97-05-09 : D.Dvorak -> quadratic inerpolation of LBC 
!        Modified 99-03-17 : C.Fischer - do some godam' cleaning 
!        R. El Khatib 99-04-07 : spectral aspect + cleanups 
!        Modified 02-09-06 : C. Moussy (JMA): tendency coupling 
!        Modified 03-04-03 : P.Termonia -> Radnoti's new coupling design 
!        Modifies 03-10-01 : C.Moussy  fill GMVCPL,GMVSCPL,GFLCPL instead 
!                             of GT3BUF, and allocate and fill 
!                  Z00GMV,Z00GFL, Z00GMVS
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      -------------------------------------------------------------------- 
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LTENC   ,LALLTC 
USE YEMGT3B  , ONLY : NEDLST  ,GMVCPL,  GMVSCPL, GFLCPL  
USE YEMDYN   , ONLY : NEFRCL  ,NDIMCPL
USE YEMCT0   , ONLY : LQCPL  ,NDD01 
USE YEMCT3   , ONLY : LESWLS 
USE YOMGMV   , ONLY : YT0 
 
!      -------------------------------------------------------------------- 

IMPLICIT NONE 
  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3GMV(NEDLST,NFLEVG,YT0%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3GMVS(NEDLST,YT0%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGT3GFL(NEDLST,NFLEVG,NDIMCPL) 

!      -------------------------------------------------------------------- 

!     ISWP1 : start adress of 1st coupling data in GMVCPL,GMVSCPL,GFLCPL
!     ISWP2 : start adress of 2nd coupling data in GMVCPL,GMVSCPL,GFLCPL
!     ISWP3 : start adress of 3rd coupling data in GMVCPL,GMVSCPL,GFLCPL
!     ISWAP: offset due to coupling data swap
!             (start adress to write data on GMVCPL,GMVSCPL,GFLCPL)
INTEGER(KIND=JPIM) ::  ISWAP,ISWAP1, ISWP1, ISWP2, ISWP3
 
REAL(KIND=JPRB) ::  ZFRCL, ZRVFRCL, ZRVSQFRCL, ZSQFRCL 

REAL(KIND=JPRB), ALLOCATABLE :: Z00GMV(:,:,:),Z00GMVS(:,:),Z00GFL(:,:,:) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -------------------------------------------------------------------- 

#include "abor1.intfb.h"
 
!      -------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('EPAK3W',0,ZHOOK_HANDLE)
!      -------------------------------------------------------------------- 

!     1.     PREPARATIONS 
!            ------------ 
 
!     1.1 Size of a coupling dataset 
!         -------------------------- 
 
!     1.2 Adresses of the coupling datasets + intermediate variables 
!         ---------------------------------------------------------- 
 
IF (LQCPL) THEN
  ISWP1=1
  ISWP2=2
  ISWP3=3
  ZFRCL=REAL(NEFRCL,JPRB) 
  ZRVFRCL=1.0_JPRB/ZFRCL 
  ZSQFRCL=ZFRCL**2 
  ZRVSQFRCL=1.0_JPRB/ZSQFRCL 
ELSE 
  IF (LESWLS) THEN 
    ISWAP=1
  ELSE 
    ISWAP=2
  ENDIF 
  ISWAP1=3
ENDIF 
 
!     2.     STORE COUPLING DATA 
!            ------------------- 
 
!       2.1 Store gridpoint data 
!           -------------------- 
 
IF (LQCPL) THEN 
  IF (NDD01 == 1) THEN 
    GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP1)= &
     & PGT3GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)   
    
    GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP1)= &
     & PGT3GMVS(1:NEDLST,1:YT0%NDIMS)   
                
    GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP1)= &
     & PGT3GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)   
    
  ELSEIF (NDD01 == 2) THEN 
    GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP3)= &
     & (PGT3GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)-  &
     & GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP1))*ZRVFRCL   
    
    GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP3)= &
     & ( PGT3GMVS(1:NEDLST,1:YT0%NDIMS)- &
     & GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP1)) *ZRVFRCL       
        
    GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP3)= &
     & ( PGT3GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)-  &
     & GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP1))*ZRVFRCL   
 
    GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP2)=0 
    GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP2)=0 
    GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP2)=0 
  
  ELSEIF (NDD01 == 0) THEN 
     
    ALLOCATE(Z00GMV(NEDLST,NFLEVG,YT0%NDIM)) 
    ALLOCATE(Z00GMVS(NEDLST,YT0%NDIMS)) 
    ALLOCATE(Z00GFL(NEDLST,NFLEVG,NDIMCPL)) 
     
    Z00GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)= &
     & GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP2)*ZSQFRCL &
     & +GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP3)*ZFRCL  &
     & +GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP1)   
     
    Z00GMVS(1:NEDLST,1:YT0%NDIMS)= &
     & GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP2)*ZSQFRCL &
     & +GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP3)*ZFRCL  &
     & +GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP1)   
     
    Z00GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)= &
     & GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP2)*ZSQFRCL &
     & +GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP3)*ZFRCL  &
     & +GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP1)   

    GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP3)= &
     & 0.5_JPRB*ZRVFRCL*(PGT3GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)-  &
     & GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP1))  
     
    GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP3)= &
     & 0.5_JPRB*ZRVFRCL*(PGT3GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)-  &
     & GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP1))  
     
    GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP3)= &
     & 0.5_JPRB*ZRVFRCL*(PGT3GMVS(1:NEDLST,1:YT0%NDIMS)-  &
     & GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP1))   
     
    GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP1)=  &
     & Z00GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)  
       
    GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP1)= &
     & Z00GMVS(1:NEDLST,1:YT0%NDIMS)   
       
    GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP1)= &
     & Z00GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)   
                
    GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP2)= &
     & (PGT3GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM) &
     & -GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP1)- &
     & GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWP3)*ZFRCL &
     & )*ZRVSQFRCL   
            
    GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP2)= &
     & ( PGT3GMVS(1:NEDLST,1:YT0%NDIMS) &
     & -GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP1) &
     & -GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWP3)*ZFRCL &
     & )*ZRVSQFRCL   
         
    GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP2)= &
     & (PGT3GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)- &
     & GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP1)-  &
     & GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWP3)*ZFRCL  &
     & )*ZRVSQFRCL   

    DEALLOCATE(Z00GMV) 
    DEALLOCATE(Z00GMVS) 
    DEALLOCATE(Z00GFL)     
      
  ELSE 
    CALL ABOR1('EPAK3W : INTERNAL ERROR NDD01') 
  ENDIF 
ELSEIF (LTENC.AND.LALLTC) THEN 
    
  GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWAP1)= &
   & GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWAP)   
  GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWAP)= &
   & PGT3GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)    
   
  GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWAP1)= &
   & GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWAP)   
  GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWAP)= &
   & PGT3GMVS(1:NEDLST,1:YT0%NDIMS)    
   
  GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWAP1)= &
   & GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWAP)   
  GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWAP)= &
   & PGT3GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)    
  
ELSE 

  GMVCPL(1:NEDLST,1:NFLEVG,1:YT0%NDIM,ISWAP)= &
   & PGT3GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)    

  GMVSCPL(1:NEDLST,1:YT0%NDIMS,ISWAP)= &
   & PGT3GMVS(1:NEDLST,1:YT0%NDIMS)   
        
  GFLCPL(1:NEDLST,1:NFLEVG,1:NDIMCPL,ISWAP)= &
   & PGT3GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)   
          
ENDIF 
 
!      -------------------------------------------------------------------- 
IF (LHOOK) CALL DR_HOOK('EPAK3W',1,ZHOOK_HANDLE)
END SUBROUTINE EPAK3W 
