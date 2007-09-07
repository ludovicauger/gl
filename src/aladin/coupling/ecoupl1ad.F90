SUBROUTINE ECOUPL1AD 
!**** *ECOUPL1AD* - Control routine for ad t1 coupling (caller of elscot1ad)
!     Purpose.   Calls t1 coupling
!     --------
!**   Interface.
!     ----------
!        *CALL* *ECOUPL1AD ()
!     Author.
!     -------
!       G. Radnoti
!     Modifications.
!      G. Radnoti: bug correction: mandatory argument KPTRGP
!      P.Smolikova 02-09-30 : interface to SC2CGAP for d4 in NH
!      P. Termonia 03-04-03 : implement Radnoti's new coupling design
!      C. Soci     03-05-23 : pruning
!       R. Brozkova 03-05-17: implement coupling of GPUA arrays
!       G. Radnoti  03-10-07: adaptation to GMV-GFL structure
!     --------------
!        Original : 01-03-12 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        C.Fischer: 04-03-08: debug for new gfl dataflow (by the way, I was
!                             the original author of this routine ...)

USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMDIM   , ONLY :  NFLEVG,NGPBLKS, NPROMA, NDLUXG, &
 & NDGUXG, NUNDEFLD   
USE YEMDIM   , ONLY : NBZONL,NBZONG 
USE YEMDYN   , ONLY : NDIMCPL
USE YEMGT3B   , ONLY : GMGT3, EALFAGT3,NEDLST,NLATGPP,NLONGPP 
USE YOM_YGFL , ONLY : YGFL     ,YGFLC 
USE YOMGFL   , ONLY : GFLT1 
USE YOMGMV   , ONLY : GMVT1,GMVT1S, YT1 , YT0 
 
IMPLICIT NONE 
 
! Local variables 
INTEGER(KIND=JPIM) :: JGPBLKS, JPROMA,ILATG,ILONG,IND,ICPL,JFL 
             
REAL(KIND=JPRB), ALLOCATABLE ::   ZGT1GMV(:,:,:),ZGT1GMVS(:,:),ZGT1GFL(:,:,:) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "elscot1ad.intfb.h"
 
IF (LHOOK) CALL DR_HOOK('ECOUPL1AD',0,ZHOOK_HANDLE)
ALLOCATE(ZGT1GMV(NEDLST,NFLEVG,YT0%NDIM)) 
ALLOCATE(ZGT1GMVS(NEDLST,YT0%NDIMS)) 
ALLOCATE(ZGT1GFL(NEDLST,NFLEVG,NDIMCPL)) 
 
! initialization by a large negative number         
ZGT1GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)=-9999_JPRB
ZGT1GMVS(1:NEDLST,1:YT0%NDIMS)=-9999_JPRB
ZGT1GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)=-9999_JPRB
      
! Orography was passed but never used, so pruned here 
IND=0 
DO JGPBLKS=1,NGPBLKS 
  DO JPROMA=1,NPROMA 
    IF (NLATGPP(JPROMA,JGPBLKS) > 0) THEN 
      ILATG=NLATGPP(JPROMA,JGPBLKS) 
      ILONG=NLONGPP(JPROMA,JGPBLKS) 
      IF (ILONG <= NBZONL.OR.ILONG > NDLUXG-NBZONL.OR.&
         & ILATG <= NBZONG.OR.ILATG > NDGUXG-NBZONG) THEN   
        IND=IND+1   
! remplissage pour les champs GMVT1     
        IF (YT1%MU /= NUNDEFLD) THEN                        
          ZGT1GMV(IND,1:NFLEVG,YT0%MU) = &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MU,JGPBLKS)
          GMVT1(JPROMA,1:NFLEVG,YT1%MU,JGPBLKS) = 0.0_JPRB
        ENDIF 
       
        IF (YT1%MV /= NUNDEFLD) THEN                             
          ZGT1GMV(IND,1:NFLEVG,YT0%MV) = &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MV,JGPBLKS)
          GMVT1(JPROMA,1:NFLEVG,YT1%MV,JGPBLKS) = 0.0_JPRB
        ENDIF 
        
        IF (YT1%MT /= NUNDEFLD) THEN   
          ZGT1GMV(IND,1:NFLEVG,YT0%MT)= &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MT,JGPBLKS)
          GMVT1(JPROMA,1:NFLEVG,YT1%MT,JGPBLKS) = 0.0_JPRB
        ENDIF 
          
        IF (YT1%MSPD /= NUNDEFLD) THEN                
          ZGT1GMV(IND,1:NFLEVG,YT0%MSPD) = &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MSPD,JGPBLKS)
          GMVT1(JPROMA,1:NFLEVG,YT1%MSPD,JGPBLKS) = 0.0_JPRB
        ENDIF 
       
        IF (YT1%MSVD /= NUNDEFLD) THEN          
          ZGT1GMV(IND,1:NFLEVG,YT0%MSVD) = &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MSVD,JGPBLKS)
          GMVT1(JPROMA,1:NFLEVG,YT1%MSVD,JGPBLKS) = 0.0_JPRB
        ENDIF 
       
!ab             no coupling of VOR and DIV here
!        IF (YT1%MVOR /= NUNDEFLD) THEN       
!          ZGT1GMV(IND,1:NFLEVG,YT0%MVOR) = &
!           & GMVT1(JPROMA,1:NFLEVG,YT1%MVOR,JGPBLKS)
!          GMVT1(JPROMA,1:NFLEVG,YT1%MVOR,JGPBLKS) = 0.0_JPRB
!        ENDIF 
       
!        IF (YT1%MDIV /= NUNDEFLD) THEN          
!          ZGT1GMV(IND,1:NFLEVG,YT0%MDIV)= &
!           & GMVT1(JPROMA,1:NFLEVG,YT1%MDIV,JGPBLKS)
!          GMVT1(JPROMA,1:NFLEVG,YT1%MDIV,JGPBLKS) = 0.0_JPRB
!        ENDIF 
       
! remplissage pour les champs GMVT1S       
        IF (YT1%MSP /= NUNDEFLD) THEN         
          ZGT1GMVS(IND,YT0%MSP)=  &
           & GMVT1S(JPROMA,YT1%MSP,JGPBLKS)
          GMVT1S(JPROMA,YT1%MSP,JGPBLKS) = 0.0_JPRB
        ENDIF 
                          
! remplissage pour les champs GFLT1                    
                
        ICPL=0 
        DO JFL=1,YGFL%NUMFLDS 
          IF (YGFLC(JFL)%NCOUPLING==1) THEN 
            ICPL=ICPL+1 
            
            ZGT1GFL(IND,1:NFLEVG,ICPL)= &
             & GFLT1(JPROMA,1:NFLEVG,YGFLC(JFL)%MP1,JGPBLKS)
            GFLT1(JPROMA,1:NFLEVG,YGFLC(JFL)%MP1,JGPBLKS) = 0.0_JPRB
          ELSEIF (YGFLC(JFL)%NCOUPLING==-1) THEN
            ICPL=ICPL+1
           
            ZGT1GFL(IND,1:NFLEVG,ICPL)=YGFLC(JFL)%REFVALC
          ENDIF 
        ENDDO          
      ENDIF 
    ENDIF 
  ENDDO 
ENDDO 

CALL ELSCOT1AD(GMGT3,EALFAGT3,ZGT1GMV,ZGT1GMVS,ZGT1GFL) 
 
IND=0 
DO JGPBLKS=1,NGPBLKS 
  DO JPROMA=1,NPROMA 
    IF (NLATGPP(JPROMA,JGPBLKS) > 0) THEN 
      ILATG=NLATGPP(JPROMA,JGPBLKS) 
      ILONG=NLONGPP(JPROMA,JGPBLKS) 
      IF (ILONG <= NBZONL.OR.ILONG > NDLUXG-NBZONL.OR.&
         & ILATG <= NBZONG.OR.ILATG > NDGUXG-NBZONG) THEN   
        IND=IND+1   
! remplissage pour les champs GMVT1    
        IF (YT1%MU /= NUNDEFLD) THEN                        
          GMVT1(JPROMA,1:NFLEVG,YT1%MU,JGPBLKS) = &
           & ZGT1GMV(IND,1:NFLEVG,YT0%MU)   
        ENDIF 
       
        IF (YT1%MV /= NUNDEFLD) THEN              
          GMVT1(JPROMA,1:NFLEVG,YT1%MV,JGPBLKS) = &
           & ZGT1GMV(IND,1:NFLEVG,YT0%MV)   
        ENDIF 
        
        IF (YT1%MT /= NUNDEFLD) THEN   
          GMVT1(JPROMA,1:NFLEVG,YT1%MT,JGPBLKS)= &
           & ZGT1GMV(IND,1:NFLEVG,YT0%MT)      
        ENDIF 
          
        IF (YT1%MSPD /= NUNDEFLD) THEN                
          GMVT1(JPROMA,1:NFLEVG,YT1%MSPD,JGPBLKS) = &
           & ZGT1GMV(IND,1:NFLEVG,YT0%MSPD)    
        ENDIF 
       
        IF (YT1%MSVD /= NUNDEFLD) THEN          
          GMVT1(JPROMA,1:NFLEVG,YT1%MSVD,JGPBLKS) = &
           & ZGT1GMV(IND,1:NFLEVG,YT0%MSVD)    
        ENDIF 
       
!        IF (YT1%MVOR /= NUNDEFLD) THEN       
!          GMVT1(JPROMA,1:NFLEVG,YT1%MVOR,JGPBLKS) = &
!           & ZGT1GMV(IND,1:NFLEVG,YT0%MVOR)   
!        ENDIF 
       
!        IF (YT1%MDIV /= NUNDEFLD) THEN          
!          GMVT1(JPROMA,1:NFLEVG,YT1%MDIV,JGPBLKS)= &
!           & ZGT1GMV(IND,1:NFLEVG,YT0%MDIV)         
!        ENDIF 
       
! remplissage pour les champs GMVT1S       
        IF (YT1%MSP /= NUNDEFLD) THEN         
          GMVT1S(JPROMA,YT1%MSP,JGPBLKS)=  &
           & ZGT1GMVS(IND,YT0%MSP)   
        ENDIF 
                          
! remplissage pour les champs GFLT1                    
                
        ICPL=0 
        DO JFL=1,YGFL%NUMFLDS 
          IF (.NOT.(YGFLC(JFL)%NCOUPLING==0)) THEN 
            ICPL=ICPL+1 

            GFLT1(JPROMA,1:NFLEVG,YGFLC(JFL)%MP1,JGPBLKS)= &
             & ZGT1GFL(IND,1:NFLEVG,ICPL)   
          ENDIF 
        ENDDO          
      ENDIF 
    ENDIF 
  ENDDO 
ENDDO 

DEALLOCATE(ZGT1GMV)
DEALLOCATE(ZGT1GMVS)
DEALLOCATE(ZGT1GFL)

IF (LHOOK) CALL DR_HOOK('ECOUPL1AD',1,ZHOOK_HANDLE)
END SUBROUTINE ECOUPL1AD 
