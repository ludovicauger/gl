SUBROUTINE ECOUPL1 
!**** *ECOUPL1* - Control routine for t1 coupling (caller of elscot1) 
!     Purpose.   Calls t1 coupling  
!     -------- 
!**   Interface. 
!     ---------- 
!        *CALL* *ECOUPL1 () 
!     Author. 
!     ------- 
!       G. Radnoti 
!     Modifications. 
!      G. Radnoti 19-11-01: bug correction: mandatory argument kptrgp 
!      P.Smolikova 02-09-30 : interface to SC2CGAP for d4 in NH 
!      P. Termonia 03-04-03: implement Radnoti's new coupling design 
!        A. Bogatchev : 03-05-01 B-level - no modification 
!      R. Brozkova 03-05-17: implement coupling of GPUA arrays 
!      C. Moussy   03-10-01:  allocation ZGT1GMV, ZGT1GMVS, ZGT1GFL, and 
!                            fill with GMVT1, GMVST1, GFLT1
!      R. Brozkova 05-07-20: implement coupling of "X" divergence term 
!     -------------- 
!        Original : 01-03-12 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMDIM   , ONLY :  NFLEVG,NGPBLKS, NPROMA, NDLUXG, &
 & NDGUXG, NUNDEFLD   
USE YEMDIM   , ONLY : NBZONL,NBZONG 
USE YEMDYN   , ONLY : NDIMCPL
USE YEMGT3B   , ONLY : GMGT3, EALFAGT3,NEDLST,NLATGPP,NLONGPP 
USE YOM_YGFL , ONLY : YGFL     ,YGFLC 
USE YOMGFL   , ONLY : GFL, GFLT1 
USE YOMGMV   , ONLY : GMVT1,GMVT1S, YT1 , YT0 
 
IMPLICIT NONE 
 
! Local variables 
INTEGER(KIND=JPIM) :: JGPBLKS, JPROMA,ILATG,ILONG,IND,ICPL,JFL 
             
REAL(KIND=JPRB), ALLOCATABLE ::   ZGT1GMV(:,:,:),ZGT1GMVS(:,:),ZGT1GFL(:,:,:) 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "elscot1.intfb.h"
 
IF (LHOOK) CALL DR_HOOK('ECOUPL1',0,ZHOOK_HANDLE)
ALLOCATE(ZGT1GMV(NEDLST,NFLEVG,YT0%NDIM)) 
ALLOCATE(ZGT1GMVS(NEDLST,YT0%NDIMS)) 
ALLOCATE(ZGT1GFL(NEDLST,NFLEVG,NDIMCPL)) 
 
! initialization by a large negative number         
ZGT1GMV(1:NEDLST,1:NFLEVG,1:YT0%NDIM)=-9999     
ZGT1GMVS(1:NEDLST,1:YT0%NDIMS)=-9999
ZGT1GFL(1:NEDLST,1:NFLEVG,1:NDIMCPL)=-9999  
      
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
          ZGT1GMV(IND,1:NFLEVG,YT0%MU)= &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MU,JGPBLKS)     
        ENDIF
               
        IF (YT1%MV /= NUNDEFLD) THEN   
          ZGT1GMV(IND,1:NFLEVG,YT0%MV)= &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MV,JGPBLKS)    
        ENDIF 
        
        IF (YT1%MT /= NUNDEFLD) THEN   
          ZGT1GMV(IND,1:NFLEVG,YT0%MT)= &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MT,JGPBLKS)       
        ENDIF 
          
        IF (YT1%MSPD /= NUNDEFLD) THEN       
          ZGT1GMV(IND,1:NFLEVG,YT0%MSPD)= &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MSPD,JGPBLKS)     
        ENDIF 
       
        IF (YT1%MSVD /= NUNDEFLD) THEN   
          ZGT1GMV(IND,1:NFLEVG,YT0%MSVD)= &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MSVD,JGPBLKS)      
        ENDIF 
       
        IF (YT1%MNHX /= NUNDEFLD) THEN   
          ZGT1GMV(IND,1:NFLEVG,YT0%MNHX)= &
           & GMVT1(JPROMA,1:NFLEVG,YT1%MNHX,JGPBLKS)      
        ENDIF 
!              IF (YT1%MVOR.NE.NUNDEFLD) THEN   
!            ZGT1GMV(IND,1:NFLEVG,YT0%MVOR)=& 
!              &  GMVT1(JPROMA,1:NFLEVG,YT1%MVOR,JGPBLKS)   
!              ENDIF 
       
!              IF (YT1%MDIV.NE.NUNDEFLD) THEN   
!            ZGT1GMV(IND,1:NFLEVG,YT0%MDIV)=& 
!              &  GMVT1(JPROMA,1:NFLEVG,YT1%MDIV,JGPBLKS)       
!              ENDIF 
       
! remplissage pour les champs GMVT1S       
        IF (YT1%MSP /= NUNDEFLD) THEN   
          ZGT1GMVS(IND,YT0%MSP)= &
           & GMVT1S(JPROMA,YT1%MSP,JGPBLKS)     
        ENDIF 
     
! remplissage pour les champs GFLT1                    
                
        ICPL=0 
        DO JFL=1,YGFL%NUMFLDS 
          IF (YGFLC(JFL)%NCOUPLING==1) THEN 
            ICPL=ICPL+1 
            ZGT1GFL(IND,1:NFLEVG,ICPL)= &
             & GFLT1(JPROMA,1:NFLEVG,YGFLC(JFL)%MP1,JGPBLKS)   
          ELSEIF (YGFLC(JFL)%NCOUPLING==-1) THEN
            ICPL=ICPL+1
            ZGT1GFL(IND,1:NFLEVG,ICPL)=YGFLC(JFL)%REFVALC
          ENDIF 
        ENDDO          
                 
      ENDIF 
    ENDIF 
  ENDDO 
ENDDO 
 
CALL ELSCOT1(GMGT3,EALFAGT3,ZGT1GMV,ZGT1GMVS,ZGT1GFL) 
 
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

        IF (YT1%MNHX /= NUNDEFLD) THEN          
          GMVT1(JPROMA,1:NFLEVG,YT1%MNHX,JGPBLKS) = &
           & ZGT1GMV(IND,1:NFLEVG,YT0%MNHX)    
        ENDIF 
!ab             no coupling of VOR and DIV here
!ab              IF (YT1%MVOR.NE.NUNDEFLD) THEN       
!ab            GMVT1(JPROMA,1:NFLEVG,YT1%MVOR,JGPBLKS) =& 
!ab            &   ZGT1GMV(IND,1:NFLEVG,YT0%MVOR) 
!ab              ENDIF 
       
!ab              IF (YT1%MDIV.NE.NUNDEFLD) THEN          
!ab            GMVT1(JPROMA,1:NFLEVG,YT1%MDIV,JGPBLKS)=& 
!ab            & ZGT1GMV(IND,1:NFLEVG,YT0%MDIV)       
!ab              ENDIF 
       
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

! "time stepping" pour les champs GFL point de grille couples.
! correction de bug pour LGPQ (decembre 2003). A deplacer peut etre par la suite! en deplacant tout l'appel au couplage (cf idee de Karim)
DO JFL=1,YGFL%NUMFLDS
  IF(YGFLC(JFL)%LGP.AND.YGFLC(JFL)%LT1) THEN
    IF (.NOT.(YGFLC(JFL)%NCOUPLING==0)) THEN
      GFL(:,:,YGFLC(JFL)%MP,:) = GFLT1(:,:,YGFLC(JFL)%MP1,:)
    ENDIF
  ENDIF
ENDDO


IF (LHOOK) CALL DR_HOOK('ECOUPL1',1,ZHOOK_HANDLE)
END SUBROUTINE ECOUPL1 
