SUBROUTINE ELSWA3 
 
!**** ELSWA3 
!     ------- 
 
!     Purpose. Tranferrring the spectral state variable to an array 
!     -------- holding the grid-point E+I area of all type 0 variables 
!              splitted in packets suitable for scan2m scanning 
!              and holding <eta star> as spectral coefficients in case 
!              radiative upper boundary condition on departure from 
!              coupling files is active. 
 
!**   Interface. 
!     ---------- 
 
!        Explicit arguments : 
!        -------------------- 
!               None. 
 
!        Implicit arguments :  Dimensions, I/O parameters, scanning parameters 
!        --------------------  many control varaibles 
 
!     Method. 
!     -------  This subroutine is based on 
!             - a part of STEPO (corresponding to a monotask run of elinv) 
!             - a part of SCAN2MSM, corresponding to a monotask run 
!               of allocation, Fourier data reading and inverse transformation 
!               to state variable GT0, with configuration 'A' and all 
!               derivatives required for a normal timestep of direct model 
 
!     Externals. 
!     ---------- 

!               ETRANSINVH        - inverse Fourier tranform 
!               EPAK3W            - selection and transfer of E+I area of domain 
 
!       NOTE : THIS VERSION IGNORES THE I/O SCHEMES ON FOURIER DATA 
!              This option can be restored by copying the relevant lines 
!              from STEPO and SCAN2MSM when they are activated in Aladin 
 
!     Reference. 
!     ---------- 
!        Arpege/Aladin documentation and also documentation of Arepeg/IFS 
 
!     Author. 
!     ------- 
!        Alain Joly, CNRM/GMAP 
 
!     Modifications. 
!     -------------- 
!        2/10/92, original no-I/O version 
!        Modified 95-06-04 :  F90-LD 
!        Modified 96-05-22 : V.I. & L.D. clean coupling 
!        Modilied 96-06-04 : L.D. -> AL06 
!        Modified 97-04-04 : Maria S. (AL06/canari) 
!        Modified 98-06-15 : P. Le Moigne (AL09, add pointers for ozone) 
!        Modified 99-03-31 : R. El Khatib NRUBC=2, cleanups. 
!        Modified 99-11-09 : P. Le Moigne ZGT0F layout. 
!        Modified 99-11-21 : G. Radnoti no use of NSLBCT if LMESSP 
!        Modified 00-04-05 : C. Soci add call of ERDLSGRAD 
!        Modified 00-11-14 : C. Fischer remove LIO features 
!                 01-03-19 : G. Radnoti: significant rewriting 
!                            to be package-conform: filling GT3BUF done below 
!                            the package (true passed to etransinvh means that), 
!                            after that only RUBC business + ERDLSGRAD 
!        R. El Khatib : 01-12-06 Cleaning sm variables                            
!        Modified 02-03-22 : A. Bogatchev: remove reference for NFFTCR,NUBLITB, 
!                            NUBLITD,NSLBR 
!        Modified 02-09-30 : P. Smolikova - interface to SC2CGAP for d4 in NH 
!        Modified 03-04-03 : P. Termonia: implement Radnoti's new coupling design  
!        Modified 03-05-07 : R. Brozkova: read upper air grid-point buffer 
!        Modified 03-10-01 : C. Moussy  :  allocation of ZGT3GMV, ZGT3GMVS, ZGT3GFL
!                            and fill them with GMV, GMVS,GFL
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 07-07-04 : R. Radu : optional spectral coupling
!     ------------------------------------------------------------------ 
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 
USE YOMLUN   , ONLY : NULOUT 
USE YOMDIM   , ONLY : NFLEVG ,NPROMA   ,NGPBLKS,     &
 & NDLUXG, NDGUXG  ,NSPEC2, NS3D  ,NFD2D  ,NFLEVL    
USE YEMDIM   , ONLY : NBZONL, NBZONG 
USE YOMCT0   , ONLY : NCONF    
USE YEMGT3B  , ONLY : NEDLST, NLATGPP, NLONGPP 
USE YOMDYN   , ONLY : NRUBC 
USE YEMDYN   , ONLY : NDIMCPL 
USE YEMCT0   , ONLY : LRDLSG, LESPCPL
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOM_YGFL , ONLY : YGFL     ,YGFLC 
USE YOMGFL   , ONLY : GFL 
USE YOMGMV   , ONLY : GMV,GMVS, YT0 
 
!     ------------------------------------------------------------------ 
 
IMPLICIT NONE 

INTEGER(KIND=JPIM) ::  IFLD, JF, JLEV, JS
 
INTEGER(KIND=JPIM) ::  ICPL, IND, JPROMA, JGPBLKS, ILONG, ILATG,JFL  

REAL(KIND=JPRB), ALLOCATABLE ::   ZGT3GMV(:,:,:),ZGT3GMVS(:,:),ZGT3GFL(:,:,:) 
REAL(KIND=JPRB), ALLOCATABLE ::   ZSP3(:,:)
 
CHARACTER (LEN = 9) ::  CLCONF 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------ 

#include "abor1.intfb.h"
#include "epak3w.intfb.h"
#include "erdlsgrad.intfb.h"
#include "etransinvh.intfb.h"
#include "epak3wsp.intfb.h"
 
!     ------------------------------------------------------------------ 
IF (LHOOK) CALL DR_HOOK('ELSWA3',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------ 
 
!     0.     GREETINGS PRINTS OUT 
!            -------------------- 
 
WRITE (NULOUT,*) ' ' 
WRITE (NULOUT,*) ' == ELSWA3 == ARPEGE ALADIN COUPLING SET-UP' 
WRITE (NULOUT,*) ' ' 
WRITE (NULOUT,*) ' ' 
 
!     1.     GENERAL SETUP 
!            ------------- 
CLCONF='0AA000000' 
 
CALL ETRANSINVH(CLCONF) 
 
IF (NRUBC > 0) THEN 
  CALL ABOR1('ELSWA3: NRUBC >0  not implemented ')  
ENDIF 
    
ALLOCATE(ZGT3GMV(NEDLST,NFLEVG,YT0%NDIM)) 
ALLOCATE(ZGT3GMVS(NEDLST,YT0%NDIMS)) 
ALLOCATE(ZGT3GFL(NEDLST,NFLEVG,NDIMCPL)) 
IF (LESPCPL) ALLOCATE(ZSP3(NSPEC2,NS3D*NFLEVL+NFD2D))
 
IND=0 
DO JGPBLKS=1,NGPBLKS 
  DO JPROMA=1,NPROMA 
    IF (NLATGPP(JPROMA,JGPBLKS) > 0) THEN 
      ILATG=NLATGPP(JPROMA,JGPBLKS) 
      ILONG=NLONGPP(JPROMA,JGPBLKS) 
      IF (ILONG <= NBZONL.OR.ILONG > NDLUXG-NBZONL &
         & .OR.ILATG <= NBZONG.OR.ILATG > NDGUXG-NBZONG) THEN   
        IND=IND+1 
        ZGT3GMV(IND,1:NFLEVG,1:YT0%NDIM)= &
         & GMV(JPROMA,1:NFLEVG,1:YT0%NDIM,JGPBLKS)     
        ZGT3GMVS(IND,1:YT0%NDIMS)=GMVS(JPROMA,1:YT0%NDIMS,JGPBLKS) 
        ICPL=0 
        DO JFL=1,YGFL%NUMFLDS 
          IF (YGFLC(JFL)%NCOUPLING==1) THEN 
          ! if we couple in a normal way
            ICPL=ICPL+1 
            ZGT3GFL(IND,1:NFLEVG,ICPL)= &
             & GFL(JPROMA,1:NFLEVG,YGFLC(JFL)%MP,JGPBLKS)   
          ELSEIF (YGFLC(JFL)%NCOUPLING==-1) THEN
          ! or if we couple with a refence value for coupling
            ICPL=ICPL+1
            ZGT3GFL(IND,1:NFLEVG,ICPL)=YGFLC(JFL)%REFVALC
          ENDIF 
        ENDDO 
      ENDIF 
    ENDIF 
  ENDDO 
ENDDO 
CALL EPAK3W(ZGT3GMV,ZGT3GMVS,ZGT3GFL) 

! Spectral Nudging
IF (LESPCPL) THEN
  ! copy the content of SPA3 and Ps from SPA2 into ZSP3
  IFLD=0
  DO JF=1,NS3D
    DO JLEV=1,NFLEVL
      IFLD=IFLD+1
      DO JS=1,NSPEC2
        ZSP3(JS,IFLD)=SPA3(JLEV,JS,JF)
      ENDDO
    ENDDO
  ENDDO
  DO JF=1,NFD2D
    IFLD=IFLD+1
    DO JS=1,NSPEC2
      ZSP3(JS,IFLD)=SPA2(JS,JF)
    ENDDO
  ENDDO

  CALL EPAK3WSP(ZSP3,NSPEC2,IFLD)

  DEALLOCATE(ZSP3)
ENDIF

DEALLOCATE(ZGT3GFL)
DEALLOCATE(ZGT3GMV) 
DEALLOCATE(ZGT3GMVS)  
 
IF (LRDLSG .AND. NCONF==1) THEN 
  CALL ERDLSGRAD 
ENDIF 
 
!     4.     COMPUTATION OF SPECTRAL GEOPOTENTIAL ON TOP OF ATMOSPHERE 
!            --------------------------------------------------------- 
 
IF (NRUBC == 2) THEN  
  CALL ABOR1('ELSWA3: NRUBC=2  not implemented ')  
ENDIF 
 
!--------------------------------------------------------------------- 
 
IF (LHOOK) CALL DR_HOOK('ELSWA3',1,ZHOOK_HANDLE)
END SUBROUTINE ELSWA3 
