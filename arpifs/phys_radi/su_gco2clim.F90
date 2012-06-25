!option! -Nv -NO                                            
#ifdef RS6K                                                 
@PROCESS NOOPTIMIZE                                         
#endif                                                      
!pgi$r opt=0                                                
SUBROUTINE SU_GCO2CLIM
                                                            
                                                            
!**   CARBON DIOXIDE FROM GEMS reana*              
                                                            
!     PURPOSE.                                              
!     --------                                              
                                                            
!**   INTERFACE.                                            
!     ----------                                            
!        CALL *SU_GCO2CLIM* FROM *SUECRAD*                   
                                                            
!        EXPLICIT ARGUMENTS :                               
!        --------------------                               
!     ==== INPUTS ===                                       
!     ==== OUTPUTS ===                                      
                                                            
!        IMPLICIT ARGUMENTS :   NONE                        
!        --------------------                               
                                                            
!     METHOD.                                               
!     -------                                               
                                                            
!     EXTERNALS.                                            
!     ----------                                            
                                                            
!          NONE                                             
                                                            
!     REFERENCE.                                            
!     ----------                                            
                                                            
!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION A
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F
                                                           
!     AUTHOR.                                               
!     -------                                               
!     J.-J. MORCRETTE  E.C.M.W.F.    20080423               
                                                            
!     MODIFICATIONS.                                        
!     --------------                                        
!        Same history as suecaesu                           
!        M.Hamrud      01-Oct-2003 CY28 Cleaning            
!     R. Elkhatib 12-10-2005 Split for faster and more robus
!     G.Mozdzynski March 2011 read constants from files
                                                            
!-----------------------------------------------------------
                                                            
USE PARKIND1  ,ONLY : JPRB, JPIM                  
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK                      
USE YOMCLIM   ,ONLY : RGHG1
USE YOMLUN    ,ONLY : RESERVE_LUN, FREE_LUN
USE YOMCT0    ,ONLY : NPROC
USE YOMMP     ,ONLY : MYPROC
USE MPL_MODULE,ONLY : MPL_BROADCAST
USE YOMTAG    ,ONLY : MTAGRAD

IMPLICIT NONE                                               

!     ------------------------------------------------------
                                                            
!*       0.1   ARGUMENTS.                                   
!              ----------                                   
! REAL(KIND=JPRB),INTENT(OUT) :: PCLCO2(64,91,12)             
                                                            
!     ------------------------------------------------------
                                                            
!*       0.2   LOCAL ARRAYS.                                
!              -------------                                
                                                            
! REAL(KIND=JPRB),SAVE :: ZGHG1(64,91,12)                     
                                                            
INTEGER(KIND=JPIM) :: IULTMP

LOGICAL,SAVE :: LLFIRSTCALL = .TRUE.                        
                                                            
REAL(KIND=JPRB) :: ZHOOK_HANDLE                             

#include "abor1.intfb.h"
                                                            
!     ------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU_GCO2CLIM',0,ZHOOK_HANDLE)        
                                                            
IF(LLFIRSTCALL) THEN                                        

  ALLOCATE(RGHG1(64,91,12))                                         

  IF( MYPROC==1 )THEN
    IULTMP = RESERVE_LUN()
    OPEN(IULTMP,FILE='GCO2CLIM',FORM="UNFORMATTED",ACTION="READ",ERR=1000)
    READ(IULTMP,ERR=1001) RGHG1
    CLOSE(IULTMP)
    CALL FREE_LUN(IULTMP)

  ENDIF
  IF( NPROC>1 )THEN
    CALL MPL_BROADCAST (RGHG1,MTAGRAD,1,CDSTRING='SU_GCO2CLIM:')
  ENDIF                                                            

ENDIF                                                       
                                                            
! PCLCO2(:,:,:)=ZGHG1(:,:,:)                                  
                                                            
!     ------------------------------------------------------
                                                            
LLFIRSTCALL = .FALSE.                                       
                                                            
IF (LHOOK) CALL DR_HOOK('SU_GCO2CLIM',1,ZHOOK_HANDLE)        
RETURN

1000 CONTINUE
CALL ABOR1("SU_GCO2CLIM:ERROR OPENING FILE GCO2CLIM")
1001 CONTINUE
CALL ABOR1("SU_GCO2CLIM:ERROR READING FILE GCO2CLIM")

END SUBROUTINE SU_GCO2CLIM
