SUBROUTINE SU_MCO2CLIM
                                                            
                                                            
!**   CARBON DIOXIDE FROM MACC 2003-2011 reana*              
                                                            
!     PURPOSE.                                              
!     --------                                              
                                                            
!**   INTERFACE.                                            
!     ----------                                            
!        CALL *SU_MCO2CLIM* FROM *SUECRAD*                   
                                                            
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
!     ABozzo Aug 2013 MACC reanalysis CO2 2003-2011
                                                            
!-----------------------------------------------------------
                                                            
USE PARKIND1  , ONLY : JPRB, JPIM
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMCLIM   , ONLY : RGHG1
USE YOMLUN    , ONLY : RESERVE_LUN, FREE_LUN
USE YOMMP0    , ONLY : MYPROC, NPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST
USE YOMTAG    , ONLY : MTAGRAD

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
                                                            
CHARACTER(LEN = 80) :: ZZZ
CHARACTER(LEN = 80) :: f1
REAL(KIND=JPRB) :: ZHOOK_HANDLE                             

#include "abor1.intfb.h"
                                                            
!     ------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU_MCO2CLIM',0,ZHOOK_HANDLE)        
                                                            
IF(LLFIRSTCALL) THEN                                        

  ALLOCATE(RGHG1(64,91,12))                                         

  IF( MYPROC==1 )THEN
    IULTMP = RESERVE_LUN()
    call getenv("DATA",ZZZ)
    if(ZZZ /= " ") then
      f1=Trim(ZZZ)//"/ifsdata/MCO2CLIM"
      write(0,*)'Reading ',f1
      OPEN(IULTMP,FILE=f1,FORM="UNFORMATTED",ACTION="READ",ERR=1000)
    else
      OPEN(IULTMP,FILE='MCO2CLIM',FORM="UNFORMATTED",ACTION="READ",ERR=1000)
    endif
    READ(IULTMP,ERR=1001) RGHG1
    CLOSE(IULTMP)
    CALL FREE_LUN(IULTMP)

  ENDIF
  IF( NPROC>1 )THEN
    CALL MPL_BROADCAST (RGHG1,MTAGRAD,1,CDSTRING='SU_MCO2CLIM:')
  ENDIF                                                            

ENDIF                                                       
                                                            
! PCLCO2(:,:,:)=ZGHG1(:,:,:)                                  
                                                            
!     ------------------------------------------------------
                                                            
LLFIRSTCALL = .FALSE.                                       
                                                            
IF (LHOOK) CALL DR_HOOK('SU_MCO2CLIM',1,ZHOOK_HANDLE)        
RETURN

1000 CONTINUE
CALL ABOR1("SU_MCO2CLIM:ERROR OPENING FILE MCO2CLIM")
1001 CONTINUE
CALL ABOR1("SU_MCO2CLIM:ERROR READING FILE MCO2CLIM")

END SUBROUTINE SU_MCO2CLIM
