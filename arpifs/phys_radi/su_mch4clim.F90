SUBROUTINE SU_MCH4CLIM
                                                            
                                                            
!**   METHANE FROM MACC 2003-2011 reana*              
                                                            
!     PURPOSE.                                              
!     --------                                              
                                                            
!**   INTERFACE.                                            
!     ----------                                            
!        CALL *SU_MCH4CLIM* FROM *SUECRAD*                   
                                                            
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
!     ABozzo Aug 2013 MACC reanalysis CH4 2003-2010
                                                            
!-----------------------------------------------------------
                                                            
USE PARKIND1  , ONLY : JPRB, JPIM
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMCLIM   , ONLY : RGHG2
USE YOMLUN    , ONLY : RESERVE_LUN, FREE_LUN
USE YOMMP0    , ONLY : MYPROC, NPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST
USE YOMTAG    , ONLY : MTAGRAD

IMPLICIT NONE                                               

!     ------------------------------------------------------
                                                            
!*       0.1   ARGUMENTS.                                   
!              ----------                                   

                                                            
!     ------------------------------------------------------
                                                            
!*       0.2   LOCAL ARRAYS.                                
!              -------------                                
                                                            

                                                            
INTEGER(KIND=JPIM) :: IULTMP

LOGICAL,SAVE :: LLFIRSTCALL = .TRUE.                        
                                                            
CHARACTER(LEN = 80) :: ZZZ
CHARACTER(LEN = 80) :: f1
REAL(KIND=JPRB) :: ZHOOK_HANDLE                             

#include "abor1.intfb.h"
                                                            
!     ------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU_MCH4CLIM',0,ZHOOK_HANDLE)        
                                                            
IF(LLFIRSTCALL) THEN                                        

  ALLOCATE(RGHG2(64,91,12))                                         

  IF( MYPROC==1 )THEN
    IULTMP = RESERVE_LUN()
    call getenv("DATA",ZZZ)
    if(ZZZ /= " ") then
      f1=Trim(ZZZ)//"/ifsdata/MCH4CLIM"
      write(0,*)'Reading ',f1
      OPEN(IULTMP,FILE=f1,FORM="UNFORMATTED",ACTION="READ",ERR=1000)
    else
      OPEN(IULTMP,FILE='MCH4CLIM',FORM="UNFORMATTED",ACTION="READ",ERR=1000)
    endif
    READ(IULTMP,ERR=1001) RGHG2
    CLOSE(IULTMP)
    CALL FREE_LUN(IULTMP)

  ENDIF
  IF( NPROC>1 )THEN
    CALL MPL_BROADCAST (RGHG2,MTAGRAD,1,CDSTRING='SU_MCH4CLIM:')
  ENDIF                                                            

ENDIF                                                       
                                                            

                                                            
!     ------------------------------------------------------
                                                            
LLFIRSTCALL = .FALSE.                                       
                                                            
IF (LHOOK) CALL DR_HOOK('SU_MCH4CLIM',1,ZHOOK_HANDLE)        
RETURN

1000 CONTINUE
CALL ABOR1("SU_MCH4CLIM:ERROR OPENING FILE MCH4CLIM")
1001 CONTINUE
CALL ABOR1("SU_MCH4CLIM:ERROR READING FILE MCH4CLIM")

END SUBROUTINE SU_MCH4CLIM
