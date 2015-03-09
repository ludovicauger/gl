SUBROUTINE SU_GCH4CLIM
                                                            
                                                            
!**   METHANE CLIMATOLOGY FROM GEMS-reana         
                                                            
!     PURPOSE.                                              
!     --------                                              
                                                            
!**   INTERFACE.                                            
!     ----------                                            
!        CALL *SU_GCH4CLIM* FROM *SUECRAD*                   
                                                            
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
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!-----------------------------------------------------------
                                                            
USE PARKIND1  , ONLY : JPRB , JPIM
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMCLIM   , ONLY : RGHG2
USE YOMLUN    , ONLY : RESERVE_LUN, FREE_LUN
USE YOMMP0    , ONLY : NPROC, MYPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST
USE YOMTAG    , ONLY : MTAGRAD

IMPLICIT NONE                                               
                                                            
!     ------------------------------------------------------
                                                            
!*       0.1   ARGUMENTS.                                   
!              ----------                                   
! REAL(KIND=JPRB),INTENT(OUT) :: PCLCH4(64,91,12)             

!     ------------------------------------------------------
                                                            
!*       0.2   LOCAL ARRAYS.                                
!              -------------                                
                                                            
! REAL(KIND=JPRB),SAVE :: ZGHG2(64,91,12)                     
                                                            
INTEGER(KIND=JPIM) :: IULTMP

LOGICAL,SAVE :: LLFIRSTCALL = .TRUE.                        

CHARACTER(LEN = 80) :: ZZZ
CHARACTER(LEN = 80) :: f1
REAL(KIND=JPRB) :: ZHOOK_HANDLE                             

#include "abor1.intfb.h"
                                                            
!     ------------------------------------------------------
                                                            
IF (LHOOK) CALL DR_HOOK('SU_GCH4CLIM',0,ZHOOK_HANDLE)        
                                                            
IF(LLFIRSTCALL) THEN                                        
                                                            
  ALLOCATE(RGHG2(64,91,12))

  IF( MYPROC==1 )THEN
    IULTMP = RESERVE_LUN()
    call getenv("DATA",ZZZ)
    if(ZZZ /= " ") then
      f1=Trim(ZZZ)//"/ifsdata/GCH4CLIM"
      write(0,*)'Reading ',f1
      OPEN(IULTMP,FILE=f1,FORM="UNFORMATTED",ACTION="READ",ERR=1000)
    else
      OPEN(IULTMP,FILE='GCH4CLIM',FORM="UNFORMATTED",ACTION="READ",ERR=1000)
    endif
    READ(IULTMP,ERR=1001) RGHG2
    CLOSE(IULTMP)
    CALL FREE_LUN(IULTMP)

  ENDIF
  IF( NPROC>1 )THEN
    CALL MPL_BROADCAST (RGHG2,MTAGRAD,1,CDSTRING='SU_GCH4CLIM:')
  ENDIF

ENDIF                                                       
                                                            
! PCLCH4(:,:,:)=ZGHG2(:,:,:)                                  
                                                            
!     ------------------------------------------------------
                                                            
LLFIRSTCALL = .FALSE.                                       
                                                            
IF (LHOOK) CALL DR_HOOK('SU_GCH4CLIM',1,ZHOOK_HANDLE)        
RETURN

1000 CONTINUE
CALL ABOR1("SU_GCH4CLIM:ERROR OPENING FILE GCH4CLIM")
1001 CONTINUE
CALL ABOR1("SU_GCH4CLIM:ERROR READING FILE GCH4CLIM")

END SUBROUTINE SU_GCH4CLIM
