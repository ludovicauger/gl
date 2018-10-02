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
!      F. Vana  05-Mar-2015  Support for single precision
!-----------------------------------------------------------
                                                            
USE PARKIND1  , ONLY : JPRD, JPRB , JPIM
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
REAL(KIND=JPRD),ALLOCATABLE :: ZGHG2_D(:,:,:)                     
                                                            
INTEGER(KIND=JPIM) :: IULTMP

LOGICAL,SAVE :: LLFIRSTCALL = .TRUE.                        

CHARACTER(LEN = 256) :: CLZZZ
CHARACTER(LEN = 256) :: CLF1
REAL(KIND=JPRB) :: ZHOOK_HANDLE                             

#include "abor1.intfb.h"
                                                            
!     ------------------------------------------------------
                                                            
IF (LHOOK) CALL DR_HOOK('SU_GCH4CLIM',0,ZHOOK_HANDLE)        
                                                            
IF(LLFIRSTCALL) THEN                                        
                                                            
  ALLOCATE(RGHG2(64,91,12))

  IF( MYPROC==1 )THEN
    ALLOCATE(ZGHG2_D(64,91,12))
    IULTMP = RESERVE_LUN()
    CALL GETENV("DATA",CLZZZ)
    IF(CLZZZ /= " ") THEN
      CLF1=TRIM(CLZZZ)//"/ifsdata/GCH4CLIM"
      WRITE(0,*)'Reading ',TRIM(CLF1)
#ifdef LITTLE_ENDIAN
      OPEN(IULTMP,FILE=CLF1,FORM="UNFORMATTED",ACTION="READ",ERR=1000,CONVERT='BIG_ENDIAN')
#else
      OPEN(IULTMP,FILE=CLF1,FORM="UNFORMATTED",ACTION="READ",ERR=1000)
#endif
    ELSE
#ifdef LITTLE_ENDIAN
      OPEN(IULTMP,FILE='GCH4CLIM',FORM="UNFORMATTED",ACTION="READ",ERR=1000,CONVERT='BIG_ENDIAN')
#else
      OPEN(IULTMP,FILE='GCH4CLIM',FORM="UNFORMATTED",ACTION="READ",ERR=1000)
#endif
    ENDIF
    READ(IULTMP,ERR=1001) ZGHG2_D
    CLOSE(IULTMP)
    CALL FREE_LUN(IULTMP)
    RGHG2 = REAL(ZGHG2_D,JPRB)
    DEALLOCATE(ZGHG2_D)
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
