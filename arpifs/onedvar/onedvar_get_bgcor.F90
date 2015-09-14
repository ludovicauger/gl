SUBROUTINE ONEDVAR_GET_BGCOR(YDDIMV,KNPROC, KMYPROC, KERROR, KFILE_ID)
    
!**** Read background error correlation matrices for T, and q from files for 
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Check files
!     2. Read files

!     ONEDVAR_GET_BGCOR is called from RTSETUP

!     Modifications:


!**** Modules

!* kind     
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  , ONLY: JPIM, JPRB
USE YOMHOOK   , ONLY: LHOOK, DR_HOOK

!* ifs
USE YOMONEDVAR, ONLY: RCOR_T, RCOR_Q
   
IMPLICIT NONE      

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER (KIND=JPIM), INTENT ( IN) :: KMYPROC
INTEGER (KIND=JPIM), INTENT ( IN) :: KNPROC
INTEGER (KIND=JPIM), INTENT ( IN) :: KFILE_ID
INTEGER (KIND=JPIM), INTENT (OUT) :: KERROR

INTEGER (KIND=JPIM) :: ILEV, I_LEV, J_LEV, I_DUM, J_DUM
LOGICAL             :: LLEXISTENCE
REAL (KIND=JPRB)    :: ZHOOK_HANDLE
CHARACTER (LEN=2)   :: CLFLEVG

#include "abor1.intfb.h"  

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_GET_BGCOR',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)

!if (kmyproc == kioproc ) then
    ALLOCATE (RCOR_T (NFLEVG,NFLEVG))
    ALLOCATE (RCOR_Q (NFLEVG,NFLEVG))

    WRITE (CLFLEVG, "(i2)") NFLEVG
   
    KERROR = 0

    RCOR_T (:,:) = 0.0_JPRB
    RCOR_Q (:,:) = 0.0_JPRB
   
!* read BG-error correlations
    INQUIRE (FILE = 'cor_t_norm' // CLFLEVG // '.dat', EXIST = LLEXISTENCE)
    IF (.NOT. LLEXISTENCE) THEN 
       CALL ABOR1 ('ONEDVAR_GET_BGCOR: T - BG-error correlation file not found.')
       KERROR = 1
    ELSE
       OPEN (KFILE_ID, FILE = 'cor_t_norm' // CLFLEVG // '.dat', FORM = 'formatted')
       READ (KFILE_ID,*) ILEV
       IF (ILEV /= NFLEVG) THEN 
           CALL ABOR1 ('ONEDVAR_GET_BGCOR: T - BG-error No. of levels wrong.')
           KERROR = 1
       ELSE 
           DO I_LEV = 1, NFLEVG
              DO J_LEV = 1, NFLEVG
                 READ (KFILE_ID,*) I_DUM, J_DUM, RCOR_T (I_LEV,J_LEV)
              ENDDO
           ENDDO
       ENDIF
       CLOSE (KFILE_ID)
    ENDIF

    INQUIRE (FILE = 'cor_q_norm' // CLFLEVG // '.dat', EXIST = LLEXISTENCE)
    IF (.NOT. LLEXISTENCE) THEN 
       CALL ABOR1 ('ONEDVAR_GET_BGCOR: Q - BG-error correlation file not found.')
       KERROR = 1
    ELSE
       OPEN (KFILE_ID, FILE = 'cor_q_norm' // CLFLEVG // '.dat', FORM = 'formatted')
       READ (KFILE_ID,*) ILEV
       IF (ILEV /= NFLEVG) THEN 
           CALL ABOR1 ('ONEDVAR_GET_BGCOR: Q - BG-error No. of levels wrong.')
           KERROR = 1
       ELSE 
           DO I_LEV = 1, NFLEVG
              DO J_LEV = 1, NFLEVG
                 READ (KFILE_ID,*) I_DUM, J_DUM, RCOR_Q (I_LEV,J_LEV)
              ENDDO
           ENDDO
       ENDIF
       CLOSE (KFILE_ID)
    ENDIF
!endif

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('ONEDVAR_GET_BGCOR',1,ZHOOK_HANDLE)
END SUBROUTINE ONEDVAR_GET_BGCOR
