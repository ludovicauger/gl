SUBROUTINE SMOS_SCREEN (KSTART,KEND,KPROMA,KLEVS, &    ! in    : dimensions  
                       &  yd_smos_phys, yd_smos_tb)    ! in/out: 2d/3d fields, fw TB
!
!**** Observation operator (land emission model) for passive microwave TB modelling 
!     low-frequencies (<20 GHz)
!     
!
!     J. Munoz Sabater   ECMWF    Oct 2009
!
!
!     SMOS_SCREEN is called from CALLPAR (ifs/phys_ec/)
!
!     Modifications:
!          Oct-2010   Joaquin Munoz Sabater   angular dimension added
!          Nov-2012   Joaquin Munoz Sabater   Adapt to use only one namelist for obs config
!         
!**** MODULES
!
!* KIND     
 USE PARKIND1, ONLY: JPIM, JPRB
 USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
 USE YOMSMOS , ONLY: NPOL_MAX, NANG_MAX, SMOS_PHYS_TYPE, SMOS_TB_TYPE, &
                   & SMOS_ACTIVE, SMOS_ACTIVE_SEA, SMOS_NO_OBS,&
                   & SMOS_OBS_TB, SMOS_USE, SMOS_SEA, SMOS_SNOW

 IMPLICIT NONE
          
!* Common variables
 INTEGER (KIND=JPIM)  , INTENT (IN)    :: KSTART, KEND, KPROMA, KLEVS

 TYPE (SMOS_PHYS_TYPE), INTENT (INOUT) :: YD_SMOS_PHYS (KPROMA)
 TYPE (SMOS_TB_TYPE)  , INTENT (INOUT) :: YD_SMOS_TB   (KPROMA)

! Local variables
 INTEGER (KIND=JPIM) :: I
 INTEGER (KIND=JPIM) :: IPOL, IANG
 LOGICAL             :: LLSMOS_OBSOP

! adjustment variables
 REAL (KIND=JPRB) :: ZHOOK_HANDLE

!* INTERFACES
#include "smos_obsop.intfb.h"


 IF (LHOOK) CALL DR_HOOK ('SMOS_SCREEN',0,ZHOOK_HANDLE)
  

 DO IPOL = 0, NPOL_MAX-1 
    
  DO IANG = 1, NANG_MAX 

   DO I = KSTART, KEND
     !* Skip grid points that are not related to an observation
     IF ( BTEST( YD_SMOS_TB (I) % SCREEN (IPOL,IANG), SMOS_NO_OBS ) ) CYCLE
     
     !* TB limits
     IF (YD_SMOS_TB (I) % OBS (IPOL,IANG) < 50.0_JPRB .OR. YD_SMOS_TB (I) % OBS (IPOL,IANG) > 340.0_JPRB) &
       & YD_SMOS_TB (I) % SCREEN(IPOL,IANG) = IBSET (YD_SMOS_TB (I) % SCREEN(IPOL,IANG), SMOS_OBS_TB)
     
     !* Check for sea or lake points (just for information)
     IF (YD_SMOS_PHYS (I) % LSM < 0.5_JPRB) &
       & YD_SMOS_TB (I) % SCREEN (IPOL,IANG) = IBSET (YD_SMOS_TB (I) % SCREEN(IPOL,IANG), SMOS_SEA)
     
     !* Check for snow forecasted pixels (reject if > 1 cm of snow) 
     IF (YD_SMOS_PHYS (I) % SNDP > 0.01_JPRB) &
       & YD_SMOS_TB (I) % SCREEN (IPOL,IANG) = IBSET (YD_SMOS_TB (I) % SCREEN(IPOL,IANG), SMOS_SNOW)

     !* Check for frozen soil (reject if t2m > 0 degrees)
     IF (YD_SMOS_PHYS (I) % T2M < 273.0_JPRB) &
       & YD_SMOS_TB (I) % SCREEN (IPOL,IANG) = IBSET (YD_SMOS_TB (I) % SCREEN(IPOL,IANG), SMOS_SNOW)

     !* Set active flag    
     IF (YD_SMOS_TB (I) % SCREEN (IPOL,IANG) == 0) &
       & YD_SMOS_TB (I) % SCREEN (IPOL,IANG) = IBSET (YD_SMOS_TB (I) % SCREEN(IPOL,IANG), SMOS_USE)
     
     ! All other possible rejections here
     
   ENDDO ! ipol-loop
   
  ENDDO ! iang_loop

 ENDDO  ! i-loop
 
 DO IPOL = 0, NPOL_MAX-1
  
  DO IANG = 1, NANG_MAX

    LLSMOS_OBSOP=.FALSE.

    DO I = KSTART,KEND

     IF (.NOT.LLSMOS_OBSOP) THEN
        IF  (( YD_SMOS_TB (I) % SCREEN (IPOL,IANG) == SMOS_ACTIVE ) .OR. &
           & ( YD_SMOS_TB (I) % SCREEN (IPOL,IANG) == SMOS_ACTIVE_SEA )) THEN

                LLSMOS_OBSOP=.TRUE.
                !* Call forward operator
                CALL SMOS_OBSOP (KSTART, KEND, KPROMA, KLEVS, IPOL, IANG, YD_SMOS_PHYS, YD_SMOS_TB)
                EXIT

        ENDIF
     ENDIF

    ENDDO ! kstart, kend
  ENDDO ! iang_loop

 ENDDO ! ipol-loop          
 
 IF (LHOOK) CALL DR_HOOK ('SMOS_SCREEN',1,ZHOOK_HANDLE)        
    
END SUBROUTINE SMOS_SCREEN
