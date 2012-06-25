!     #############################
      SUBROUTINE AVERAGE_DIAG_MISC_ISBA_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
!
!
!!****  *AVERAGE_DIAG_MISC_ISBA_n*  
!!
!!    PURPOSE
!!    -------
!      Average the cumulated diagnostics from all ISBA tiles
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!	P. Le Moigne           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2004
!!      B. Decharme  2008   New diag (Total albedo, Total SWI) & Flood
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
!
USE MODD_ISBA_n,           ONLY : XPATCH, NGROUND_LAYER
USE MODD_DIAG_MISC_ISBA_n, ONLY : LSURF_MISC_BUDGET,      &
                                  XHV  , XAVG_HV   ,      &
                                  XSWI , XAVG_SWI  ,      &
                                  XTSWI, XAVG_TSWI ,      &
                                  XPSNG, XAVG_PSNG ,      &
                                  XPSNV, XAVG_PSNV ,      &
                                  XPSN , XAVG_PSN  ,      &
                                  XALBT, XAVG_ALBT ,      &
                                  XFFG , XAVG_FFG  ,      &
                                  XFFV , XAVG_FFV  ,      &
                                  XFF  , XAVG_FF   ,      &                        
                                  XTWSNOW, XAVG_TWSNOW ,  &
                                  XTDSNOW, XAVG_TDSNOW 
!
IMPLICIT NONE
!
INTEGER                         :: JPATCH    ! tile loop counter
INTEGER                         :: JLAYER    ! layer loop counter
REAL, DIMENSION(:), ALLOCATABLE :: ZSUMPATCH
!
!-------------------------------------------------------------------------------
!
!       0.     Initialization
!              --------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AVERAGE_DIAG_MISC_ISBA_N',0,ZHOOK_HANDLE)
ALLOCATE(ZSUMPATCH(SIZE(XPATCH,1)))
ZSUMPATCH(:) = 0.
DO JPATCH=1,SIZE(XPATCH,2)
  ZSUMPATCH(:) = ZSUMPATCH(:) + XPATCH(:,JPATCH)
END DO
!
!       1.     Surface Miscellaneous terms
!              ---------------------------
!
IF (LSURF_MISC_BUDGET) THEN
!
   XAVG_HV  (:)   = 0.
   XAVG_PSNG(:)   = 0.
   XAVG_PSNV(:)   = 0.
   XAVG_PSN (:)   = 0.
   XAVG_ALBT(:)   = 0.
   XAVG_SWI (:,:) = 0.
   XAVG_TSWI(:,:) = 0.
   XAVG_FFG (:)   = 0.
   XAVG_FFV (:)   = 0.
   XAVG_FF  (:)   = 0.
   XAVG_TWSNOW(:) = 0.
   XAVG_TDSNOW(:) = 0.   
!
  DO JPATCH=1,SIZE(XPATCH,2)
!
    WHERE (ZSUMPATCH(:) > 0.)
!
!     Halstead coefficient
!
      XAVG_HV(:) = XAVG_HV(:) + XPATCH(:,JPATCH) * XHV(:,JPATCH)
!
!     Snow fractions
!
      XAVG_PSNG(:) = XAVG_PSNG(:) + XPATCH(:,JPATCH) * XPSNG(:,JPATCH)
      XAVG_PSNV(:) = XAVG_PSNV(:) + XPATCH(:,JPATCH) * XPSNV(:,JPATCH)
      XAVG_PSN (:) = XAVG_PSN (:) + XPATCH(:,JPATCH) * XPSN (:,JPATCH)
!
!     Flood fractions
!
      XAVG_FFG(:) = XAVG_FFG(:) + XPATCH(:,JPATCH) * XFFG(:,JPATCH)
      XAVG_FFV(:) = XAVG_FFV(:) + XPATCH(:,JPATCH) * XFFV(:,JPATCH)
      XAVG_FF (:) = XAVG_FF (:) + XPATCH(:,JPATCH) * XFF (:,JPATCH)
!
!     Total albedo
!
      XAVG_ALBT(:) = XAVG_ALBT(:) + XPATCH(:,JPATCH) * XALBT (:,JPATCH)
!      
!     Snow total outputs
!
      XAVG_TWSNOW(:) = XAVG_TWSNOW(:) + XPATCH(:,JPATCH) * XTWSNOW(:,JPATCH)
      XAVG_TDSNOW(:) = XAVG_TDSNOW(:) + XPATCH(:,JPATCH) * XTDSNOW(:,JPATCH)
!
    END WHERE
!
!   Soil Wetness Index profile
!
    DO JLAYER = 1, NGROUND_LAYER
!
      WHERE (ZSUMPATCH(:) > 0.)
!
        XAVG_SWI (:,JLAYER) = XAVG_SWI (:,JLAYER) + XPATCH(:,JPATCH) * XSWI (:,JLAYER,JPATCH)
        XAVG_TSWI(:,JLAYER) = XAVG_TSWI(:,JLAYER) + XPATCH(:,JPATCH) * XTSWI(:,JLAYER,JPATCH)
!
      END WHERE
!        
    ENDDO
!
  END DO
!
END IF
!
DEALLOCATE(ZSUMPATCH)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AVERAGE_DIAG_MISC_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE AVERAGE_DIAG_MISC_ISBA_n
