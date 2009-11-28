!     ######spl
     MODULE MODI_TM06  
!    ################ 
!
INTERFACE
!
      SUBROUTINE TM06(KKB,PTHVREF,PBL_DEPTH,PZZ,PSFTH,PMWTH,PMTH2)
!
INTEGER,                INTENT(IN) :: KKB        ! first physical level
REAL, DIMENSION(:,:,:), INTENT(IN) :: PTHVREF    ! reference potential temperature
REAL, DIMENSION(:,:),   INTENT(IN) :: PBL_DEPTH ! boundary layer height
REAL, DIMENSION(:,:,:), INTENT(IN) :: PZZ        ! altitude of flux levels
REAL, DIMENSION(:,:),   INTENT(IN) :: PSFTH      ! surface heat flux
REAL, DIMENSION(:,:,:), INTENT(OUT):: PMWTH      ! w'2th'
REAL, DIMENSION(:,:,:), INTENT(OUT):: PMTH2      ! w'th'2
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE TM06
!
END INTERFACE
!
END MODULE MODI_TM06
