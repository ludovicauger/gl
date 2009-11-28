SUBROUTINE GET_1D_MASK(KSIZE,KFRAC,PFRAC,KMASK)
!
!
!!    PURPOSE
!!    -------
!     Create a surface mask which is 1D in space
!!
!!    AUTHOR
!!    ------
!!     A. Boone
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003
!!------------------------------------------------------------------
!
!
!*      0.1    declarations of arguments
!
INTEGER, INTENT(IN)                      :: KSIZE
INTEGER, INTENT(IN)                      :: KFRAC
REAL, DIMENSION(KFRAC), INTENT(IN)       :: PFRAC
!
INTEGER, DIMENSION(KSIZE), INTENT(OUT)   :: KMASK
!
!*      0.2    declarations of local variables
!
INTEGER                                  :: JI, JJ
!
!-------------------------------------------------------------------------------
!
KMASK(:)            = 0
JI                  = 0
DO JJ=1,SIZE(PFRAC)
   IF(PFRAC(JJ) > 0.0)THEN
      JI            = JI + 1
      KMASK(JI)     = JJ
   ENDIF
ENDDO
!
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE GET_1D_MASK
