!     ######spl
      MODULE MODI_AROGET_SIZE_FULL_N
!     #########################
INTERFACE
      SUBROUTINE AROGET_SIZE_FULL_N(HPROGRAM,KDIM_FULL,KSIZE_FULL)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! main program
INTEGER         ,  INTENT(IN)  :: KDIM_FULL  ! total number of points
INTEGER         ,  INTENT(OUT) :: KSIZE_FULL ! total number of points on this proc
!
END SUBROUTINE AROGET_SIZE_FULL_N
!
END INTERFACE
END MODULE MODI_AROGET_SIZE_FULL_N
