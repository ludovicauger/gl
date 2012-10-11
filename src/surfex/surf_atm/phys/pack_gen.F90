!     #######################################################
      SUBROUTINE PACK_GEN(KSIZE,KMASK,KI,ATMFLD,SFXFLD) 
!     ####################################################### !
!****  **PACK_GEN - routine to pack a generic field
!
!    PURPOSE
!    -------
!
!**  METHOD
!    ------
!
!    EXTERNAL
!    --------
!
!
!    IMPLICIT ARGUMENTS
!    ------------------
!
!    REFERENCE
!    ---------
!
!
!    AUTHOR
!    ------
!	 D.Lindstedt 20101124
!
!    MODIFICATIONS
!    -------------
!      
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, INTENT(IN)                      :: KSIZE
INTEGER, INTENT(IN),    DIMENSION(KSIZE) :: KMASK
INTEGER, INTENT(IN)                      :: KI
REAL, DIMENSION(KI),    INTENT(IN)       :: ATMFLD  ! array containing the data field
REAL, DIMENSION(KSIZE), INTENT(OUT)      :: SFXFLD
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: JJ
!-------------------------------------------------------------------------------

DO JJ=1,KSIZE
  SFXFLD(JJ) = ATMFLD(KMASK(JJ))
ENDDO

END SUBROUTINE PACK_GEN
