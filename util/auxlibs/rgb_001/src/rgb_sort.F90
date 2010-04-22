SUBROUTINE RGB_SORT( KTAB, KINDEX, K, KCHOICE )

IMPLICIT NONE

!**** *RGB_SORT*  - DETERMINES THE INDEX "KINDEX" TO SORT
!                   THE INTEGER ARRAY KTAB WITH INCREASING VALUES IF KCHOICE=1
!                   OR WITH DECREASING VALUES IF KCHOICE=-1.
!
! Methode: "QUICK SORT", on intervertit 2 valeurs consecutives si elles ne
!          respectent pas l'ordre. L'operation est executee autant de fois
!          que necessaire en decrivant le tableau completement a chaque fois.
!

!        EXPLICIT ARGUMENTS
!        --------------------

INTEGER KTAB(K)            ! input: array to be sorted
INTEGER KINDEX(K)          ! output: indexes array which allows to sort KTAB
INTEGER K                  ! input: dimension of KTAB (values nb to be sorted)
INTEGER KCHOICE            ! input: determines the type of sort to be done
                           !        +1 => increasingly     -1 => decreasingly

!     EXTERNALS.
!     ----------
!     NONE

!     AUTHOR.
!     -------
!        Denis Paradis Meteo France, DSI/DEV

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2003-02-04
!     ------------------------------------------------------------------

!
! Local variables
!
INTEGER ILOOP, ITEMP
LOGICAL LLSTOP
!
#ifdef DEBUG
WRITE(*,*) '--------------'
WRITE(*,*) 'RGB_SORT: CALL'
WRITE(*,*) '--------------'
#endif

DO ILOOP = 1,K
  KINDEX(ILOOP) = ILOOP
ENDDO

LLSTOP = .FALSE.

DO
  IF (LLSTOP) EXIT
  LLSTOP = .TRUE.
  
  DO ILOOP = 2,K
    IF ( KCHOICE.EQ.1 ) THEN
      IF ( KTAB(KINDEX(ILOOP-1)).GT.KTAB(KINDEX(ILOOP)) ) THEN
        ITEMP = KINDEX(ILOOP-1)
        KINDEX(ILOOP-1) = KINDEX(ILOOP)
        KINDEX(ILOOP) = ITEMP
        LLSTOP = .FALSE.
      ENDIF
    ELSE
      IF ( KTAB(KINDEX(ILOOP-1)).LT.KTAB(KINDEX(ILOOP)) ) THEN
        ITEMP = KINDEX(ILOOP-1)
        KINDEX(ILOOP-1) = KINDEX(ILOOP)
        KINDEX(ILOOP) = ITEMP
        LLSTOP = .FALSE.
      ENDIF
    ENDIF
  ENDDO
ENDDO

RETURN
END
