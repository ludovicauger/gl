      SUBROUTINE PRSPL2(KN,PA,PB,PS)

!**** *PRSPL2*

!     PURPOSE.
!     --------

!       External of the minimisation routine *M1GC2* : calculates the scalar
!     product.

!**   INTERFACE.
!     ----------

!     *CALL* *PRSPL2(KN,PA,PB,PS)*

!         *KN*     - Size of the vectors (input)
!         *PA*     - Vector 1 (input)
!         *PB*     - Vector 2 (input)
!         *PS*     - Value of the scalar product

!     METHOD.
!     -------

!       Sums the spectral coefficients (when n is not 0, multiplication by 2).

!     EXTERNALS.
!     ----------

!           NONE.

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.
!         Modified by P. Le Moigne: 98-01-22, scalar product in LAM case.
!         Modified by P. Le Moigne: 98-09-29, minimization parallelized.


      USE YOMDIM   , ONLY : NSMAX
      USE YOMCT0   , ONLY : LELAM
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT LOGICAL(L)

      TYPE (DISTRIBUTED_VECTOR),    INTENT(IN)  :: PA,PB
      REAL,INTENT(OUT) :: PS
      REAL ZPA(KN),ZPB(KN)

!     ------------------------------------------------------------------

!*    1. PROCESSING.
!        -----------

      IF (.NOT.LELAM) THEN
        PS = 0.
        ZPA(:)=PA
        ZPB(:)=PB
        DO JI=1,KN
          PS = PS + 2.*ZPA(JI)*ZPB(JI)
        ENDDO
        DO JI=0,NSMAX
          IJI=1+JI*(JI+1)
          PS=PS-ZPA(IJI)*ZPB(IJI)
        ENDDO
      ELSE
        PS=DOT_PRODUCT(PA,PB)
      ENDIF

      RETURN
      END SUBROUTINE PRSPL2
