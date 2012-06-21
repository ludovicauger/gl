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


      USE YOMDIM   , ONLY : NSMAX
      USE YOMCT0   , ONLY : LELAM

      IMPLICIT LOGICAL(L)

      REAL PA(KN),PB(KN)

!     ------------------------------------------------------------------

!*    1. PROCESSING.
!        -----------

      PS = 0.
      IF (.NOT.LELAM) THEN
        DO JI=1,KN
          PS = PS + 2.*PA(JI)*PB(JI)
        ENDDO
        DO JI=0,NSMAX
          IJI=1+JI*(JI+1)
          PS=PS-PA(IJI)*PB(IJI)
        ENDDO
      ELSE
        DO JI=1,KN
          PS = PS + PA(JI)*PB(JI)
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE PRSPL2
