      subroutine qneglimtl (pq,pq5,k1dim1,k1dim2,k2dim1,k2dim2,
     &                    k1ist,k1end,k2ist,k2end)

! *QNEGLIM* - limits specific humidity - tangent linear and adjoint

!**   Interface.
!     ----------

!        call qneglimtl (pq,pq5,k1dim,k2dim,k1ist,k1end,k2ist,k2end)

!        Explicit arguments :
!        --------------------

!           pq     = humidity field departures or gradient
!           pq5    = humidity field reference
!           k1dim1 = lower bound of first dimension of pq
!           k1dim2 = upper bound of first dimension of pq
!           k2dim1 = lower bound of second dimension of pq
!           k2dim2 = upper bound of second dimension of pq
!           k1ist  = first column to be limited
!           k1end  = last column to be limited
!           k2ist  = first row to be limited
!           k2end  = last row to be limited

!     Method.
!     -------

!        pq is replaced by:
!               0.5*(tanh(a*(pq5-b))) + 1.)*pq
!        where:
!               a = QNLCURV
!               b = QNLMINQ

!     Externals.
!     ----------
!        none

!     Reference.
!     --------------
!        none

!     Modifications.
!     --------------
!        96-03-13 Mike Fisher - Original.
!     ------------------------------------------------------------------

!--- globals


      USE YOMRINC  , ONLY : QNLMINQ  ,QNLCURV


!--- arguments

      INTEGER, INTENT(IN)    :: k1dim1,k1dim2,k2dim1,k2dim2,
     &                          k1ist,k1end,k2ist,k2end
      REAL,    INTENT(INOUT) :: pq (k1dim1:k1dim2,k2dim1:k2dim2),
     &                          pq5(k1dim1:k1dim2,k2dim1:k2dim2)

!--- locals

      INTEGER j1,j2
      REAL    zq5,zabs5,zsign5

      do j2=k2ist,k2end
        do j1=k1ist,k1end
          zq5 = QNLCURV*(pq5(j1,j2)-QNLMINQ)

          if      (zq5.gt. 17.) then
            pq(j1,j2) = pq(j1,j2)
          else if (zq5.lt.-17.) then
            pq(j1,j2) = 0.
          else
            pq(j1,j2) = 0.5*( tanh(zq5) + 1.0 )*pq(j1,j2)
          endif
        enddo
      enddo

      return
      end
