      subroutine qneglim (pq,k1dim1,k1dim2,k2dim1,k2dim2,
     &                    k1ist,k1end,k2ist,k2end)

! *QNEGLIM* - limits specific humidity to positive values

!**   Interface.
!     ----------

!        call qneglim (pq,k1dim,k2dim,k1ist,k1end,k2ist,k2end)

!        Explicit arguments :
!        --------------------

!           pq     = humidity field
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
!               0.5*(log(2.*cosh(a*(pq-b)))/a + pq + b)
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
      REAL,    INTENT(INOUT) :: pq(k1dim1:k1dim2,k2dim1:k2dim2)

!--- locals

      INTEGER j1,j2
      REAL    zq,zabs

      do j2=k2ist,k2end
        do j1=k1ist,k1end
          zq = QNLCURV*(pq(j1,j2)-QNLMINQ)

          if      (zq.gt. 17.) then
            pq(j1,j2) = pq(j1,j2)
          else if (zq.lt.-17.) then
            pq(j1,j2) = QNLMINQ
          else
            zabs = abs(zq)
            zlog2cosh = zabs + log(1. + exp(-zabs-zabs))
            pq(j1,j2) = 0.5*( zlog2cosh/QNLCURV
     &       + pq(j1,j2) + QNLMINQ )
          endif
        enddo
      enddo

      return
      end
