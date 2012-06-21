      subroutine orthnorm (pvecs,klen,kvecs)

!-----------------------------------------------------------------------
!   ORTHNORM - orthonormalize vectors

!   Purpose. Orthonormalize pvecs using Householder transformations.
!   -------- This is more stable than the usual modified Gramm-Schmidt
!            method (see Walker J., 1988, SIAM J.Sci.Stat.Comp.,
!            pp 152-163).

!   Interface.
!   ----------
!      CALL ORTHNORM (pvecs,klen,kvecs)

!      Explicit arguments:

!      Inputs:  klen  -- nuumber of elements in each vector
!               kvecs -- number of vectors
!               pvecs -- vectors to be orthonormalized

!      Outputs: pvecs -- orthonormalized vectors

!   Reference.   Walker J., 1988, SIAM J.Sci.Stat.Comp., pp 152-163
!   ----------

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original      96/08/27
!-----------------------------------------------------------------------

      INTEGER, INTENT(IN)    :: klen,kvecs
      REAL,    INTENT(INOUT) :: pvecs(klen,kvecs)

      REAL zsign(kvecs)

!--- calculate Householder vectors

      do jk=1,kvecs
        zdot = 0.
        do jj=jk+1,klen
          zdot = zdot + pvecs(jj,jk)*pvecs(jj,jk)
        enddo

        if (pvecs(jk,jk).lt.0.) then
          zsign(jk) = 1.
          pvecs(jk,jk) = pvecs(jk,jk)
     &     -sqrt(zdot + pvecs(jk,jk)*pvecs(jk,jk))
        else
          zsign(jk) = -1.
          pvecs(jk,jk) = pvecs(jk,jk)
     &     +sqrt(zdot + pvecs(jk,jk)*pvecs(jk,jk))
        endif

        do jj=1,jk-1
          pvecs(jj,jk) = 0.
        enddo

        zdot = zdot + pvecs(jk,jk)*pvecs(jk,jk)

        do jj=jk,klen
          pvecs(jj,jk) = pvecs(jj,jk)*sqrt(2./zdot)
        enddo

        do jj=jk+1,kvecs
          zdot = 0.
          do jl=jk,klen
            zdot = zdot + pvecs(jl,jk)*pvecs(jl,jj)
          enddo
          do jl=jk,klen
            pvecs(jl,jj) = pvecs(jl,jj) - zdot*pvecs(jl,jk)
          enddo
        enddo
      enddo

!--- apply to the identity matrix

      do jk=kvecs,1,-1
        do jl=jk+1,kvecs
          zdot = 0.
          do jj=jk,klen
            zdot = zdot + pvecs(jj,jl)*pvecs(jj,jk)
          enddo

          do jj=jk,klen
            pvecs(jj,jl) = pvecs(jj,jl) - zdot*pvecs(jj,jk)
          enddo
        enddo

        zuk = -zsign(jk)*pvecs(jk,jk)
        do jj=jk,klen
          pvecs(jj,jk) = pvecs(jj,jk)*zuk
        enddo

        pvecs(jk,jk) = pvecs(jk,jk) + zsign(jk)
      enddo

      return
      end


