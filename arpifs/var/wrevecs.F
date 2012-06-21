      subroutine wrevecs (kdprob,knits,kmaxit,pevals,pbnds,pblim,
     &                    pv,py,pq,kngood,ptheta)

!-----------------------------------------------------------------------
!   WREVECS - Called from CONGRAD. Computes and saves eigenvectors.

!   Purpose.
!   --------

!   Interface.
!   ----------
!      CALL WREVECS (kdprob,knits,kmaxit,pevals,pbnds,pblim,pv,py,pq)

!      Explicit arguments: 

!      Inputs: kdprob  -- dimension of the problem.
!              knits   -- Number of Lanczos vectors.
!              kmaxit  -- First dimension of 'pv'.
!              pevals  -- Approximate eigenvalues (Ritz values).
!              pbnds   -- Error bounds on eigenvectors.
!              pblim   -- Error bound below which eigenvector is 'good'.
!              pv      -- Eigenvector matrix of tridiagonal problem.
!              py      -- MIO buffer already assigned to file CEVCGL
!              pq      -- MIO buffer already assigned to file CWKCGL
!      Outputs: kngood -- Number of eigenvectors writen.
!               ptheta -- Eigenvalues .

!      Implicit input:  Lanczos vectors in CWKCGL

!      Implicit output: eigenvalues and eigenvectors are written to
!                       file CEVCGL
!   Externals.   
!   ----------

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original 20/5/94
!       M. Fisher 01-01-96 : Optionally save vectors in memory
!       M. Fisher 26-11-96 : USE YOM_DISTRIBUTED_VECTORS

!-----------------------------------------------------------------------


      USE YOMIOS   , ONLY : NWKCGL   ,NEVCGL   ,NBLCGL   ,NNBCGL
      USE YOMVAR   , ONLY : LIOWKCGL ,LIOEVCGL
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVCGL  , ONLY : VCGLWK   ,VCGLEV   ,RCGLEV   ,NVCGLEV
      USE YOM_DISTRIBUTED_VECTORS

      implicit logical (l)

      real pv(kmaxit,knits),pevals(knits),pbnds(knits),
     &     pq(NBLCGL,NNBCGL),py(NBLCGL,NNBCGL),ptheta(kmaxit)
      double precision dla


!--- write number of eigenvectors to file

      invecs = 0
      do ji=1,knits
        if (pbnds(ji).le.pblim) invecs=invecs+1
      ENDDO

      NVCGLEV = invecs
      if (ALLOCATED(VCGLEV)) THEN
        DO i=1,SIZE(VCGLEV)
          CALL DEALLOCATE_VECTOR (VCGLEV(i))
        ENDDO
        DEALLOCATE(VCGLEV)
      endif
      ALLOCATE (VCGLEV(invecs))
      DO i=1,invecs
        CALL ALLOCATE_VECTOR (VCGLEV(i),kdprob)
      ENDDO

      if (ALLOCATED(RCGLEV)) DEALLOCATE(RCGLEV)
      ALLOCATE (RCGLEV(invecs))
      WRITE(NULOUT,9990) 'RCGLEV   ',SIZE(RCGLEV),SHAPE(RCGLEV)

!--- write eigenvalues to file

      iybuf = 1

      ij=0
      do jk=knits,1,-1
        if (pbnds(jk).le.pblim) then
          ij=ij+1
          py(ij,iybuf) = pevals(jk)
          ptheta(ij) = pevals(jk)
          kngood = ij
        endif
      ENDDO

      write (NULOUT,'(/)')
      write (NULOUT,*)
     &       'Writing eigenvectors for the following eigenvalues:'
      write (NULOUT,*) (py(ji,iybuf),ji=1,invecs)
      write (NULOUT,'(/)')

      RCGLEV(:) = py(1:invecs,iybuf)

!--- calculate converged eigenvectors

      ij=0
      do jm=knits,1,-1

        if (pbnds(jm).le.pblim) then
          ij = ij+1
          VCGLEV(ij)%local(:) = 0.
          do jk=1,knits
            VCGLEV(ij)%local(:) = VCGLEV(ij)%local(:)
     &                           +VCGLWK(jk)%local(:)*pv(jk,jm)
          enddo

          do jk=1,ij-1 
            dla=DOT_PRODUCT (VCGLEV(jk),VCGLEV(ij))
            VCGLEV(ij)%local(:) = VCGLEV(ij)%local(:)
     &       -dla*VCGLEV(jk)%local(:)
          enddo

          dla=DOT_PRODUCT (VCGLEV(ij),VCGLEV(ij))
          VCGLEV(ij)%local(:) = VCGLEV(ij)%local(:)/sqrt(dla)
        endif
      ENDDO

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      return
      end





