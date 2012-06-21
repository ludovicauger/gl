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

!-----------------------------------------------------------------------


      USE YOMIOS   , ONLY : NWKCGL   ,NEVCGL   ,NBLCGL   ,NNBCGL
      USE YOMVAR   , ONLY : LIOWKCGL ,LIOEVCGL
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVCGL  , ONLY : VCGLWK   ,VCGLEV   ,RCGLEV   ,NVCGLEV

      implicit logical (l)

      real pv(kmaxit,knits),pevals(knits),pbnds(knits),
     &     pq(NBLCGL,NNBCGL),py(NBLCGL,NNBCGL),ptheta(kmaxit)
      double precision dla


!--- write number of eigenvectors to file

      invecs = 0
      do ji=1,knits
        if (pbnds(ji).le.pblim) invecs=invecs+1
      ENDDO

      if (LIOEVCGL) then
        call MIOSREC (NEVCGL,-1,-1,2,0,0)
        iybuf = MIOGETFB (NEVCGL,1)

        py(1,iybuf) = invecs
        iwbuf = 0
        ilenb = 1
        call MIOWRITE (NEVCGL,1,ilenb,iwbuf,'WAIT')
        icount = MIODONE (NEVCGL,1)
      else
        NVCGLEV = invecs
        if (ALLOCATED(VCGLEV)) DEALLOCATE(VCGLEV)
        if (ALLOCATED(RCGLEV)) DEALLOCATE(RCGLEV)
        ALLOCATE (VCGLEV(kdprob,invecs))
        WRITE(NULOUT,9990) 'VCGLEV   ',SIZE(VCGLEV),SHAPE(VCGLEV)
        ALLOCATE (RCGLEV(invecs))
        WRITE(NULOUT,9990) 'RCGLEV   ',SIZE(RCGLEV),SHAPE(RCGLEV)
      endif


!--- write eigenvalues to file

      if (LIOEVCGL) then
        iybuf = MIOGETFB (NEVCGL,2)
      else
        iybuf = 1
      endif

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

      if (LIOEVCGL) then
        iwbuf = 0
        ilenb = kdprob
        call MIOWRITE (NEVCGL,2,ilenb,iwbuf,'WAIT')
        icount = MIODONE (NEVCGL,2)
      else
        RCGLEV(:) = py(1:invecs,iybuf)
      endif


!--- calculate converged eigenvectors

      ij=0
      do jm=knits,1,-1

        if (pbnds(jm).le.pblim) then
          ij = ij+1
          if (LIOEVCGL) then
            call MIOSREC (NEVCGL,-1,0,ij+2,0,0)
            iybuf = MIOGETFB (NEVCGL,ij+2)
          else
            iybuf = 1
          endif

          do ji=1,kdprob
            py(ji,iybuf) = 0.
          ENDDO

          do jk=1,knits
            if (LIOWKCGL) then
              iqbuf = 0
              ilenb = 0
              call MIOREAD (NWKCGL,jk,ilenb,iqbuf,'WAIT')
            else
              iqbuf = 1
              pq(1:kdprob,iqbuf) = VCGLWK(:,jk)
            endif

            do ji=1,kdprob
              py(ji,iybuf) = py(ji,iybuf) + pq(ji,iqbuf)*pv(jk,jm)
            ENDDO

            if (LIOWKCGL) icount = MIODONE (NWKCGL,jk)
          ENDDO

!--- orthogonalize w.r.t other eigenvectors

          do jk=1,ij-1 
            if (LIOEVCGL) then
              ibuf = 0
              ilenb = 0
              call MIOREAD (NEVCGL,jk+2,ilenb,ibuf,'WAIT')

              dla=0d0
              do ji=1,kdprob
                dla = dla + py(ji,ibuf)*py(ji,iybuf)
              enddo

              do ji=1,kdprob
                py(ji,iybuf) = py(ji,iybuf) - dla*py(ji,ibuf)
              enddo

              icount = MIODONE (NEVCGL,jk+2)

            else
              dla=0d0
              do ji=1,kdprob
                dla = dla + VCGLEV(ji,jk)*py(ji,iybuf)
              enddo

              do ji=1,kdprob
                py(ji,iybuf) = py(ji,iybuf) - dla*VCGLEV(ji,jk)
              enddo
            endif
          ENDDO

!--- normalize

          dla=0d0
          do ji=1,kdprob
            dla = dla + py(ji,iybuf)*py(ji,iybuf)
          ENDDO

          do ji=1,kdprob
            py(ji,iybuf) = py(ji,iybuf)/sqrt(dla)
          ENDDO

!--- write out

          if (LIOEVCGL) then
            iwbuf = 0
            ilenb = kdprob
            call MIOWRITE (NEVCGL,ij+2,ilenb,iwbuf,'WAIT')
            icount = MIODONE (NEVCGL,ij+2)
          else
            VCGLEV(:,ij) = py(:,iybuf)
          endif
        endif
      ENDDO

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      return
      end
