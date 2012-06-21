      subroutine congrad (kdprob,px,pgrad,preduc,kmaxit)

!-----------------------------------------------------------------------
!   CONGRAD - Combined conjugate gradient solver and Lanczos algorithm.

!   Purpose. Simultaneously minimizes the cost function and determines
!   -------- some of the eigenvalues and eigenvectors of its Hessian.

!   Interface.
!   ----------
!      CALL CONGRAD (kdprob,px,pgrad,preduc,kmaxit)

!      Explicit arguments: 

!      Inputs: kdprob  -- dimension of the problem.
!              px      -- guess at the vector which minimizes the cost.
!              pgrad   -- gradient of cost function at initial 'px'.
!              preduc  -- required reduction in gradient norm.
!              kmaxit  -- iteration stops if number of iterations
!                         exceeds this value.
!      Outputs: px     -- improved guess at the vector which minimizes
!                         the cost.
!               pgrad  -- gradient of cost function at final 'px'.
!               preduc -- achieved reduction in gradient norm.

!      Implicit input:  SCALP from YOMCVA


!      Implicit output: eigenvalues and eigenvectors are written to
!                       file CEVCGL
!   Externals.   SIM4D
!   ----------   F02AMF (NAG)
!                X02AJF (NAG)
!                PREPPCM
!                PRECOND
!                WREVECS
!                XFORMEV
!                MIO routines
!                ABOR1

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original      94/04/19
!       M. Fisher:    95/09/20   Reorganized code
!       M. Fisher:    96/05/16   Orthogonalize every iteration
!       M. Fisher:    96/08/01   Optionally keep vectors in memory
!       E. Andersson  96/08/01   Pre-calculated SQRT(SCALP)

!-----------------------------------------------------------------------


      USE YOMCVA   , ONLY : SCALP    ,SCALPSQRT
      USE YOMIOS   , ONLY : NWKCGL   ,NEVCGL   ,NPCCGL   ,NBLCGL   ,
     &            NNBCGL
      USE YOMVAR   , ONLY : NPCVECS  ,EVBCGL   ,LMPCGL   ,LIOPCCGL ,
     &            LIOWKCGL ,LIOEVCGL
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,VCGLWK   ,VCGLEV   ,
     &            RCGLEV

      implicit logical (l)

      real px(kdprob),zd(kdprob),zg(kdprob),pgrad(kdprob),
     &     zw(kdprob)
      real zbeta(kmaxit+1),zdelta(kmaxit),zv(kmaxit,kmaxit),
     &     zbnds(kmaxit),zwork(kmaxit+1,2),ztheta(kmaxit),
     &     zq(NBLCGL,NNBCGL),zy(NBLCGL,NNBCGL)
      double precision dla,dlb


      write (NULOUT,*) 'Conjugate Gradient / Lanczos Solver'

!--- prepare preconditioning matrix

      if (LMPCGL) call preppcm(kdprob)

!--- assign IO buffers, etc.

      if (LIOWKCGL) then
        call MIOSREC (NWKCGL,-1,-1,1,0,0)
        call MIOBUFR (NWKCGL,NNBCGL,zq,zq,NBLCGL)
      else
        ALLOCATE (VCGLWK(kdprob,kmaxit+1))
        WRITE(NULOUT,9990) 'VCGLWK   ',SIZE(VCGLWK),SHAPE(VCGLWK) 
      endif

      if (LIOEVCGL) then
        call MIOSREC (NEVCGL,-1,0,0,0,0)
        call MIOBUFR (NEVCGL,NNBCGL,zy,zy,NBLCGL)
      endif

!--- 'zeps' is relative machine precision, 'zeta' is an upper bound on
!--- the relative error of the gradient, 'ztlim' is the maximum absolute
!--- value to which the inner product between a Lanczos vector and a
!--- converged eigenvector is allowed to grow before orthogonalization.

      zeps  = X02AJF()
      zeta  = 1e-4
      ztlim = 1e-4

      zreqrd = preduc

!--- change of variable to account for scalar product and preconditioning

      do ji=1,kdprob
        px(ji) = px(ji)*scalpsqrt(ji)
      ENDDO

      if (LMPCGL) call precond (kdprob,px,+2)

!--- (Note: the factor 0.5 below is because sim4d defines the cost
!---  function to be J = transpose(chi)*(chi) + 2*Jo, which makes
!---  J''b = 2I, whereas CONGRAD defines J to be half of this value,
!---- so that J''b = I.)

      do ji=1,kdprob
        pgrad(ji) = 0.5*pgrad(ji)*scalpsqrt(ji)
      ENDDO

      if (LMPCGL) call precond (kdprob,pgrad,-2)

!--- initial steepest descent and search directions

      do ji=1,kdprob
        zg(ji) = -pgrad(ji)
        zd(ji) = -pgrad(ji)
      ENDDO

!--- initial gradient norm and normalisation for first Lanczos vector

      dla = 0d0
      do ji=1,kdprob
        dla = dla + pgrad(ji)*pgrad(ji)
      ENDDO
      zgnorm = sqrt(dla)
      zck    = 1./zgnorm

!--- save first Lanczos vector

      if (LIOWKCGL) then
        iqbuf = MIOGETFB (NWKCGL,1)
      else
        iqbuf = 1
      endif

      do ji=1,kdprob
        zq(ji,iqbuf) = zck*zg(ji)
      ENDDO

      if (LIOWKCGL) then
        iwbuf = 0
        ilenb = kdprob
        call MIOWRITE (NWKCGL,1,ilenb,iwbuf,'WAIT')
        icount = MIODONE (NWKCGL,1)
      else
        VCGLWK(:,1) = zq(1:kdprob,iqbuf)
      endif


!--- conjugate-gradient iteration starts here

      ingood = 0
      iter   = 1
      zolddx = 1.
 2100 continue

!--- evaluate trial step length

      dla = 0d0
      do ji=1,kdprob
        dla = dla + zd(ji)*zd(ji)
      ENDDO

      ztrial = zolddx/sqrt(dla)
      write (NULOUT,*) 'congrad: trial step = ',ztrial

!--- evaluate gradient at the trial point

      do ji=1,kdprob
        px(ji) = px(ji) + ztrial*zd(ji)
        zw(ji) = px(ji)
      ENDDO

      if (LMPCGL) call precond (kdprob,zw,-2)

      do ji=1,kdprob
        if (scalp(ji).eq.0.) then
          zw(ji) = 0.
        else
          zw(ji) = zw(ji)/scalpsqrt(ji)
        endif
      ENDDO

      indic = 4
      call sim4d (indic,kdprob,zw,zdummy,pgrad,iter)

      do ji=1,kdprob
        pgrad(ji) = 0.5*pgrad(ji)*scalpsqrt(ji)
      ENDDO

      if (LMPCGL) call precond (kdprob,pgrad,-2)

!--- orthogonalize against converged eigenvectors


      do jm=1,ingood
        if (LIOEVCGL) then
          iybuf = 0
          ilenb = 0
          call MIOREAD (NEVCGL,jm+2,ilenb,iybuf,'WAIT')
        else
          iybuf = 1
          zy(1:kdprob,iybuf) = VCGLEV(:,jm)
        endif

        dla = 0d0
        do ji=1,kdprob
          dla = dla + zy(ji,iybuf)*pgrad(ji)
        ENDDO

        do ji=1,kdprob
          pgrad(ji) = pgrad(ji) - dla*zy(ji,iybuf)
        ENDDO

        if (LIOEVCGL) icount = MIODONE (NEVCGL,jm+2)
      ENDDO

!--- calculate zalpha (optimal step length) and zgamma


      dla = 0d0
      dlb = 0d0
      do ji=1,kdprob
        dla = dla - zd(ji)*zg(ji)
        dlb = dlb + zd(ji)*pgrad(ji)
      ENDDO

      if (iter.ne.1) then
        ztemp = zgamma/zalpha
      else
        ztemp = 0.
      endif

      zalpha = dla*ztrial/(dla-dlb)
      zdelta(iter) = ztemp + 1./zalpha
      write (NULOUT,*) 'congrad: optimal step = ',zalpha

!--- if the step length is not positive then restore px and pgrad to
!--- their values at the start of the iteration and then terminate

      if (zalpha.le.0.) then
        do ji=1,kdprob
          px(ji)    = px(ji) - ztrial*zd(ji)
          pgrad(ji) = -zg(ji)
        enddo

        iter = iter-1
        write (NULOUT,*) 'congrad stopping: non-positive step size'
        goto 700
      endif

!--- update px and the gradient

      do ji=1,kdprob
        px(ji) = px(ji) + (zalpha-ztrial)*zd(ji)
        pgrad(ji) = -zg(ji) + (zalpha/ztrial)*(pgrad(ji)+zg(ji))
      ENDDO

!--- calculate trial step length for next iteration

      dla = 0d0
      do ji=1,kdprob
        dla = dla + zd(ji)*zd(ji)
      ENDDO
      zolddx = zalpha*sqrt(dla)

!--- calculate reduction on gradient norm

      dla = 0d0
      do ji=1,kdprob
        dla = dla + pgrad(ji)*pgrad(ji)
      ENDDO
      preduc = sqrt(dla)/zgnorm

!--- calculate zgamma, etc. for the next iteration

      dla = 0d0
      dlb = 0d0
      do ji=1,kdprob
        dla = dla + pgrad(ji)*pgrad(ji)
        dlb = dlb + zg(ji)*zg(ji)
      ENDDO

      zgamma = dla/dlb
      zckp1 = zck/sqrt(zgamma)
      zbeta(iter+1) = -zck/(zckp1*zalpha)

!--- choose new direction

      do ji=1,kdprob
        zg(ji) = -pgrad(ji)
        zd(ji) = zgamma*zd(ji) - pgrad(ji)
      ENDDO


!--- determine eigenvalues and eigenvectors of the tri-diagonal problem

      do jj=1,iter
        do ji=1,iter
          zv(ji,jj) = 0.
        ENDDO
        zv(jj,jj) = 1.
      ENDDO

      do jj=1,iter
        zwork(jj  ,1) = zdelta(jj)
        zwork(jj+1,2) = zbeta(jj+1)
      ENDDO

!---  Note: F02AMF is scheduled for withdrawal from the NAG library at
!---  Mark 18. It is superseded at mark 16 by the LAPACK routine,
!---  SSTEQR. The following call is currently untested, but should work:

!---  if (iter.ne.1) call SSTEQR ('I',iter,zwork(1,1),zwork(2,2),zv,
!--- +                             kmaxit,zsstwrk,info)

!---  where zsstwrk is an array of at least 2*(kmaxit-1) elements.
!---  Code an abort if 'info' is nonzero on return. Also, note that
!---  zeps (and hence X02AJF) are no longer used.

      ifail = 0
      if (iter.ne.1) call F02AMF (iter,zeps,zwork(1,1),zwork(1,2),zv,
     &                            kmaxit,ifail)

      write (NULOUT,*) 'congrad: ritz values are: ',
     &                 (zwork(jj,1),jj=1,iter)

      if (ingood.gt.0) then
        if (zwork(iter,1).gt.1.01*ztheta(1)) then
          iter = iter-1
          write (NULOUT,*) 'congrad stopping: ritz values exploding'
          GOTO 700
        endif
      endif


!--- estimate error bounds

      zbndlm = zeta*zwork(iter,1)

      do jj=1,iter
        zbnds(jj) = abs(zbeta(iter+1)*zv(iter,jj))
      ENDDO
      write (NULOUT,*) 'congrad: error bounds are: ',
     &                 (zbnds(jj),jj=1,iter)

!--- Count the converged eigenvectors

      ing = 0
      do jm=1,iter
        if (zbnds(jm).le.zbndlm) ing = ing+1
      ENDDO

!--- Deal with newly converged eigenvector and recompute eigenvectors

      if (ing.gt.ingood)
     &   call wrevecs (kdprob,iter,kmaxit,zwork(1,1),
     &                 zbnds,zbndlm,zv,zy,zq,ingood,ztheta)

      if (ingood.gt.0) write (NULOUT,*) 'converged eigenvalues are: ',
     &                                  (ztheta(jj),jj=1,ingood)

!--- Calculate the new Lanczos vector

      if (LIOWKCGL) then
        call MIOBUFR (NWKCGL,NNBCGL,zq,zq,NBLCGL)
        ibuf = MIOGETFB (NWKCGL,iter+1)
      else
        ibuf = 1
      endif

      do ji=1,kdprob
        zq(ji,ibuf) = zckp1*zg(ji)
      ENDDO

!--- Save the Lanczos vector

      if (LIOWKCGL) then
        call MIOSREC (NWKCGL,-1,-1,iter+1,0,0)

        iwbuf = 0
        ilenb = kdprob
        call MIOWRITE (NWKCGL,iter+1,ilenb,iwbuf,'WAIT')
        icount = MIODONE (NWKCGL,iter+1)
      else
        VCGLWK(:,iter+1) = zq(1:kdprob,ibuf)
      endif

!--- another iteration?

      write (NULOUT,*) 'congrad: End of iteration: ',iter
      write (NULOUT,*) 'Reduction in norm of gradient is: ',preduc
      write (NULOUT,*) ingood,
     &                 ' eigenpairs have converged to machine accuracy.'
      write (NULOUT,'(/)')

      if (iter.lt.kmaxit .and. preduc.gt.zreqrd) then
        iter = iter+1
        zck   = zckp1
        goto 2100
      endif

  700 CONTINUE

!--- end of conjugate gradient / Lanczos iteration

      write (NULOUT,*)
     &             'Summary of conjugate gradient / Lanczos iteration:'
      write (NULOUT,*) '   Number of iterations performed: ',iter
      write (NULOUT,*) '   Maximum allowed number of iterations: ',
     &                 kmaxit
      write (NULOUT,*) '   Required reduction in norm of gradient: ',
     &                 zreqrd
      write (NULOUT,*) '   Achieved reduction in norm of gradient: ',
     &                 preduc
      if (preduc.gt.zreqrd) then
        write (NULOUT,*)
     &   '   *** Failed to achieve required reduction in gradient ***'
      endif
      write (NULOUT,*) '   Number of fully converged eigenpairs: ',
     &                 ingood
      write (NULOUT,*) '   Converged eigenvalues: ',
     &                 (ztheta(j),j=1,ingood)

!--- Calculate sufficiently converged eigenvectors of the
!--- preconditioned Hessian


      zbndlm = EVBCGL

      do ji=1,iter
        zbnds(ji) = zbnds(ji)/zwork(ji,1)
      ENDDO

      call wrevecs (kdprob,iter,kmaxit,zwork(1,1),zbnds,zbndlm,zv,zy,zq,
     &              ingood,ztheta)

      if (ingood.eq.0) then
        write (NULOUT,*) 'Error: congrad failed to find any eigenpairs'
        call ABOR1 ('CONGRAD: failed to find any eigenpairs')
      endif

      write (NULOUT,*)
     &  'number of eigenpairs converged to requested accuracy=',ingood


!--- Determine eigenpairs of the un-preconditioned Hessian in 'chi'
!--- space, transform to model variable space and write out.

      intot = NPCVECS + ingood

      if (intot.gt.0) then
        call xformev (kdprob,intot,zy,zq,px,pgrad)
      endif

!--- transform control variable and gradient back to space with scalar
!--- product SCAAS

      if (LMPCGL) call precond (kdprob,px,-2)

      do ji=1,kdprob
        if (scalp(ji).eq.0.) then
          px(ji) = 0.
        else
          px(ji) = px(ji)/scalpsqrt(ji)
        endif
      enddo

      if (LMPCGL) call precond (kdprob,pgrad,+2)

      do ji=1,kdprob
        if (scalp(ji).eq.0.) then
          pgrad(ji) = 0.
        else
          pgrad(ji) = pgrad(ji)*2./scalpsqrt(ji)
        endif
      enddo

!--- close files

      if (LIOWKCGL) then
        call MIOCLOSE (NWKCGL,'SCRATCH')
      else
        DEALLOCATE (VCGLWK)
      endif

      if (LMPCGL) then
        if (LIOPCCGL) then
          call MIOCLOSE (NPCCGL,'SCRATCH')
        else
          DEALLOCATE (VCGLPC)
          DEALLOCATE (RCGLPC)
        endif
      endif

      if (LIOEVCGL) then
        call MIOCLOSE (NEVCGL,'KEEP')
      else
        if (ALLOCATED(VCGLEV)) DEALLOCATE (VCGLEV)
        if (ALLOCATED(RCGLEV)) DEALLOCATE (RCGLEV)
      endif

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      return
      end
