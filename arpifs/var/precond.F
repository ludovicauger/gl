      subroutine precond (kdprob,px,kmat)

!**** precond -- preconditioner for conjugate-gradient minimization

!     PURPOSE.
!     --------
!        Applies the preconditioner or its inverse or its symmetric
!        square root or the inverse of its symmetric square root.

!**   INTERFACE.
!     ----------

!        *CALL* *PRECOND (KDPROB,PX,KMAT)

!        INPUT:
!        EXPLICIT:-
!              KDPROB : dimension of control variable
!              PX     : vector to which preconditioner is to be applied
!              KMAT   : 1 => apply preconditioner (i.e. approx Hessian)
!                      -1 => apply inverse of preconditioner
!                       2 => apply square root of preconditioner
!                      -2 => apply inverse of square root


!        OUTPUT:
!              PX       - result of applying preconditioner to PX

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!                               MIO package


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        M. Fisher     *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL 94-04-28.
!     ------------------------------------------------------------------


      USE YOMIOS   , ONLY : NPCCGL   ,NBLCGL   ,NNBCGL
      USE YOMLUN   , ONLY : NULERR
      USE YOMVAR   , ONLY : LIOPCCGL
      USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,NVCGLPC

      implicit logical (L)
      real px(kdprob),zwork(kdprob),zy(NBLCGL,NNBCGL)
      REAL, ALLOCATABLE, DIMENSION(:) :: zevals
      double precision dlps


!--- read number of eigenvectors

      if (LIOPCCGL) then
        call MIOSREC (NPCCGL,-1,0,0,0,0)
        call MIOBUFR (NPCCGL,NNBCGL,zy,zy,NBLCGL)

        ibuf  = 0
        ilenb = 0
        call MIOREAD (NPCCGL,1,ilenb,ibuf,'WAIT')

        invecs = zy(1,ibuf)
        icount = MIODONE (NPCCGL,1)
      else
        invecs = NVCGLPC
      endif

      ALLOCATE (zevals(invecs))


!--- tell MIO how many records to expect and enable read-ahead

      if (LIOPCCGL) then
        call MIOSREC (NPCCGL,-1,-1,invecs+2,0,0)
        call MIOBUFR (NPCCGL,NNBCGL,zy,zy,NBLCGL)
      endif


!--- read eigenvalues

      if (LIOPCCGL) then
        ibuf  = 0
        ilenb = 0
        call MIOREAD (NPCCGL,2,ilenb,ibuf,'WAIT')
        zevals(:) = zy(1:invecs,ibuf)
        icount = MIODONE (NPCCGL,2)
      else
        zevals(:) = RCGLPC(:)
      endif

!--- don't try to reduce eigenvalues of the Hessian too much

      zevals(:) = MIN(zevals(:),10.)

      if (kmat.eq.-1) then
        do jk=1,invecs
          zevals(jk) = 1./zevals(jk)
        ENDDO
      else if (kmat.eq.2) then
        do jk=1,invecs
          zevals(jk) = sqrt(zevals(jk))
        ENDDO
      else if (kmat.eq.-2) then
        do jk=1,invecs
          zevals(jk) = 1./sqrt(zevals(jk))
        ENDDO
      else if (kmat.ne.1) then
        write (NULERR,*) 'Error: invalid value for kmat in precond: ',
     &   kmat
        call ABOR1('PRECOND: invalid value for kmat' )
      endif


!--- apply preconditioner

      do ji=1,kdprob
        zwork(ji) = px(ji)
      ENDDO

      do jk=1,invecs
        if (LIOPCCGL) then
          ibuf  = 0
          ilenb = 0
          call MIOREAD (NPCCGL,jk+2,ilenb,ibuf,'WAIT')
        else
          ibuf = 1
          zy(1:kdprob,ibuf) = VCGLPC(:,jk)
        endif

        dlps = 0d0
        do ji=1,kdprob
          dlps = dlps + zwork(ji)*zy(ji,ibuf)
        ENDDO

        do ji=1,kdprob
          px(ji) = px(ji) + zy(ji,ibuf)*sngl(dlps)*(zevals(jk)-1.)
        ENDDO

        if (LIOPCCGL) icount = MIODONE (NPCCGL,jk+2)
      ENDDO

      DEALLOCATE (zevals)

      return
      end
