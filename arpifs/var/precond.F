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
!        97-11-26 Mike Fisher - USE YOM_DISTRIBUTED_VECTORS
!     ------------------------------------------------------------------


      USE YOMIOS   , ONLY : NPCCGL   ,NBLCGL   ,NNBCGL
      USE YOMLUN   , ONLY : NULERR
      USE YOMVAR   , ONLY : LIOPCCGL
      USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,NVCGLPC
      USE YOM_DISTRIBUTED_VECTORS

      implicit logical (L)
      real zy(NBLCGL,NNBCGL)
      REAL, ALLOCATABLE, DIMENSION(:) :: zevals
      REAL dlps

      TYPE (distributed_vector) :: px,zwork

      call ALLOCATE_VECTOR (zwork,kdprob)
      istart = px%local_start
      iend   = px%local_end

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

      zwork%local(:) = px%local(:)

      if (LIOPCCGL) then
        do jk=1,invecs
          ibuf  = 0
          ilenb = 0
          call MIOREAD (NPCCGL,jk+2,ilenb,ibuf,'WAIT')
          dlps = DOT_PRODUCT (zwork,zy(1:kdprob,ibuf))

          px%local(:) = px%local(:)
     &                 +zy(istart:iend,ibuf)*dlps*(zevals(jk)-1.)

          icount = MIODONE (NPCCGL,jk+2)
        ENDDO
      else
        do jk=1,invecs
          dlps = DOT_PRODUCT (zwork,VCGLPC(jk))
          px%local(:) = px%local(:)
     &                 +VCGLPC(jk)%local(:)*dlps*(zevals(jk)-1.)
        ENDDO
      endif

      DEALLOCATE (zevals)
      call DEALLOCATE_VECTOR (zwork)
      return
      end
