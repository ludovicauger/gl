      subroutine xformev (kdprob,kmxvec,py,pq)

!-----------------------------------------------------------------------
!   XFORMEV - Transform eigenvectors from CONGRAD to model variable
!             space.

!   Purpose.
!   -------- 

!   Interface.
!   ----------
!      CALL XFORMEV (kdprob,kmxvec,py,pq)

!      Explicit arguments: kdprob - Dimension of control vector
!                          kmxvec - Max number of vectors
!                          py     - MIO buffer assigned to file CEVCGL
!                          pq     - MIO buffer assigned to file CWKCGL

!      Implicit input: eigenvalues and eigenvectors of the
!                      preconditioned Hessian in file CEVCGL

!   Externals.
!   ----------
!              MIO package
!              F07FDF (NAG)
!              PRECOND
!              CAIN
!              CHAVARIN
!              WRMLPP
!              PPCLOSE
!              PPFLUSH
!              SETRAN
!              GASDEV
!              SIM4D
!              SCALEAE
!              VEC2GP

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original  94-04-29
!       L.Isaksen   95-06-06 - Reordering of spectral arrays
!       M.Fisher    95-06-06 - Output vectors in GRIB format
!       E.Andersson 96-08-01 - Precalculated SQRT(SCALP)
!       P. Unden    96-06-18 - Limit the alpha correction
!       M. Fisher   96-08-01 - Vectors optionally in memory
!       M. Fisher   96-11-26 - Use yom_distributed_vectors
!       M.Hamrud    98-01-10 - Minimisation fully parallelized
!       E.Andersson 98-05-19 - Sigma_b and BgQC for radiances

!-----------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMCT0   , ONLY : LFDBOP   ,LOBS
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,SCALP    ,SCALPSQRT
      USE YOMIOS   , ONLY : NWKCGL   ,NEVCGL   ,NPCCGL   ,NBLCGL   ,
     &            NNBCGL
      USE YOMVAR   , ONLY : MCGLVEC  ,LMPCGL   ,LTWCGL   ,LWRIEVEC ,
     &            LIOPCCGL ,LIOWKCGL ,LIOEVCGL ,LBGM
      USE YOMJG    , ONLY : LSUBFG
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,VCGLWK   ,VCGLEV   ,
     &            RCGLEV   ,NVCGLPC  ,NVCGLEV
      USE YOMMP    , ONLY : NOUTTYPE
      USE YOMIO    , ONLY : LPPTSF
      USE YOMCAIN  , ONLY : CAIN
      USE YOMVRTL  , ONLY : L131TL
      USE YOM_DISTRIBUTED_VECTORS

      implicit logical (l)

      real pq(NBLCGL,NNBCGL),py(NBLCGL,NNBCGL),
     &     zlam(kmxvec),zmat(kmxvec,kmxvec),
     &     zave3d(NFLSUR,NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS3D),
     &     zave2d(NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS2D)


!--- read eigenvalues of the preconditioner

      if (LMPCGL) then
        inpcvs = NVCGLPC
        zlam(1:inpcvs) = RCGLPC(:)
      else
        inpcvs = 0
      endif


!--- read eigenvalues of the preconditioned Hessian

      invecs = NVCGLEV
      zlam(inpcvs+1:inpcvs+invecs) = RCGLEV(:)


!--- assign buffer for work file

      invtot = min(kmxvec,invecs+inpcvs)

      DO i=1,SIZE(VCGLWK)
        CALL DEALLOCATE_VECTOR (VCGLWK(i))
      ENDDO
      DEALLOCATE (VCGLWK)
      
      ALLOCATE (VCGLWK(invtot))
      DO i=1,invtot
        CALL ALLOCATE_VECTOR (VCGLWK(i),kdprob)
      ENDDO


!--- copy preconditioner vectors to work file

      do jk=1,inpcvs
        VCGLWK(jk)%local(:) = VCGLPC(jk)%local(:)*sqrt(zlam(jk)-1.)
      ENDDO


!--- copy and transform eigenvectors of preconditioned Hessian

      do jk=1,invecs
        VCGLWK(jk+inpcvs)%local(:) = VCGLEV(jk)%local(:)
     &                                *sqrt(zlam(jk+inpcvs)-1.)
      ENDDO

!---  form the inner matrix for the Shermann-Morrison-Woodbury inversion

      do jj=1,invtot
        do ji=jj,invtot
          zmat(ji,jj) = DOT_PRODUCT (VCGLWK(jj),VCGLWK(ji))
        ENDDO

        zmat(jj,jj) = zmat(jj,jj) + 1.
      ENDDO

!--- Cholesky decompose

      info = 0
      call F07FDF ('L',invtot,zmat,kmxvec,info)

      if (info.ne.0) then
        write (NULERR,*)
     &   'xformev: error computing Cholesky decomposition'
        write (NULERR,*) 'F07FDF returns info=',info
        call ABOR1('xformev: error computing Cholesky decomposition')
      endif

!--- transform vectors

      do ji=1,invtot
        do jm=1,ji-1
          VCGLWK(ji)%local(:) = VCGLWK(ji)%local(:)
     &     -zmat(ji,jm)*VCGLWK(jm)%local(:)
        enddo
        VCGLWK(ji)%local(:) = VCGLWK(ji)%local(:)/zmat(ji,ji)
      ENDDO

!--- Apply the change of variable to the eigenvectors and accumulate

      do jk=1,NS3D
        do jj=NVAFRE+1,NSEFRE
          do ji=1,NFLSUR
            zave3d(ji,jj,jk) = SPA3(ji,NSPINDX(jj),jk)
            SPA3(ji,NSPINDX(jj),jk)   = 0.
          ENDDO
        ENDDO
      ENDDO

      do jk=1,NS2D
        do jj=NVAFRE+1,NSEFRE
          zave2d(jj,jk) = SPA2(NSPINDX(jj),jk)
          SPA2(NSPINDX(jj),jk)   = 0.
        ENDDO
      ENDDO

      if (LWRIEVEC) then
        LTWCGL = .true.
        llfdbop = LFDBOP
        LFDBOP = .false.
        IOUTTYPE=NOUTTYPE
        NOUTTYPE=1
        LLPPTSF = LPPTSF
        LPPTSF = .TRUE.
        call SUPP (' ')
      endif

!--- Take bg to Fourier space.
      IF(.NOT.LBGM) call STEPO('BE0000000')

      LL131TL=L131TL
      LLOBS=LOBS
      L131TL=.FALSE.
      LOBS=.FALSE.
      do jj=1,invtot
        MCGLVEC = jj

        iqbuf = 1
        pq(1:kdprob,iqbuf) = VCGLWK(jj)

        do jk=1,kdprob
          if (scalp(jk).eq.0.) then
            py(jk,1) = 0.
          else
            py(jk,1) = pq(jk,iqbuf)/scalpsqrt(jk)
          endif
        ENDDO

        call CAIN (py(1:NVADIM,1))

        LSUBFG = .false.
        call CHAVARIN
        LSUBFG = .true.

!--- Integrate TL model
        IF(LBGM) call CNT3TL

!--- transform to grid space and accumulate
!--- radiance computation needs trajectory, so use TL routines.

        call STEPOTL('0AA00B000')

        if (LWRIEVEC) then
          call wrmlpp ('?')
          call PPFLUSH
          call PPCLOSE
        endif
      ENDDO
      L131TL=LL131TL
      LOBS=LLOBS

      if (LWRIEVEC) then
        LTWCGL = .false.
        LFDBOP = llfdbop
        NOUTTYPE=IOUTTYPE
        LPPTSF = LLPPTSF
        call SUPP (' ')
      endif

      do jk=1,NS3D
        do jj=NVAFRE+1,NSEFRE
          do ji=1,NFLSUR
            SPA3(ji,NSPINDX(jj),jk)   = zave3d(ji,jj,jk)
          ENDDO
        ENDDO
      ENDDO

      do jk=1,NS2D
        do jj=NVAFRE+1,NSEFRE
          SPA2(NSPINDX(jj),jk) = zave2d(jj,jk)
        ENDDO
      ENDDO

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      return
      end
