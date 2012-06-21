      subroutine xformev (kdprob,kmxvec,py,pq,pchi,pgrad)

!-----------------------------------------------------------------------
!   XFORMEV - Transform eigenvectors from CONGRAD to model variable
!             space.

!   Purpose.
!   -------- 

!   Interface.
!   ----------
!      CALL XFORMEV (kdprob,kmxvec,py,pq,pchi,pgrad)

!      Explicit arguments: kdprob - Dimension of control vector
!                          kmxvec - Max number of vectors
!                          py     - MIO buffer assigned to file CEVCGL
!                          pq     - MIO buffer assigned to file CWKCGL
!                          pchi   - control vector after minimization
!                          pgrad  - gradient of cost function at pchi
!      (Note: pchi and pgrad are in Euclidean space)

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
!     L.Isaksen   95-06-06 : Reordering of spectral arrays
!     M.Fisher    95-06-06 : Output vectors in GRIB format
!     E.Andersson 96-08-01 : Precalculated SQRT(SCALP)
!       Modified : 96-06-18 P. Unden   - Limit the alpha correction
!       Modified : 96-08-01 M. Fisher  - Vectors optionally in memory

!-----------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMCT0   , ONLY : LFDBOP
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,SCALP    ,SCALPSQRT
      USE YOMIOS   , ONLY : NWKCGL   ,NEVCGL   ,NPCCGL   ,NBLCGL   ,
     &            NNBCGL
      USE YOMVAR   , ONLY : MCGLVEC  ,LMPCGL   ,LTWCGL   ,LWRIEVEC ,
     &            LIOPCCGL ,LIOWKCGL ,LIOEVCGL
      USE YOMJG    , ONLY : LSUBFG
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,VCGLWK   ,VCGLEV   ,
     &            RCGLEV   ,NVCGLPC  ,NVCGLEV

      implicit logical (l)

      real zp(NBLCGL,NNBCGL),pq(NBLCGL,NNBCGL),py(NBLCGL,NNBCGL),
     &     pchi(NVADIM),pgrad(NVADIM),zlam(kmxvec),zmat(kmxvec,kmxvec),
     &     zchi(NVADIM),zgrad(NVADIM),
     &     zave3d(NFLSUR,NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS3D),
     &     zave2d(NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS2D)


!--- read eigenvalues of the preconditioner

      if (LMPCGL) then
        if (LIOPCCGL) then
          call MIOSREC (NPCCGL,-1,0,0,0,0)
          call MIOBUFR (NPCCGL,NNBCGL,zp,zp,NBLCGL)

          ipbuf = 0 
          ilenb = 0
          call MIOREAD (NPCCGL,1,ilenb,ipbuf,'WAIT')
          inpcvs = zp(1,ipbuf)
          icount = MIODONE (NPCCGL,1)

          call MIOSREC (NPCCGL,-1,-1,inpcvs+2,0,0)
          call MIOBUFR (NPCCGL,NNBCGL,zp,zp,NBLCGL)

          ipbuf = 0 
          ilenb = 0
          call MIOREAD (NPCCGL,2,ilenb,ipbuf,'WAIT')
          zlam(1:inpcvs) = zp(1:inpcvs,ipbuf)
          icount = MIODONE (NPCCGL,2)
        else
          inpcvs = NVCGLPC
          zlam(1:inpcvs) = RCGLPC(:)
        endif
      else
        inpcvs = 0
      endif


!--- read eigenvalues of the preconditioned Hessian

      if (LIOEVCGL) then
        call MIOSREC (NEVCGL,-1,0,0,0,0)
        call MIOBUFR (NEVCGL,NNBCGL,py,py,NBLCGL)

        iybuf = 0
        ilenb = 0
        call MIOREAD (NEVCGL,1,ilenb,iybuf,'WAIT')
        invecs = py(1,iybuf)
        icount = MIODONE (NEVCGL,1)

        call MIOSREC (NEVCGL,-1,-1,invecs+2,0,0)
        call MIOBUFR (NEVCGL,NNBCGL,py,py,NBLCGL)

        iybuf = 0
        ilenb = 0
        call MIOREAD (NEVCGL,2,ilenb,iybuf,'WAIT')
        do ji=1,invecs
          zlam(inpcvs+ji) = py(ji,iybuf)
        ENDDO
        icount = MIODONE (NEVCGL,2)
      else
        invecs = NVCGLEV
        zlam(inpcvs+1:inpcvs+invecs) = RCGLEV(:)
      endif


!--- assign buffer for work file

      invtot = min(kmxvec,invecs+inpcvs)

      if (LIOWKCGL) then
        call MIOSREC (NWKCGL,-1,-1,invtot,0,0)
        call MIOBUFR (NWKCGL,NNBCGL,pq,pq,NBLCGL)
      else
        DEALLOCATE (VCGLWK)
        ALLOCATE (VCGLWK(kdprob,invtot))
        WRITE(NULOUT,9990) 'VCGLWK   ',SIZE(VCGLWK),SHAPE(VCGLWK)
      endif


!--- copy preconditioner vectors to work file

      do jk=1,inpcvs
        if (LIOPCCGL) then
          ipbuf = 0
          ilenb = 0
          call MIOREAD (NPCCGL,jk+2,ilenb,ipbuf,'WAIT')
        else
          ipbuf = 1
          zp(1:kdprob,ipbuf) = VCGLPC(:,jk)
        endif

        if (LIOWKCGL) then
          iqbuf = MIOGETFB (NWKCGL,jk)
        else
          iqbuf = 1
        endif

        do ji=1,kdprob
          pq(ji,iqbuf) = zp(ji,ipbuf)*sqrt(zlam(jk)-1.)
        ENDDO

        if (LIOPCCGL) icount = MIODONE (NPCCGL,jk+2)

        if (LIOWKCGL) then
          iwbuf = 0
          ilenb = kdprob
          call MIOWRITE (NWKCGL,jk,ilenb,iwbuf,'WAIT')
          icount = MIODONE (NWKCGL,jk)
        else
          VCGLWK(:,jk) = pq(1:kdprob,iqbuf)
        endif
      ENDDO


!--- copy and transform eigenvectors of preconditioned Hessian

      do jk=1,invecs
        if (LIOEVCGL) then
          iybuf = 0
          ilenb = 0
          call MIOREAD (NEVCGL,jk+2,ilenb,iybuf,'WAIT')
        else
          iybuf = 1
          py(1:kdprob,iybuf) = VCGLEV(:,jk)
        endif

        if (LIOWKCGL) then
          iqbuf = MIOGETFB (NWKCGL,jk+inpcvs)
        else
          iqbuf = 1
        endif

        do ji=1,kdprob
          pq(ji,iqbuf) = py(ji,iybuf)*sqrt(zlam(jk+inpcvs)-1.)
        ENDDO
        if (LIOEVCGL) icount = MIODONE (NEVCGL,jk+2)

        if (LMPCGL) call precond (kdprob,pq(1,iqbuf),1)

        if (LIOWKCGL) then
          iwbuf = 0
          ilenb = kdprob
          call MIOWRITE (NWKCGL,jk+inpcvs,ilenb,iwbuf,'WAIT')
          icount = MIODONE (NWKCGL,jk+inpcvs)
        else
          VCGLWK(:,jk+inpcvs) = pq(1:kdprob,iqbuf)
        endif
      ENDDO


!---  form the inner matrix for the Shermann-Morrison-Woodbury inversion

      do jj=1,invtot
        if (LIOWKCGL) then
          iqbuf = 0
          ilenb = 0
          call MIOREAD (NWKCGL,jj,ilenb,iqbuf,'WAIT')
        else
          iqbuf = 1
          pq(1:kdprob,iqbuf) = VCGLWK(:,jj)
        endif

        do jk=1,kdprob
          zp(jk,1) = pq(jk,iqbuf)
        ENDDO

        if (LIOWKCGL) icount = MIODONE(NWKCGL,jj)

        do ji=jj,invtot
          if (LIOWKCGL) then
            iqbuf = 0
            ilenb = 0
            call MIOREAD (NWKCGL,ji,ilenb,iqbuf,'WAIT')
          else
            iqbuf = 1
            pq(1:kdprob,iqbuf) = VCGLWK(:,ji)
          endif

          zmat(ji,jj) = 0.
          do jk=1,kdprob
            zmat(ji,jj) = zmat(ji,jj) + zp(jk,1)*pq(jk,iqbuf)
          ENDDO

          if (LIOWKCGL) icount = MIODONE(NWKCGL,ji)
        ENDDO

        zmat(jj,jj) = zmat(jj,jj) + 1.
      ENDDO


!--- Cholesky decompose

      info = 0
      call F07FDF ('L',invtot,zmat,kmxvec,info)

      if (info.ne.0) then
        write (NULERR,*)
     &   'xformuv: error computing Cholesky decomposition'
        write (NULERR,*) 'F07FDF returns info=',info
        call ABOR1('xformuv: error computing Cholesky decomposition')
      endif


!--- transform vectors

      do ji=1,invtot
        if (LIOWKCGL) then
          iqbuf = 0
          ilenb = 0
          call MIOREAD (NWKCGL,ji,ilenb,iqbuf,'WAIT')
        else
          iqbuf = 1
          pq(1:kdprob,iqbuf) = VCGLWK(:,ji)
        endif

        do jk=1,kdprob
          zp(jk,1) = pq(jk,iqbuf)
        ENDDO

        if (LIOWKCGL) icount = MIODONE (NWKCGL,ji)

        do jm=1,ji-1
          if (LIOWKCGL) then
            iqbuf = 0
            ilenb = 0
            call MIOREAD (NWKCGL,jm,ilenb,iqbuf,'WAIT')
          else
            iqbuf = 1
            pq(1:kdprob,iqbuf) = VCGLWK(:,jm)
          endif

          do jk=1,kdprob
            zp(jk,1) = zp(jk,1) - zmat(ji,jm)*pq(jk,iqbuf)
          ENDDO

          if (LIOWKCGL) icount = MIODONE (NWKCGL,jm)
        ENDDO

        if (LIOWKCGL) then
          iqbuf = MIOGETFB (NWKCGL,ji)
        else
          iqbuf = 1
        endif

        do jk=1,kdprob
          pq(jk,iqbuf) = zp(jk,1)/zmat(ji,ji)
        ENDDO

        if (LIOWKCGL) then
          iwbuf = 0
          ilenb = kdprob
          call MIOWRITE (NWKCGL,ji,ilenb,iwbuf,'WAIT')
          icount = MIODONE (NWKCGL,ji)
        else
          VCGLWK(:,ji) = pq(:,iqbuf)
        endif
      ENDDO


!--- estimate missing part of spectrum

      call setran
      call gasdev (zchi,NVADIM)

      do ji=1,NVADIM
        zchi(ji) = zchi(ji) + pchi(ji)
      enddo

      do ji=1,NVADIM
        if (scalp(ji).eq.0.) then
          zchi(ji) = 0.
        else
          zchi(ji) = zchi(ji)/scalpsqrt(ji)
        endif
      enddo

      indic = 4
      call sim4d (indic,kdprob,zchi,zdummy,zgrad,999)

      do ji=1,NVADIM
        zchi (ji) =     zchi (ji)*scalpsqrt(ji)
        zgrad(ji) = 0.5*zgrad(ji)*scalpsqrt(ji)
      enddo

      zyty = 0.
      zyts = 0.
      do ji=1,NVADIM
        zchi (ji) = zchi (ji) - pchi (ji)
        zgrad(ji) = zgrad(ji) - pgrad(ji)
        zyty = zyty + zgrad(ji)*zgrad(ji)
        zyts = zyts + zgrad(ji)*zchi (ji)
      enddo

      zytvvty = 0.
      do jj=1,invtot
        if (LIOWKCGL) then
          iqbuf = 0
          ilenb = 0
          call MIOREAD (NWKCGL,jj,ilenb,iqbuf,'WAIT')
        else
          iqbuf = 1
          pq(1:kdprob,iqbuf) = VCGLWK(:,jj)
        endif

        zvty = 0.
        do ji=1,NVADIM
          zvty = zvty + pq(ji,iqbuf)*zgrad(ji)
        enddo

        zytvvty = zytvvty + zvty*zvty
        if (LIOWKCGL) icount = MIODONE (NWKCGL,jj)
      enddo

!--- zfudge tries to compensate for the effect of narrower correlation
!--- structure for analysis error

      zfudge = 10.0

      zalpha = zfudge*zyts/(zyty-zytvvty)

      write (NULOUT,*) 'Multiplying analysis error variances by ',
     &                 zalpha,' to account for unknown eigenvectors.'
      write (NULOUT,*) '(For safety, this factor will be limited to '//
     &                 'lie between 1. and 1.)'

      zalpha = max( min(zalpha,1.0) , 1.0 )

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

      do jj=1,invtot
        MCGLVEC = jj

        if (LIOWKCGL) then
          iqbuf = 0
          ilenb = 0
          call MIOREAD (NWKCGL,jj,ilenb,iqbuf,'WAIT')
        else
          iqbuf = 1
          pq(1:kdprob,iqbuf) = VCGLWK(:,jj)
        endif

        do jk=1,kdprob
          if (scalp(jk).eq.0.) then
            py(jk,1) = 0.
          else
            py(jk,1) = pq(jk,iqbuf)/scalpsqrt(jk)
          endif
        ENDDO
        if (LIOWKCGL) icount = MIODONE (NWKCGL,jj)

        call CAIN (kdprob,py)

        LSUBFG = .false.
        call CHAVARIN
        LSUBFG = .true.

        call STEPO ('0AA00B000')

        if (LWRIEVEC) then
          LTWCGL = .true.
          llfdbop = LFDBOP
          LFDBOP = .false.
          call wrmlpp ('?')
          LTWCGL = .false.
          LFDBOP = llfdbop
        endif
      ENDDO

!--- scale the variances to account for the missing part of the spectrum

      call scaleae (zalpha)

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
