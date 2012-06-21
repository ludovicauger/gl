      subroutine preppcm

!-----------------------------------------------------------------------
!   PREPPCM - Calculates the preconditioner for 'congrad'

!   Purpose.
!   -------- 

!   Interface.
!   ----------
!      CALL PREPPCM

!      Implicit input:  Vectors in CINCGL

!      Implicit output: Eigenvalues and eigenvectors of the
!                       preconditioner in CPCCGL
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
!       Original   94-05-03
!     L.Isaksen    95-06-06 : Reordering of spectral arrays
!     M.Fisher     95-11-24 : Read vectors in GRIB format
!     E.Andersson  96-08-01 : Precalculated SQRT(SCALP)
!     M. Fisher    96-08-01 : Optionally store vectors in memory
!     M. Fisher    97-11-26 : USE YOM_DISTRIBUTED_VECTORS

!-----------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMCT0   , ONLY : NPRINTLEV,LALLOPR
      USE YOMCVA   , ONLY : NVADIM   ,NVAFRE   ,SCALPSQRT
      USE YOMIOS   , ONLY : NWKCGL   ,NPCCGL   ,NBLCGL   ,NNBCGL
      USE YOMVAR   , ONLY : CFNPCV   ,NPCVECS  ,LMPCGL   ,LIOPCCGL ,
     &            LIOWKCGL
      USE YOMJG    , ONLY : LSUBFG   ,LINVJGNRI
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVCGL  , ONLY : VCGLPC   ,RCGLPC   ,VCGLWK   ,NVCGLPC
      USE YOMCAIN  , ONLY : CAININ
      USE YOM_DISTRIBUTED_VECTORS

      implicit logical (l)

      integer indarr(NPCVECS)
      real zp(NVADIM),zq(NBLCGL,NNBCGL),zr(NBLCGL,NNBCGL),
     &     zlam(NPCVECS),zU(NPCVECS,NPCVECS),
     &     zUUT(NPCVECS,NPCVECS),zwork(3*NPCVECS),
     &     zave3d(NFLSUR,NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS3D),
     &     zave2d(NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS2D)
      character*16 clfile
      double precision dlps

      INTERFACE
#include "readvec.h"
      END INTERFACE

      llp = NPRINTLEV.GE.1 .OR. LALLOPR
      iu = NULOUT


!--- assign work file

      if (LIOWKCGL) THEN
        call MIOSREC (NWKCGL,-1,-1,NPCVECS,0,0)
        call MIOBUFR (NWKCGL,NNBCGL,zq,zq,NBLCGL)
      else
        ALLOCATE (VCGLWK(NPCVECS))
        DO J=1,NPCVECS
          CALL ALLOCATE_VECTOR (VCGLWK(J),NVADIM)
        ENDDO
      endif


!--- save elements of SPA3 and SPA2

      do jk=1,NS3D
        do jj=NVAFRE+1,NSEFRE
          do ji=1,NFLSUR
            zave3d(ji,jj,jk) = SPA3(ji,NSPINDX(jj),jk)
          ENDDO
        ENDDO
      ENDDO

      do jk=1,NS2D
        do jj=NVAFRE+1,NSEFRE
          zave2d(jj,jk) = SPA2(NSPINDX(jj),jk)
        ENDDO
      ENDDO


!--- read vectors, apply change of variable and copy to work file

      LSUBFG = .false.
      LLINV  = LINVJGNRI
      LINVJGNRI = .true.

      do jvec=1,NPCVECS
        clfile = CFNPCV
        write(clfile(7:9),'(I3.3)') jvec
        call readvec (clfile)

        do jk=1,NS3D
          do jj=NVAFRE+1,NSEFRE
            do ji=1,NFLSUR
              SPA3(ji,NSPINDX(jj),jk)   = 0.
            enddo
          enddo
        enddo

        do jk=1,NS2D
          do jj=NVAFRE+1,NSEFRE
            SPA2(NSPINDX(jj),jk)   = 0.
          enddo
        enddo

        call CHAVAR
        call CAININ (zp)

        if (LIOWKCGL) then
          iqbuf = MIOGETFB (NWKCGL,jvec)
        else
          iqbuf = 1
        endif

        do ji=1,NVADIM
          zq(ji,iqbuf) = zp(ji)*scalpsqrt(ji)
        enddo

        if (LIOWKCGL) then
          iwbuf = 0
          ilenb = NVADIM
          call MIOWRITE (NWKCGL,jvec,ilenb,iwbuf,'WAIT')
          icount = MIODONE (NWKCGL,jvec)
        else
          VCGLWK(jvec) = zq(1:NVADIM,iqbuf)
        endif
      ENDDO

      LSUBFG = .true.
      LINVJGNRI = LLINV

!--- restore SPA3 and SPA2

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


!--- Perform Householder transformations to reduce the matrix of vectors
!--- to upper triangular

      do jj=1,NPCVECS
        if (LIOWKCGL) then
          iqbuf = 0
          ilenb = 0
          call MIOREAD (NWKCGL,jj,ilenb,iqbuf,'WAIT')
        else
          iqbuf = 1
          zq(1:NVADIM,iqbuf) = VCGLWK(jj) 
        endif

        dlps = 0d0
        do jk=jj+1,NVADIM
          dlps = dlps + zq(jk,iqbuf)*zq(jk,iqbuf)
        ENDDO

        if (zq(jj,iqbuf).lt.0.) then
          zU(jj,jj) = -sqrt(dlps+zq(jj,iqbuf)*zq(jj,iqbuf))
        else
          zU(jj,jj) =  sqrt(dlps+zq(jj,iqbuf)*zq(jj,iqbuf))
        endif

        zq(jj,iqbuf) = zq(jj,iqbuf) - zU(jj,jj)

        dlps = dlps + zq(jj,iqbuf)*zq(jj,iqbuf)

        do jk=jj,NVADIM
          zq(jk,iqbuf) = zq(jk,iqbuf)*sqrt(2./dlps)
          zp(jk) = zq(jk,iqbuf)
        ENDDO

        do jk=1,jj-1
          zU(jk,jj) = zq(jk,iqbuf)
        ENDDO

        if (LIOWKCGL) then
          iwbuf = 0
          ilenb = NVADIM
          call MIOWRITE (NWKCGL,jj,ilenb,iwbuf,'WAIT')
          icount = MIODONE (NWKCGL,jj)
        else
          VCGLWK(jj) = zq(1:NVADIM,iqbuf)
        endif

        do ji=jj+1,NPCVECS
          if (LIOWKCGL) then
            iqbuf = 0
            ilenb = 0
            call MIOREAD (NWKCGL,ji,ilenb,iqbuf,'WAIT')
          else
            iqbuf = 1
            zq(1:NVADIM,iqbuf) = VCGLWK(ji)
          endif

          dlps = 0d0
          do jk=jj,NVADIM
            dlps = dlps + zp(jk)*zq(jk,iqbuf)
          ENDDO

          do jk=jj,NVADIM
            zq(jk,iqbuf) = zq(jk,iqbuf) - dlps*zp(jk)
          ENDDO

          if (LIOWKCGL) then
            iwbuf = 0
            ilenb = NVADIM
            call MIOWRITE (NWKCGL,ji,ilenb,iwbuf,'WAIT')
            icount = MIODONE (NWKCGL,ji)
          else
            VCGLWK(ji) = zq(1:NVADIM,iqbuf)
          endif
        ENDDO
      ENDDO


!--- Multiply the upper triangle by its transpose and find eigenvectors
!--- and eigenvalues

      do jj=1,NPCVECS
        do ji=jj,NPCVECS
          zUUT(ji,jj) = 0.
          do jk=ji,NPCVECS
            zUUT(ji,jj) = zUUT(ji,jj) + zU(ji,jk)*zU(jj,jk)
          ENDDO
        ENDDO
      ENDDO

      ifail = 1
      call F02FAF ('V','L',NPCVECS,zUUT,NPCVECS,zlam,zwork,
     &             SIZE(zwork),ifail)
      if (ifail.ne.0) then
        write (NULOUT,*) 'preppcm: f02faf returned with ifail=',ifail
        call ABOR1 ('preppcm: f02faf returned non-zero return code')
      endif

!--- convert to eigenvalues of the preconditioner

      do jk=1,NPCVECS
        zlam(jk) = 1./(1.-zlam(jk))
      ENDDO

      write (NULOUT,*) 'preppcm: eigenvalues found are: ',
     &                 (zlam(ji),ji=1,NPCVECS)

!--- sort eigenvalues with positive eigenvalues after any negative
!--- eigenvalues and with positive eigenvalues sorted in decreasing
!--- order of abs(lambda-1)

      do ji=1,NPCVECS
        indarr(ji) = ji
      ENDDO

!--- straight insertion sort courtesy of Numerical Recipies

      do jj=2,NPCVECS
        za = zlam(jj)
        ik = indarr(jj)
        do ji=jj-1,1,-1
          if (zlam(ji).gt.0. .and.
     &     (abs(zlam(ji)-1.).ge.abs(za-1.) .or. za.le.0.)) goto 7400
          zlam(ji+1) = zlam(ji)
          indarr(ji+1) = indarr(ji)
        ENDDO
        ji = 0
 7400   zlam(ji+1) = za
        indarr(ji+1) = ik
      ENDDO

      inpcv = NPCVECS
 7600 if (zlam(inpcv).le.0.) then
        write (NULOUT,*) 'Warning - negative or zero eigenvalue: ',
     &   zlam(inpcv)
        inpcv = inpcv-1
        if (inpcv.eq.0) then
          write (NULOUT,*) 'preppcm: cannot form preconditioner - '//
     &     'no positive eigenvalues.'
          write (NULOUT,*)
     &     'preppcm: minimisation will not be preconditioned.'
          LMPCGL = .false.
          return
        endif
        goto 7600
      endif

      write (NULOUT,*)
     &       'Number of preconditioning vectors selected is ',inpcv

      write (NULOUT,*) 'preppcm: selected eigenvalues are: ',
     &                 (zlam(ji),ji=1,inpcv)


!--- write eigenvalues to preconditioner file

      if (LIOPCCGL) then
        call MIOSREC (NPCCGL,-1,-1,inpcv+2,0,0)
        call MIOBUFR (NPCCGL,NNBCGL,zr,zr,NBLCGL)

        ipbuf = MIOGETFB (NPCCGL,1)
        zr(1,ipbuf) = inpcv
        iwbuf = 0
        ilenb = 1
        call MIOWRITE (NPCCGL,1,ilenb,iwbuf,'WAIT')
        icount = MIODONE (NPCCGL,1)

        ipbuf = MIOGETFB (NPCCGL,2)
        zr(1:inpcv,ipbuf) = zlam(1:inpcv)
        iwbuf = 0
        ilenb = NVADIM
        call MIOWRITE (NPCCGL,2,ilenb,iwbuf,'WAIT')
        icount = MIODONE (NPCCGL,2)
      else
        ALLOCATE (VCGLPC(inpcv))
        DO i=1,inpcv
          CALL ALLOCATE_VECTOR (VCGLPC(i),NVADIM)
        ENDDO
        ALLOCATE (RCGLPC(inpcv))
        IF(LLP)WRITE(IU,9) 'RCGLPC   ',SIZE(RCGLPC   ),SHAPE(RCGLPC   )
        NVCGLPC = inpcv
        RCGLPC(:) = zlam(1:inpcv)
      endif

!--- apply Householder transformations to the eigenvectors to get the
!--- eigenvectors of the preconditioner

      if (LIOWKCGL) then
        call MIOSREC (NWKCGL,-1,0,NPCVECS,0,0)
        call MIOBUFR (NWKCGL,NNBCGL,zq,zq,NBLCGL)
      endif

      do jj=1,inpcv
        if (LIOWKCGL) then
          iqbuf = 0
          ilenb = 0
          call MIOREAD (NWKCGL,NPCVECS,ilenb,iqbuf,'WAIT')
        else
          iqbuf = 1
          zq(1:NVADIM,iqbuf) = VCGLWK(NPCVECS)
        endif

        if (LIOPCCGL) then
          ipbuf = MIOGETFB (NPCCGL,jj+2)
        else
          ipbuf = 1
        endif

        do jk=1,NPCVECS-1
          zr(jk,ipbuf) = zU(jk,indarr(jj))
        ENDDO

        zrn = zU(NPCVECS,indarr(jj))
        do jk=NPCVECS,NVADIM
          zr(jk,ipbuf) = -zq(NPCVECS,iqbuf)*zrn*zq(jk,iqbuf)
        ENDDO
        zr(NPCVECS,ipbuf) = zr(NPCVECS,ipbuf) + zrn

        if (LIOWKCGL) icount = MIODONE(NWKCGL,NPCVECS)

        do ji=NPCVECS-1,1,-1
          if (LIOWKCGL) then
            iqbuf = 0
            ilenb = 0
            call MIOREAD (NWKCGL,ji,ilenb,iqbuf,'WAIT')
          else
            iqbuf = 1
            zq(1:NVADIM,iqbuf) = VCGLWK(ji)
          endif

          dlps = 0d0
          do jk=ji,NVADIM
            dlps = dlps + zr(jk,ipbuf)*zq(jk,iqbuf)
          ENDDO

          do jk=ji,NVADIM
            zr(jk,ipbuf) = zr(jk,ipbuf) - dlps*zq(jk,iqbuf)
          ENDDO
          if (LIOWKCGL) icount = MIODONE (NWKCGL,ji)
        ENDDO

        dlps = 0d0
        do jk=1,NVADIM
          dlps = dlps + zr(jk,ipbuf)*zr(jk,ipbuf)
        ENDDO

        do jk=1,NVADIM
          zr(jk,ipbuf) = zr(jk,ipbuf)/sqrt(dlps)
        ENDDO

        if (LIOPCCGL) then
          iwbuf = 0
          ilenb = NVADIM
          call MIOWRITE (NPCCGL,jj+2,ilenb,iwbuf,'WAIT')
          icount = MIODONE (NPCCGL,jj+2)
        else
          VCGLPC(jj) = zr(1:NVADIM,ipbuf)
        endif
      ENDDO

      if (.NOT.LIOWKCGL) THEN
        DO J=1,NPCVECS
          CALL DEALLOCATE_VECTOR (VCGLWK(J))
        ENDDO
        DEALLOCATE (VCGLWK)
      endif

      NPCVECS = inpcv

 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      return
      end
