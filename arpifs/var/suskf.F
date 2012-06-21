      subroutine suskf

!-----------------------------------------------------------------------
!   SUSKF - Setup for the Simplified Kalman Filter

!   Purpose.
!   -------- 

!   Interface.
!   ----------
!      CALL SUSKF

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
!       Original   97-01-16

!-----------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,SCALPSQRT
      USE YOMJG    , ONLY : LSUBFG
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMSKF   , ONLY : LSKF     ,LWRISKF  ,NSKFVECS ,NWRISKF  ,
     &            SKFPRJ   ,SKFMAT
      USE YOMDYN   , ONLY : TSTEP
      USE YOMOP    , ONLY : CFNSKFY  ,CFNSKFZ

      implicit logical (l)
#include "namskf.h"

      REAL zave3d(NFLSUR,NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS3D),
     &     zave2d(NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS2D)
      REAL, ALLOCATABLE, DIMENSION(:,:) :: zyvecs,zzvecs,zproj,
     &                                     zcoeff,zaa
      REAL, ALLOCATABLE, DIMENSION(:)   :: zlam,zwks1,zwks2,zpinvy
      character*16 clfile

      INTERFACE
#include "readvec.h"
      END INTERFACE

!       1. Set default values

      LSKF     =.false.
      LWRISKF  =.false.
      NSKFVECS =10
      NWRISKF  = 6*3600/TSTEP

!       2. Read the Namelist

      CALL POSNAM(NULNAM,'NAMSKF')
      READ (NULNAM,NAMSKF)
      WRITE(NULOUT,NAMSKF)

      IF (.not.LSKF) RETURN

      WRITE (NULOUT,'(//'' Simplified Kalman Filter''/' //
     &                 ''' ------------------------''/)')

!       3. Allocate Arrays

      itrilen = (NSKFVECS*(NSKFVECS+1))/2
      ALLOCATE (SKFPRJ(NVADIM,NSKFVECS))
      WRITE(NULOUT,9990) 'SKFPRJ   ',SIZE(SKFPRJ),SHAPE(SKFPRJ)
      ALLOCATE (SKFMAT(itrilen))
      WRITE(NULOUT,9990) 'SKFMAT   ',SIZE(SKFMAT),SHAPE(SKFMAT)

      ALLOCATE (zyvecs(NVADIM,NSKFVECS))
      ALLOCATE (zzvecs(NVADIM,NSKFVECS))
      ALLOCATE (zproj (NSKFVECS,NSKFVECS))
      ALLOCATE (zpinvy(itrilen))
      ALLOCATE (zcoeff(itrilen,itrilen))
      ALLOCATE (zaa   (itrilen,itrilen))
      ALLOCATE (zwks1 (itrilen))
      ALLOCATE (zwks2 (itrilen))
      ALLOCATE (zlam  (NSKFVECS))

!       4. read vectors and eigenvalues

      do jvec=1,NSKFVECS

        clfile = CFNSKFY
        write(clfile(7:9),'(I3.3)') jvec
        call readvec (clfile,zritz)
        zlam(jvec) = zritz

        call CAININ (NVADIM,zyvecs(:,jvec))

        clfile = CFNSKFZ
        write(clfile(7:9),'(I3.3)') jvec
        call readvec (clfile)

        call CAININ (NVADIM,zzvecs(:,jvec))
      enddo

      WRITE (NULOUT,*) 'Eigenvalues are: ',zlam(1:NSKFVECS)

!       5. Construct the matrix whose element (i,j) is y_i^T inv(P) y_j

      i=0
      do jj=1,NSKFVECS
        do ji=1,jj
          i=i+1
          call SCAAS (NVADIM,zyvecs(:,ji),zzvecs(:,jj),zpinvy(i))
          zpinvy(i) = zpinvy(i)/zlam(jj)
        enddo
      enddo

!       6. Apply the change of variable

      do jj=NVAFRE+1,NSEFRE
        zave3d(:,jj,:) = SPA3(:,NSPINDX(jj),:)
      enddo

      do jj=NVAFRE+1,NSEFRE
        zave2d(jj,:) = SPA2(NSPINDX(jj),:)
      enddo
      LSUBFG = .false.

      do jvec=1,NSKFVECS
        do jj=NVAFRE+1,NSEFRE
          SPA3(:,NSPINDX(jj),:) = 0.
          SPA2(  NSPINDX(jj),:) = 0.
        enddo

        call CAIN   (NVADIM,zyvecs(:,jvec))
        LSKF=.false.
        call CHAVAR
        LSKF=.true.
        call CAININ (NVADIM,zyvecs(:,jvec))
        zyvecs(:,jvec) = zyvecs(:,jvec)*scalpsqrt(:)
      enddo

      LSUBFG = .true.

      do jj=NVAFRE+1,NSEFRE
        SPA3(:,NSPINDX(jj),:) = zave3d(:,jj,:)
        SPA2(  NSPINDX(jj),:) = zave2d(  jj,:)
      enddo

!       7. Generate Orthonormal vectors

      SKFPRJ(:,:) = zyvecs(:,:)
      call ORTHNORM (SKFPRJ,NVADIM,NSKFVECS)

!       8. Project onto the orthonormal basis

      do jj=1,NSKFVECS
        do ji=1,NSKFVECS
          zproj(ji,jj) = DOT_PRODUCT(SKFPRJ(:,ji),zyvecs(:,jj))
        enddo
      enddo 

!       9. Solve for the coefficients of C

      iij=0
      do jj=1,NSKFVECS
        do ji=1,jj
          iij=iij+1
          ilm=0
          do jm=1,NSKFVECS
            do jl=1,jm-1
              ilm=ilm+1
              zcoeff(iij,ilm) = zproj(jl,ji)*zproj(jm,jj)
     &         +zproj(jm,ji)*zproj(jl,jj)
            enddo
            ilm=ilm+1
            zcoeff(iij,ilm) = zproj(jm,ji)*zproj(jm,jj)
          enddo
        enddo
      enddo

      ifail=0
      call F04ATF (zcoeff,itrilen,zpinvy,itrilen,SKFMAT,
     &             zaa,itrilen,zwks1,zwks2,ifail)

!       9.5 Print the matrix

      write (NULOUT,'('' Inverse of the background error covariance '//
     &                  'matrix for the unstable subspace:'')')

      i=0
      do jj=1,NSKFVECS
        do ji=1,jj
          i=i+1
          zproj(ji,jj) = SKFMAT(i)
        enddo
      enddo

      do jj=1,NSKFVECS
        do ji=jj+1,NSKFVECS
          zproj(ji,jj) = zproj(jj,ji) 
        enddo
      enddo

      do ji=1,NSKFVECS
        write (NULOUT,'(100(1x,1PE8.1))') zproj(ji,:)
      enddo

!      10. Compute the Cholesky factorization C=U'U

      info=0
      call F07GDF ('U',NSKFVECS,SKFMAT,info)

      if (info.ne.0) then
        write (NULOUT,*) 'Error: Cholesky decomposition failed in suskf'
        call ABOR1 ('Cholesky decomposition failed in suskf')
      endif

!      10. Dealocate arrays

      DEALLOCATE (zyvecs)
      DEALLOCATE (zzvecs)
      DEALLOCATE (zproj )
      DEALLOCATE (zpinvy)
      DEALLOCATE (zcoeff)
      DEALLOCATE (zaa   )
      DEALLOCATE (zwks1 )
      DEALLOCATE (zwks2 )
      DEALLOCATE (zlam  )

      return
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
      end
