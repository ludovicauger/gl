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


      USE YOMDIM   , ONLY : NFLSUR   ,NSMAX    ,NSEFRE   ,NS3D     ,NS2D
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMLAP   , ONLY : NSPINDX
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM
      USE YOMJG    , ONLY : LSUBFG   ,LINVJGNRI
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMSKF   , ONLY : LSKF     ,LWRISKF  ,NSKFVECS ,NWRISKF  ,
     &            SKFROT   ,SKFMAT   ,CINSKFY  ,CINSKFZ
      USE YOMDYN   , ONLY : TSTEP
      USE YOMOP    , ONLY : CFNSKFY  ,CFNSKFZ
      USE YOMCAIN  , ONLY : CAIN     ,CAININ
      USE YOM_DISTRIBUTED_VECTORS
      USE YOM_LCZTOIFS

      IMPLICIT NONE
#include "namskf.h"

      REAL zave3d(NFLSUR,NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS3D),
     &     zave2d(NVAFRE+(1-NVAFRE/NSEFRE):NSEFRE,NS2D)
      REAL, ALLOCATABLE, DIMENSION(:,:) :: zU,zmat
      REAL, ALLOCATABLE, DIMENSION(:)   :: zlam,zwork1,zwork2
      TYPE(distributed_vector), ALLOCATABLE :: zzvecs(:)
      TYPE(distributed_vector)              :: zworkdv
      character*16 clfile
      INTEGER ji,jj,jvec,istart,iend,itries,jtry,info
      REAL zritz,zps,zalpha
      LOGICAL llinv

      INTERFACE
#include "readvec.h"
      END INTERFACE

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!       1. Set default values

      LSKF     =.false.
      LWRISKF  =.false.
      NSKFVECS =10
      NWRISKF  = 6*3600/TSTEP
      CINSKFY  = CFNSKFY
      CINSKFZ  = CFNSKFZ

!       2. Read the Namelist

      CALL POSNAM(NULNAM,'NAMSKF')
      READ (NULNAM,NAMSKF)
      WRITE(NULOUT,NAMSKF)

      IF (.not.LSKF) RETURN

      WRITE (NULOUT,'(//'' Simplified Kalman Filter''/' //
     &                 ''' ------------------------''/)')

!       3. Allocate Arrays

      ALLOCATE (SKFMAT(NSKFVECS))
      ALLOCATE (SKFROT(NSKFVECS))
      DO JJ=1,NSKFVECS
        CALL ALLOCATE_VECTOR (SKFMAT(JJ),NVADIM)
        CALL ALLOCATE_VECTOR (SKFROT(JJ),NVADIM)
      ENDDO

      ALLOCATE (zzvecs(NSKFVECS))
      DO jvec=1,NSKFVECS
        CALL ALLOCATE_VECTOR (zzvecs(jvec),NVADIM)
      ENDDO
      CALL ALLOCATE_VECTOR (zworkdv,NVADIM)
      ALLOCATE (zU     (NSKFVECS,NSKFVECS))
      ALLOCATE (zmat   (NSKFVECS,NSKFVECS))
      ALLOCATE (zlam   (NSKFVECS))
      ALLOCATE (zwork1 (NSKFVECS))
      ALLOCATE (zwork2 (NSKFVECS))

!       4. read vectors and eigenvalues

      do jvec=1,NSKFVECS
        clfile = CINSKFY
        write(clfile(7:9),'(I3.3)') jvec
        call readvec (clfile,zritz)
        zlam(jvec) = zritz

        call CAININ (SKFROT(jvec))

        clfile = CINSKFZ
        write(clfile(7:9),'(I3.3)') jvec
        call readvec (clfile)

        call CAININ (zworkdv)
        call LCZTOIFS (4,zworkdv,zzvecs(jvec))
        zzvecs(jvec) = zzvecs(jvec)/zlam(jvec)
      enddo

      WRITE (NULOUT,*) 'Eigenvalues are: ',zlam(1:NSKFVECS)

!       5. Apply the change of variable (to Euclidean control space)

      do jj=NVAFRE+1,NSEFRE
        zave3d(:,jj,:) = SPA3(:,NSPINDX(jj),:)
      enddo

      do jj=NVAFRE+1,NSEFRE
        zave2d(jj,:) = SPA2(NSPINDX(jj),:)
      enddo

      LSUBFG = .false.
      LSKF   = .false.
      LLINV  = LINVJGNRI
      LINVJGNRI = .true.

      do jvec=1,NSKFVECS
        do jj=NVAFRE+1,NSEFRE
          SPA3(:,NSPINDX(jj),:) = 0.
          SPA2(  NSPINDX(jj),:) = 0.
        enddo

        call CAIN   (SKFROT(jvec))
        call CHAVAR
        call CAININ (zworkdv)
        call LCZTOIFS (2,zworkdv,SKFROT(jvec))

        do jj=NVAFRE+1,NSEFRE
          SPA3(:,NSPINDX(jj),:) = 0.
          SPA2(  NSPINDX(jj),:) = 0.
        enddo

        call CAIN (zzvecs(jvec))
        call CHAVARINAD
        call CAININ   (zworkdv)
        call LCZTOIFS (1,zworkdv,zzvecs(jvec))
      enddo

      LSUBFG = .true.
      LSKF   = .true.
      LINVJGNRI = LLINV

      do jj=NVAFRE+1,NSEFRE
        SPA3(:,NSPINDX(jj),:) = zave3d(:,jj,:)
        SPA2(  NSPINDX(jj),:) = zave2d(  jj,:)
      enddo

!       6. Generate the Housholder transformations which rotate
!          coordinates so that SKFROT is upper triangular. Save
!          this upper triangle in zU and replace SKFROT with the
!          vectors which define the Householder transformations.

      do jj=1,NSKFVECS
        zwork1(1:jj) = dvsection (SKFROT(jj),1,jj)
        zps = DOT_PRODUCT(SKFROT(jj),SKFROT(jj))
     &       -DOT_PRODUCT(zwork1(1:jj),zwork1(1:jj))

        if (zwork1(jj).LT.0.) then
          zU(jj,jj) = -sqrt(zps+zwork1(jj)*zwork1(jj))
        else
          zU(jj,jj) =  sqrt(zps+zwork1(jj)*zwork1(jj))
        endif

        zwork1(jj) = zwork1(jj) - zU(jj,jj)

        zps = zps + zwork1(jj)*zwork1(jj)

        if (jj.ge.SKFROT(jj)%local_start .and.
     &      jj.le.SKFROT(jj)%local_end        )
     &    SKFROT(jj)%local(jj) = zwork1(jj)

        istart = MAX(jj,SKFROT(jj)%local_start)
        iend   = SKFROT(jj)%local_end
        SKFROT(jj)%local(istart:iend) =
     &    SKFROT(jj)%local(istart:iend)*sqrt(2.0/zps)

        zU(1:jj-1,jj) = zwork1(1:jj-1)

        do ji=jj+1,NSKFVECS
          zps = DOT_PRODUCT (SKFROT(ji),SKFROT(jj))
          if (jj.gt.1) then
            zwork2(1:jj-1) = dvsection (SKFROT(ji),1,jj-1)
            zps = zps - DOT_PRODUCT (zwork1(1:jj-1),zwork2(1:jj-1))
          endif
          istart = MAX(jj,SKFROT(ji)%local_start)
          iend   = SKFROT(ji)%local_end
          SKFROT(ji)%local(istart:iend) = SKFROT(ji)%local(istart:iend)
     &                               -zps*SKFROT(jj)%local(istart:iend)
        enddo
      enddo

!          explicitly zero the low elements

      do jj=2,NSKFVECS
        istart = SKFROT(jj)%local_start
        iend   = MIN(jj-1,SKFROT(jj)%local_end)
        SKFROT(jj)%local(istart:iend) = 0.
      enddo

!       7. Rotate the 'z' vectors

      do jj=1,NSKFVECS
        do ji=1,NSKFVECS
          zps = DOT_PRODUCT (zzvecs(ji),SKFROT(jj))
          istart = MAX(jj,zzvecs(ji)%local_start)
          iend   = zzvecs(ji)%local_end
          zzvecs(ji)%local(istart:iend) = zzvecs(ji)%local(istart:iend)
     &                               -zps*SKFROT(jj)%local(istart:iend)
        enddo
      enddo

!       8. Solve for the elements of the inverse covariance matrix

      do jj=1,NSKFVECS
        SKFMAT(jj) = zzvecs(jj)
        do ji=1,jj-1
          SKFMAT(jj)%local(:) = SKFMAT(jj)%local(:)
     &                         -SKFMAT(ji)%local(:)*zU(ji,jj)
        enddo
        SKFMAT(jj) = SKFMAT(jj)/zU(jj,jj)
      enddo

!       9. Calculate Cholesky decomposition of E - alpha*transpose(F)*F
!          where alpha is chosen to ensure positive definiteness

      WRITE (NULOUT,*) 'Inverse covariance matrix for the subspace:'
      do jj=1,NSKFVECS
        zU(:,jj) = dvsection (SKFMAT(jj),1,NSKFVECS)
        WRITE (NULOUT,*) 'column ',jj,':'
        WRITE (NULOUT,*) zU(:,jj)
        if (zU(jj,jj).le.0.) then
          write (NULOUT,*) 'Error: non-positive diagonal element'
          call ABOR1 ('SUSKF: non-positive diagonal element')
        endif
      enddo

!       8.5 Explicitly symmetrize

      do jj=1,NSKFVECS
        do ji=1,jj-1
          zU(ji,jj) = 0.5*(zU(ji,jj) + zU(jj,ji))
          zU(jj,ji) = zU(ji,jj)
        enddo
      enddo

      itries=4
      zalpha = 1.0
      DO jtry=1,itries+1

        do jj=1,NSKFVECS
          istart = SKFMAT(jj)%local_start
          iend   = MIN(jj,SKFMAT(jj)%local_end)
          SKFMAT(jj)%local(istart:iend) = zU(istart:iend,jj)
          zwork1(:) = dvsection (SKFMAT(jj),1,NSKFVECS)
          do ji=1,jj
            zwork2 = dvsection (SKFMAT(ji),1,NSKFVECS)
            zwork1(ji) = zwork1(ji) 
     &         - DOT_PRODUCT(SKFMAT(jj),SKFMAT(ji))
     &         + DOT_PRODUCT(zwork1,zwork2)
            if (ji.ge.SKFMAT(jj)%local_start .and.
     &          ji.le.SKFMAT(jj)%local_end        )
     &        SKFMAT(jj)%local(ji) = zwork1(ji)
          enddo
        enddo

        do jj=1,NSKFVECS
          zmat(1:jj,jj) = dvsection (SKFMAT(jj),1,jj)
        enddo

        info=0
        call F07FDF ('U',NSKFVECS,zmat,NSKFVECS,info)

        do jj=1,NSKFVECS
         istart = SKFMAT(jj)%local_start
         iend   = MIN(jj,SKFMAT(jj)%local_end)
         SKFMAT(jj)%local(istart:iend) = zmat(istart:iend,jj)
        enddo

        if (info.eq.0) then
          EXIT
        else if (info.gt.0 .and. jtry.le.itries) then
          zalpha = zalpha*0.5
          if (jtry.eq.itries) zalpha=0.
          write (NULOUT,*) 'Warning: reducing x-correlations by ',zalpha
          do jj=1,NSKFVECS
            istart = MAX (NSKFVECS+1,SKFMAT(jj)%local_start)
            iend   = SKFMAT(jj)%local_end
            SKFMAT(jj)%local(istart:iend) =
     &           zalpha * SKFMAT(jj)%local(istart:iend)
          enddo
        else
          write (NULOUT,*) 'Error: Cholesky decomp. failed in suskf'
          call ABOR1 ('Cholesky decomposition failed in suskf')
        endif
      ENDDO

!      10. Dealocate arrays

      DO jvec=1,NSKFVECS
        CALL DEALLOCATE_VECTOR (zzvecs(jvec))
      ENDDO
      CALL DEALLOCATE_VECTOR (zworkdv)
      DEALLOCATE (zzvecs)
      DEALLOCATE (zU    )
      DEALLOCATE (zmat  )
      DEALLOCATE (zlam  )
      DEALLOCATE (zwork1)
      DEALLOCATE (zwork2)

      return
      end
