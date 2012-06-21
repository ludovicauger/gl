      subroutine pcgbfgs (px,prhs,keq,kmaxiter,pgreduc,
     +                    psy,kpdim,knp,kip,pscale,ldmpcgl)

!-----------------------------------------------------------------------

!  *PCGBFGS* - Solves OPM(px)=prhs

!  Purpose
!  -------
!      To solve OPM(px)=prhs using preconditioned conjugate gradients.
!      Preconditioning is done using the BFGS method.

!  Interface
!  ---------
!      CALL pcgbfgs (px,prhs,keq,kmaxiter,pgreduc,
!    +               psy,kpdim,knp,kip,pscale)

!  Explicit Arguments
!   ------------------
!            px      = first guess at solution
!            prhs    = right hand sides
!            keq     = dimension of the problem
!            kmaxiter = maximum number of iterations to be performed
!            pgreduc = required reduction in residual norm
!            psy     = array to hold BFGS pairs
!            kpdim   = maximum nuber of BFGS pairs
!            knp      = number of BFGS pairs
!                     (set to 0 first call, leave untouched thereafter)
!            kip      = index of last BFGS pair
!                     (set to 0 first call, leave untouched thereafter)
!            pscale  = Oren Spedicato coefficient
!                     (set to 1 first call, leave untouched thereafter)
!            ldmpgcl = T => use preppcm rather than scaled identity as
!                           the inner matrix of the bfgs preconditioner

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See "Lecture Notes on Iterative Methods" Henk A. Van der Vorst

!     Externals.
!     ----------
!          YOM_DISTRIBUTED_VECTORS
!          OPM
!          BFGS
!          ABOR1

!     Reference.
!     ----------
!     See documentation

!     Author.
!     -------
!        Mike Fisher *ECMWF*

!     Modifications.
!     --------------
!        Original : 97-11-14

!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT NONE

      REAL,    INTENT(in)    :: pgreduc
      REAL,    INTENT(inout) :: pscale
      INTEGER, INTENT(in)    :: kmaxiter,kpdim,keq
      INTEGER, INTENT(inout) :: knp,kip
      LOGICAL, INTENT(in)    :: ldmpcgl

      TYPE (distributed_vector),DIMENSION(kpdim,2),INTENT(inout) :: psy
      TYPE (distributed_vector), INTENT(inout) :: px
      TYPE (distributed_vector), INTENT(in)    :: prhs
 
      INTEGER :: j,inew,iysdim,iter
      REAL    :: zcalnew,zrho,zrhoold,zrok,zdot,zalpha,zps,zbeta

      TYPE (distributed_vector) zp,zq,zr,zw
      TYPE (distributed_vector), DIMENSION(MIN(kpdim,kmaxiter)) :: zy,zs

      call ALLOCATE_VECTOR (zp,keq)
      call ALLOCATE_VECTOR (zq,keq)
      call ALLOCATE_VECTOR (zr,keq)
      call ALLOCATE_VECTOR (zw,keq)

      DO j=1,MIN(kpdim,kmaxiter)
        call ALLOCATE_VECTOR (zy(j),keq)
        call ALLOCATE_VECTOR (zs(j),keq)
      ENDDO

      zcalnew=0.
      iysdim = MIN(kpdim,kmaxiter)

      if (DOT_PRODUCT (px,px) .ne. 0.) then
        call opm (keq,px,zr)
        zr%local(:) = prhs%local(:) - zr%local(:)
      else
        zr%local(:) = prhs%local(:)
      endif

      call bfgs (zr,zw,psy,kpdim,knp,kip,pscale,ldmpcgl)

      zrho=DOT_PRODUCT(zr,zw)
      zp%local(:) = zw%local(:)
      call opm (keq,zp,zq)
      zdot = DOT_PRODUCT(zr,zr)
      write (NULOUT,*) 'pcgbfgs: initial residual=',zdot
      zrok = pgreduc*pgreduc*zdot

      iter=1
      iter_loop: DO
        zalpha = zrho / DOT_PRODUCT(zp,zq)
        if(iter.le.iysdim) then
          zs(iter)%local(:) = px%local(:)
          zy(iter)%local(:) = zr%local(:)
        endif

        px%local(:) = px%local(:) + zalpha*zp%local(:)
        zr%local(:) = zr%local(:) - zalpha*zq%local(:)

        zdot = DOT_PRODUCT(zr,zr)
        write (NULOUT,*) 'pcgbfgs: iteration ',iter,' residual=',zdot

        if(iter.le.iysdim) then
          zs(iter)%local(:) = px%local(:) - zs(iter)%local(:)
          zy(iter)%local(:) = zy(iter)%local(:) - zr%local(:)
          zps = DOT_PRODUCT(zs(iter),zy(iter))
          if (zps.le.0.) then
            write (NULOUT,*) 'pcgbfgs error: zps=',zps
            call ABOR1('pcgbfgs: negative zps')
          endif
          zps = 1./SQRT(zps)
          zs(iter)%local(:) = zps*zs(iter)%local(:)
          zy(iter)%local(:) = zps*zy(iter)%local(:)
          zcalnew = zcalnew +1./DOT_PRODUCT(zy(iter),zy(iter))
        endif

        if (iter.ge.kmaxiter .or. DOT_PRODUCT(zr,zr) .le. zrok) then
          inew = MIN(iter,iysdim)
          pscale = (zcalnew+knp*pscale)/(knp+inew)
          do j=1,inew
            knp = min(kpdim,knp+1)
            kip = 1+mod(kip,kpdim)
            psy(kip,1)%local(:) = zs(j)%local(:)
            psy(kip,2)%local(:) = zy(j)%local(:)
          enddo
          DO j=1,MIN(kpdim,kmaxiter)
            call DEALLOCATE_VECTOR (zy(j))
            call DEALLOCATE_VECTOR (zs(j))
          ENDDO
          call DEALLOCATE_VECTOR (zp)
          call DEALLOCATE_VECTOR (zq)
          call DEALLOCATE_VECTOR (zr)
          call DEALLOCATE_VECTOR (zw)
          RETURN
        endif

        call bfgs (zr,zw,psy,kpdim,knp,kip,pscale,ldmpcgl)

        zrhoold = zrho
        zrho = DOT_PRODUCT(zr,zw)
        zbeta = zrho/zrhoold
        zp%local(:) = zw%local(:) + zbeta*zp%local(:)
        call opm(keq,zp,zq)
        iter = iter+1
      ENDDO iter_loop

      call DEALLOCATE_VECTOR (zp)
      call DEALLOCATE_VECTOR (zq)
      call DEALLOCATE_VECTOR (zr)
      call DEALLOCATE_VECTOR (zw)
      DO j=1,MIN(kpdim,kmaxiter)
        call DEALLOCATE_VECTOR (zy(j))
        call DEALLOCATE_VECTOR (zs(j))
      ENDDO

      RETURN
      END SUBROUTINE pcgbfgs
