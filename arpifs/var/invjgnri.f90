      subroutine invjgnri (px,prhs,keq,kmaxiter,pgreduc)

!-----------------------------------------------------------------------

!  *INVJGNRI* - Inverts STEPO('0AA00XAG0')

!  Purpose
!  -------
!      To invert the multiplication by the background errors.
!      This is needed because spectral aliasing means that
!      STEPO('0AA00GAG0') is only an approximate inverse.

!  Interface
!  ---------
!      CALL invjgnri (px,prhs,keq,kmaxiter,pgreduc)

!  Explicit Arguments
!   ------------------
!            px      = first guess at solution
!            prhs    = right hand sides
!            keq     = dimension of the problem
!            kmaxiter = maximum number of iterations to be performed
!            pgreduc = required reduction in residual norm

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See "Lecture Notes on Iterative Methods" Henk A. Van der Vorst

!     Externals.
!     ----------
!          YOM_DISTRIBUTED_VECTORS
!          CAIN
!          CAININ
!          LCZTOIFS
!          STEPO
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
      USE YOMCAIN  , ONLY : CAIN, CAININ
      USE YOM_DISTRIBUTED_VECTORS
      USE YOM_LCZTOIFS

      IMPLICIT NONE

      REAL,    INTENT(in)                    :: pgreduc
      REAL,    INTENT(inout), DIMENSION(keq) :: prhs
      REAL,    INTENT(out),   DIMENSION(keq) :: px
      INTEGER, INTENT(in)                    :: kmaxiter,keq

      INTEGER                              :: iter
      REAL                                 :: zalpha,zeps,zdelta,zrok
      REAL, DIMENSION(keq)                 :: zwork1,zwork2
      TYPE (distributed_vector)            :: zx,zrhs,zp,zq,zr,zs

      if (DOT_PRODUCT (prhs,prhs) .EQ. 0.) then
        px(:) = 0.
        RETURN
      endif

      call ALLOCATE_VECTOR (zx,keq)
      call ALLOCATE_VECTOR (zrhs,keq)
      call ALLOCATE_VECTOR (zp,keq)
      call ALLOCATE_VECTOR (zq,keq)
      call ALLOCATE_VECTOR (zr,keq)
      call ALLOCATE_VECTOR (zs,keq)

! switch to a Euclidean space

      call LCZTOIFS (2,prhs,zwork1)
      zrhs = zwork1(:)

! initial guess

      call CAIN (prhs)
      call STEPO('0AA00GAG0')
      call CAININ (zwork1)
      call LCZTOIFS (2,zwork1,zwork2)
      zx = zwork2(:)

! initial residual, etc.

      call CAIN (zwork1)
      call STEPO('0AA00XAG0')
      call CAININ (zwork1)
      call LCZTOIFS (2,zwork1,zwork2)
      zr = zrhs - zwork2(:)

      zwork1(:) = zr
      call LCZTOIFS (1,zwork1,zwork2)
      call CAIN (zwork2)
      call STEPO('0AA00GAG0')
      call CAININ (zwork1)
      call LCZTOIFS (2,zwork1,zwork2)
      zp = zwork2(:)
      zs = zp

      zeps = DOT_PRODUCT (zr,zs)

      write (NULOUT,*) 'invjgnri: initial residual=',zeps
      zrok = pgreduc*pgreduc*zeps

      iter=1
      iter_loop: DO
        zwork1(:) = zp
        call LCZTOIFS (1,zwork1,zwork2)
        call CAIN (zwork2)
        call STEPO('0AA00XAG0')
        call CAININ (zwork1)
        call LCZTOIFS (2,zwork1,zwork2)
        zq = zwork2(:)

        zalpha = zeps / DOT_PRODUCT(zp,zq)

        zx = zx + zalpha*zp
        zr = zr - zalpha*zq

        zdelta = zeps
        zwork1(:) = zr
        call LCZTOIFS (1,zwork1,zwork2)
        call CAIN (zwork2)
        call STEPO('0AA00GAG0')
        call CAININ (zwork1)
        call LCZTOIFS (2,zwork1,zwork2)
        zs = zwork2(:)

        zeps = DOT_PRODUCT (zr,zs)

        if (zeps.le.zrok) then
          EXIT iter_loop
        else if (iter.ge.kmaxiter) then
          write (NULOUT,*) 'invjgnri: WARNING - reached iteration limit'
          EXIT iter_loop
        endif

        zp = zs + (zeps/zdelta)*zp

        iter = iter+1
      ENDDO iter_loop

      write (NULOUT,*) 'invjgnri: final residual=',zeps, ' after ',iter,
     &                 ' iterations'

      zwork1(:) = zx
      call LCZTOIFS (1,zwork1,px)
      call DEALLOCATE_VECTOR (zx)
      call DEALLOCATE_VECTOR (zrhs)
      call DEALLOCATE_VECTOR (zp)
      call DEALLOCATE_VECTOR (zq)
      call DEALLOCATE_VECTOR (zr)
      call DEALLOCATE_VECTOR (zs)

      RETURN
      END SUBROUTINE invjgnri
