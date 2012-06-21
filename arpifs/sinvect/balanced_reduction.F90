subroutine balanced_reduction (pkappa,kmaxit,kmaxevecs)

!-----------------------------------------------------------------------
!   Balanced_Reduction - Modified Lanczos algorithm to calculate
!                        balancing vectors for balance model reduction.

!   Purpose. Calculate balancing vectors for balance model reduction.
!   -------- 

!   Interface.
!   ----------
!      CALL BALANCED_REDUCTION (pkappa,kmaxit,kmaxevecs)

!      Explicit arguments: 

!      Inputs: pkappa       -- required precision for eigenvectors.
!              kmaxit       -- iteration stops if number of iterations
!                              exceeds this value.
!              kmaxevecs    -- iteration stops when this number of eigenpairs have converged
!      Outputs: kmaxit      -- the number of iterations actually performed
!               kmaxevecs   -- the number of eigenpairs actually converged

!      Implicit input:  SCALP from YOMCVA

!      Implicit output: Balancing vectors are written to svifs and svevo.

!   Externals.   OPK
!   ----------   SSTEQR/DSTEQR (LAPACK eigen-decomposition routine)
!                SPTSV/DPTSV   (LAPACK symmetric tri-diagonal solver)
!                ABOR1

!   Reference.
!   ----------
!       None yet!

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original      2003/03/25  (Based on CONGRAD)
!-----------------------------------------------------------------------

#include "tsmbkind.h"
#include "hugekind.h"

USE YOMCT0B  , ONLY : LECMWF
USE YOMCVA   , ONLY : SCALPSQRT_DV, RSCALPSQRT_DV
USE YOMLUN   , ONLY : NULOUT
USE YOMLCZ   , ONLY : L_SOS, L_EOFS
USE YOMMP    , ONLY : MYPROC
USE YOMGRB   , ONLY : NSEC1
USE YOMCT0   , ONLY : LOPDIS   ,LELAM
USE YOMCT1   , ONLY : N1POS    ,N1HIS    ,N1GDI    ,N1SDI
USE YOMVAR   , ONLY : NSIM4D
USE YOMMSC   , ONLY : N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE GFL_SUBS , ONLY : DEACT_CLOUD_GFL

USE CONTROL_VECTORS

IMPLICIT NONE

INTEGER_M,            INTENT(INOUT) :: kmaxit, kmaxevecs
REAL_B,               INTENT(IN)    :: pkappa

REAL_H :: dla

type(control_vector) zv(kmaxit+1),zz(kmaxit+1),zw
type(control_vector), allocatable :: zy(:), zx(:)

REAL_B :: z_beta(kmaxit+1), z_alpha(kmaxit), zbnds(kmaxit), &
        & zritz(kmaxit), zwork(kmaxit,4), ztheta(kmaxit), zsstwrk(2*kmaxit), &
        & z_ev_matrix(kmaxit,kmaxit)

!     LOCAL INTEGER SCALARS
INTEGER_M :: iter, j, jm, imaxevecs, ing, itheta1, ingood, ij, jk, iomaster, &
           & i_lun_x, i_lun_y, iret, info

!     LOCAL REAL SCALARS

REAL_B :: zeta, zbndlm, ztheta1

write (NULOUT,*) '---- Balanced Reduction Solver ----'

!--- Initialize YOMCT2

CALL SU2YOM

!     1.2  Allocate extra space for trajectory

IF (LECMWF) THEN
  CALL SUALLT
  IF (LELAM) CALL SUELLT
ENDIF

!     1.4 Trajectory computation (if LECMWF else -> cun1 : TB)

IF (LECMWF) THEN
  CALL SPNORM(0)
  WRITE(NULOUT,'('' >> Sub CUN2 : COMPUTE TRAJECTORY'')')
  N1HIS=1
  CALL CNT3
ENDIF

!*    2.1 Define parameters

NSIM4D=0
N1SDI=0
N1GDI=0
N1POS=0
LOPDIS=.false.

!     Re-set some variable used in the prognostic cloud scheme to
!     run TL and AD

CALL DEACT_CLOUD_GFL
CALL SUSLB


!--- allocate distributed storage

DO j=1,kmaxit+1
  CALL allocate_ctlvec(zz(j))
  CALL allocate_ctlvec(zv(j))
ENDDO

call allocate_ctlvec(zw)

!--- Generate initial Laczos vector

call SUPERT (zz(1),1.0_JPRB)

!--- Apply P (EOF matrix)

  L_EOFS=.true.
  CALL OPK (zz(1),zv(1))
  L_EOFS=.false.

!--- Calculate normalization factor (diagonal of the tri-diagonal matrix)

  z_beta(1) = SQRT(DOT_PRODUCT(zz(1),zv(1)))

!--- Normalize z and v

  zz(1)%data = zz(1)%data/z_beta(1)
  zv(1)%data = zv(1)%data/z_beta(1)

!--- 'zeta' is an upper bound on the relative error of the gradient.

zeta  = 1e-4_JPRB
ingood = 0

!--- Lanczos loop

iter=1
Lanczos_Loop: DO 

!--- Apply Q (Stochastic Optimal matrix)

  L_SOS=.true.
  CALL OPK (zv(iter),zw)
  L_SOS=.false.

!--- Calculate the off-diagonal of the tri-diagonal matrix

  z_alpha(iter) = DOT_PRODUCT (zv(iter),zw)

!--- Generate the next Lanczos vector

  zz(iter+1)%data = zw%data - z_alpha(iter)*zz(iter)%data
  IF (iter > 1) THEN
    zz(iter+1)%data = zz(iter+1)%data - z_beta(iter)*zz(iter-1)%data
  ENDIF

!--- P-orthogonalize against previous Lanczos vectors

  DO j=1,iter
    dla = DOT_PRODUCT (zz(iter+1),zv(j))
    zz(iter+1)%data = zz(iter+1)%data - dla*zz(j)%data
  ENDDO

!--- Apply P (EOF matrix)

  L_EOFS=.true.
  CALL OPK (zz(iter+1),zv(iter+1))
  L_EOFS=.false.

!--- Calculate normalization factor (diagonal of the tri-diagonal matrix)

  z_beta(iter+1) = SQRT(DOT_PRODUCT(zz(iter+1),zv(iter+1)))

!--- Normalize z and v

  zz(iter+1)%data = zz(iter+1)%data/z_beta(iter+1)
  zv(iter+1)%data = zv(iter+1)%data/z_beta(iter+1)

!--- Calculate eigenvalues of the tri-diagonal matrix

  zwork(1:iter  ,4) = z_alpha(1:iter)
  zwork(1:iter-1,1) = z_beta(2:iter)

  if (iter /= 1) then
    if (JPRB == N_DEFAULT_REAL_KIND) then
      call SSTEQR ('I',iter,zwork(1,4),zwork,z_ev_matrix,kmaxit,zsstwrk,info)
    else if (JPRB == N_DOUBLE_KIND) then
      call DSTEQR ('I',iter,zwork(1,4),zwork,z_ev_matrix,kmaxit,zsstwrk,info)
    else
      call ABOR1 ('REAL_B is neither default real nor double precision')
    endif

    if (info /= 0) then
      write (NULOUT,*) 'Error in balanced_reduction: SSTEQR/DSTEQR returned info=',info
      call ABOR1 ('BALANCED_REDUCTION: SSTEQR/DSTEQR returned non-zero info')
    endif
  else
    z_ev_matrix(1,1) = _ONE_
  endif

  zritz(1:iter) = zwork(1:iter,4)

  write (NULOUT,*) 'Balanced Reduction: ritz values are: ',zritz(1:iter)

!--- estimate error bounds

  zbndlm = zeta*zritz(iter)

  zbnds(1:iter) = abs(z_beta(iter+1)*z_ev_matrix(iter,1:iter))
  write (NULOUT,*) 'balanced reduction: error bounds are: ',zbnds(1:iter)

!--- Check for exploding or negative Ritz values

  if (ANY(zritz(1:iter) < _ZERO_)) then
    write (NULOUT,*) 'ABORTING: negative ritz value'
    CALL ABOR1 ('Negative ritz value')
  endif

  if (ingood > 0) then
    if (zritz(itheta1) > 1.01_JPRB*ztheta1) then
      write (NULOUT,*) 'ABORTING: ritz values exploding'
      write (NULOUT,*) 'leading ritz value=',zritz(itheta1)
      write (NULOUT,*) 'leading converged eigenvalue=',ztheta1
      CALL ABOR1 ('Ritz values exploding')
    endif
  endif

!--- Count the converged eigenvectors

  ing = 0
  do jm=1,iter
    if (zbnds(jm) <= zbndlm) then
      ing = ing+1
      write (NULOUT,*) 'Balanced Redction: Converged Hankel Singular value ',zritz(jm)
    endif
  enddo

!--- Deal with newly converged eigenvector and recompute eigenvectors

  ingood = ing

!--- save leading converged eigenvalue for explosion test

  if (ingood > 0) then
    do jm=iter,1,-1
      if (zbnds(jm) <= zbndlm) then
        ztheta1 = zritz(jm)
        itheta1 = jm
        exit
      endif
    enddo
  endif

  write (NULOUT,*) 'Balanced Reduction: End of iteration: ',iter
  write (NULOUT,'(/)')

!--- count how many eigenpairs have converged to PKAPPA precision and have eigenvalue >1
!--- (We are not interested in Hankel Singular values less than one.)

  imaxevecs = COUNT(zbnds(1:iter)/zritz(1:iter) <= pkappa .AND. zritz(1:iter) > 1.0_JPRB)

  if (imaxevecs >= kmaxevecs) then
    write (NULOUT,*) imaxevecs,' eigenpairs converged to precision ',pkappa
    write (NULOUT,'(/)')
    EXIT Lanczos_Loop
  endif

  if (ingood > 0) itheta1 = itheta1+1

  if (iter >= kmaxit) then
    write (nulout,*) 'Balanced Reduction: WARNING - iteration limit reached'
    EXIT Lanczos_Loop
  endif

  iter = iter + 1
ENDDO Lanczos_loop

write (NULOUT,'(/)')
write (NULOUT,*)'Summary of Lanczos iteration:'
write (NULOUT,*) '   Number of iterations performed: ',iter
write (NULOUT,*) '   Number of sufficiently-converged eigenpairs: ',imaxevecs

!--- Count the sufficiently-converged eigenvectors of the
!--- preconditioned Hessian

zbnds(1:iter) = zbnds(1:iter)/zritz(1:iter)

ingood = 0
do jm=iter,1,-1
  if (zbnds(jm) <= pkappa .AND. zritz(jm) > 1.0_JPRB) then
    ingood=ingood+1
    ztheta(ingood) = SQRT(zritz(jm)) ! Hankel singualar value=sqrt(eigenvalue)
  endif
ENDDO

write (NULOUT,'(/)')
write (NULOUT,*)'Calculating vectors for the following Hankel singular values:'
write (NULOUT,*) ztheta(1:ingood)
write (NULOUT,'(/)')

!--- Allocate storage for the X and Y vectors

allocate (zx(ingood))
allocate (zy(ingood))
DO j=1,ingood
  CALL allocate_ctlvec(zx(j))
  CALL allocate_ctlvec(zy(j))
ENDDO

!--- Calculate Y and X

ij=0
do jm=iter,1,-1

  if (zbnds(jm) <= pkappa .AND. zritz(jm) > 1.0_JPRB) then
    ij = ij+1
    zx(ij)%data = 0.0_JPRB
    zy(ij)%data = 0.0_JPRB
    do jk=1,iter
      zx(ij)%data = zx(ij)%data + zv(jk)%data * z_ev_matrix(jk,jm)
      zy(ij)%data = zy(ij)%data + zz(jk)%data * z_ev_matrix(jk,jm)
    enddo
    zx(ij)%data = zx(ij)%data * RSCALPSQRT_DV%data / SQRT(ztheta(ij))
    zy(ij)%data = zy(ij)%data * RSCALPSQRT_DV%data * SQRT(ztheta(ij))
  endif
ENDDO

!--- Finished with zw, zz and zv

DO j=1,kmaxit+1
  call deallocate_ctlvec(zz(j))
  call deallocate_ctlvec(zv(j))
ENDDO

call deallocate_ctlvec(zw)

!--- Open svifs and svevo files

IOMASTER=1
IF(MYPROC == IOMASTER) THEN
  IRET=0
  CALL PBOPEN(I_LUN_Y,'svifs','W',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBOPEN FAILED on svifs'')')
    WRITE(NULOUT,'(''                IRET='',I10)') IRET
    CALL ABOR1('BALANCED_REDUCTION: PBOPEN ERROR')
  ENDIF
  CALL PBOPEN(I_LUN_X,'svevo','W',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBOPEN FAILED on svevo'')')
    WRITE(NULOUT,'(''                IRET='',I10)') IRET
    CALL ABOR1('BALANCED_REDUCTION: PBOPEN ERROR')
  ENDIF
ENDIF

!--- Write the vectors Y->svifs, X->svevo

NSEC1(44)=ingood

DO jm=1,ingood
  NSEC1(42)=jm
  NSEC1(54)=NINT( LOG10(ztheta(jm))-5 )
  NSEC1(55)=NINT( ztheta(jm)/(EXP(LOG(10._JPRB)*NSEC1(54))) )

  call WRTLLCZ (I_LUN_Y,zy(jm))
  call WRTLLCZ (I_LUN_X,zx(jm))
ENDDO

!---  Close the svifs and svevo files

IF (LECMWF) THEN
  IF(MYPROC == IOMASTER) THEN
    IRET=0
    CALL PBCLOSE(I_LUN_Y,IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBCLOSE FAILED on svifs'')')
      WRITE(NULOUT,'(''                IRET='',I10)') IRET
      CALL ABOR1('BALANCED_REDUCTION: PBCLOSE ERROR')
    ENDIF
  ENDIF
  IF(MYPROC == IOMASTER) THEN
    IRET=0
    CALL PBCLOSE(I_LUN_X,IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBCLOSE FAILED on svevo'')')
      WRITE(NULOUT,'(''                IRET='',I10)') IRET
      CALL ABOR1('BALANCED_REDUCTION: PBCLOSE ERROR')
    ENDIF
  ENDIF
ENDIF

!============================================================
!--- Test bi-orthogonality

DO j=1,ingood
  zy(j)%data = zy(j)%data * SCALPSQRT_DV%data
  zx(j)%data = zx(j)%data * SCALPSQRT_DV%data
ENDDO
  
write (nulout,*) 'Check bi-orthogonality of internal vectors'
DO j=1,ingood
  DO jm=1,ingood
    ztheta(jm) = DOT_PRODUCT (zy(j),zx(jm))
  ENDDO
  write (nulout,*) '<Y('   , j ,  ') , X(:)>='  ,  ztheta(1:ingood)
ENDDO

GOTO 1234
IOMASTER=1
IF(MYPROC == IOMASTER) THEN
  IRET=0
  CALL PBOPEN(I_LUN_Y,'svifs','R',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBOPEN FAILED on svifs'')')
    WRITE(NULOUT,'(''                IRET='',I10)') IRET
    CALL ABOR1('BALANCED_REDUCTION: PBOPEN ERROR')
  ENDIF
  CALL PBOPEN(I_LUN_X,'svevo','R',IRET)
  IF(IRET /= 0) THEN
    WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBOPEN FAILED on svevo'')')
    WRITE(NULOUT,'(''                IRET='',I10)') IRET
    CALL ABOR1('BALANCED_REDUCTION: PBOPEN ERROR')
  ENDIF
ENDIF

!--- read the vectors Y<-svifs, X<-svevo

DO jm=1,ingood
  zy(jm)%data = 0.0_JPRB
  zx(jm)%data = 0.0_JPRB
  call RDTLLCZ (I_LUN_Y,zy(jm))
  call RDTLLCZ (I_LUN_X,zx(jm))
ENDDO

!--- re-check bi-orthogonality

DO j=1,ingood
  zy(j)%data = zy(j)%data * SCALPSQRT_DV%data
  zx(j)%data = zx(j)%data * SCALPSQRT_DV%data
ENDDO
  
write (nulout,*) 'Check bi-orthogonality of written vectors'
DO j=1,ingood
  DO jm=1,ingood
    ztheta(jm) = DOT_PRODUCT (zy(j),zx(jm))
  ENDDO
  write (nulout,*) '<Y('   , j ,  ') , X(:)>='  ,  ztheta(1:ingood)
ENDDO

!---  Close the svifs and svevo files

IF (LECMWF) THEN
  IF(MYPROC == IOMASTER) THEN
    IRET=0
    CALL PBCLOSE(I_LUN_Y,IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBCLOSE FAILED on svifs'')')
      WRITE(NULOUT,'(''                IRET='',I10)') IRET
      CALL ABOR1('BALANCED_REDUCTION: PBCLOSE ERROR')
    ENDIF
  ENDIF
  IF(MYPROC == IOMASTER) THEN
    IRET=0
    CALL PBCLOSE(I_LUN_X,IRET)
    IF(IRET /= 0) THEN
      WRITE(NULOUT,'('' >> BALANCED_REDUCTION: PBCLOSE FAILED on svevo'')')
      WRITE(NULOUT,'(''                IRET='',I10)') IRET
      CALL ABOR1('BALANCED_REDUCTION: PBCLOSE ERROR')
    ENDIF
  ENDIF
ENDIF
1234 CONTINUE
!============================================================

!--- Deallocate storage for the X and Y vectors

DO j=1,ingood
  CALL deallocate_ctlvec(zx(j))
  CALL deallocate_ctlvec(zy(j))
ENDDO
deallocate (zx)
deallocate (zy)

!--- return the number of iterations actually performed

kmaxit=iter

return
end subroutine balanced_reduction
