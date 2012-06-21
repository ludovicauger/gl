SUBROUTINE JACDAV( PRITZ, PV, KEIG, KSTART, KEQ, KINNER,&
                  &KITER, PEPS, PAV, PBV)

!**********************************************************************

!**** *JACDAV*   - Routine to solve generalized eigenproblem


!     Purpose.
!     --------
!        Solves generalized eigenproblem OPK(x)=c OPM(x)

!**   Interface.
!     ----------
!        *CALL* *JACDAV( PRITZ, PV, KEIG, KSTART, KEQ, KINNER,
!     $                  KITER, PEPS, PAV, PBV)

!        Explicit arguments :
!        --------------------
!        PRITZ  : PRITZ values
!        KEIG  : Number of converged eigenpairs
!        KINNER : Number of inner loops
!        KITER : Number of outer loops
!        PAV    : Eigenvectors
!        PEPS   : Accuracy level


!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     None

!     Reference.
!     ----------
!     See documentation


!     Author.
!     -------
!        Martin van Gijzen *Utrecht University*

!     Modifications.
!     --------------
!        Original : 95-10-5
!        Update   : 95-10-23 Martin van Gijzen
!        97-11-26 : Mike Fisher - USE YOM_DISTRIBUTED_VECTORS
!        97-11-26 : Mike Fisher - Use pcgbfgs for the inner problem
!        97-12-05 : Mike Fisher - Use precond to precondition

!**********************************************************************

! Solve generalized eigensystem with the Jacobi-Davidson method
! of Sleijpen and van der Vorst

! input parameters: KSTART - number of vectors in start-space
!                   KEQ    - NMAX, dimension of problem
!                   KEIG   - number of wanted eigenpairs
!                   PEPS    - tolerance, relative residual norm
!                               |Ax - eBx|/|Ax0 - e0 Bx0|
!                   KINNER  - Number of inner iterations to solve 
!                               Jacobian system
!                   KITER  - maximum number of outer iterations

! On input the first KSTART columns of PV must be filled with 
! basis-vectors for an initial space
! On output, the largest KEIG eigenvectors are written to disk in 
! descending order, the corresponding eigenvalues are stored in 
! the array PRITZ
! On output the parameter KEIG contains the number of converged 
! eigenpairs
!**********************************************************************

#include "tsmbkind.h"

USE YOMMSC   , ONLY : N_REAL_B_KIND, N_DEFAULT_REAL_KIND, N_DOUBLE_KIND
USE YOMLCZ   , ONLY : MEMBFGS  ,GREDBFGS
USE YOMCVA   , ONLY : SCALP
USE YOMLUN   , ONLY : NULOUT   ,NULUSR4
USE YOM_DISTRIBUTED_VECTORS



IMPLICIT NONE
INTEGER_M ::          KEQ, KEIG, KITER, KINNER, KSTART
REAL_B ::             PEPS
REAL_B ::             ZEI, PRITZ(KITER),&
                 &ZWORK(KEQ,3), ZHES1(KITER,KITER), &
                 &ZHESS1(KITER,KITER), ZRV(KITER,KITER),&
                 &ZRITZVL(KITER)

TYPE (distributed_vector), DIMENSION(KITER) :: PV,PAV,PBV
TYPE (distributed_vector)                   :: ZR,ZEIVEC,ZBEIVEC

!...     blas:
REAL_B ::             ZR0, ZRN
INTEGER_M ::          INFO, ITS, IEIG, IL

LOGICAL          LLDOIN

!...     Local variables:
!...        ieig: number of converged eigenpairs

TYPE (distributed_vector), DIMENSION(MEMBFGS,2) :: zsy

!     LOCAL INTEGER SCALARS
INTEGER_M :: i, iend, inp, ip, istart, J, J1, J2, JA


DO i=1,MEMBFGS
  call ALLOCATE_VECTOR (zsy(i,1),KEQ)
  call ALLOCATE_VECTOR (zsy(i,2),KEQ)
ENDDO

call ALLOCATE_VECTOR (ZR,KEQ)
call ALLOCATE_VECTOR (ZEIVEC,KEQ)
call ALLOCATE_VECTOR (ZBEIVEC,KEQ)
istart = ZR%local_start
iend   = ZR%local_end

!...     Compute M-orthogonal basis pv for the initial KSTART vectors,
!...     Also compute pav and pbv

DO J = 1, KSTART
  CALL MORTHODM ( PV, PAV, PBV, ZHES1, KITER, KEQ, J )
ENDDO

ITS = KSTART-1

!...     Initialization completed, start outer iteration loop
IEIG = 0
ZRN = _ONE_
ZR0 = _ONE_
LLDOIN = .TRUE.
ip=0
inp=0

!...     Begin of outer iteration loop
10 CONTINUE
LLDOIN=.TRUE.

ITS = ITS + 1

!...        Copy projected matrices:
DO J1 = 1, ITS
  DO J2 = 1, J1
    ZHESS1(J1,J2) = ZHES1(J2,J1)
  ENDDO
ENDDO

!...        Compute Ritzvalues/vector

IF (N_REAL_B_KIND == N_DEFAULT_REAL_KIND) THEN
  CALL SSYEV ('V','L',ITS,ZHESS1,KITER,ZRITZVL,ZWORK,3*KEQ,INFO)
ELSE IF (N_REAL_B_KIND == N_DOUBLE_KIND) THEN
  CALL DSYEV ('V','L',ITS,ZHESS1,KITER,ZRITZVL,ZWORK,3*KEQ,INFO)
ELSE
  CALL ABOR1 ('REAL_B is neither default real nor double precision')
ENDIF

IF ( INFO  /=  0 ) THEN
  WRITE(NULOUT,*) ' SSYEV/DSYEV failed with info=',info
  CALL ABOR1 ('JACDAV: SSYEV/DSYEV failed to solve eigensystem')
ENDIF

ZRV(1:ITS,1:ITS) = ZHESS1(1:ITS,1:ITS)

WRITE(NULOUT,*) 'INTERMEDIATE SPECTRUM, ITS =',ITS
DO J=1,ITS
  WRITE(NULOUT,201) J,ZRITZVL(J)
  WRITE(NULUSR4,201) J,ZRITZVL(J)
ENDDO
WRITE(NULUSR4,*)
201 FORMAT(I3,1X,E20.12)

IL = ITS - IEIG
ZEI = ZRITZVL(IL)

!...        Compute the Ritzvector:
ZEIVEC%local(:)  = _ZERO_
ZBEIVEC%local(:) = _ZERO_
DO J1 = 1, ITS
  ZEIVEC%local(:)  = ZEIVEC%local(:)+PV(J1)%local(:)  * ZRV(J1,IL)
  ZBEIVEC%local(:) = ZBEIVEC%local(:)+PBV(J1)%local(:) * ZRV(J1,IL)
ENDDO

!...        compute the residual:

ZR%local(:) = -ZEI*ZBEIVEC%local(:)
WHERE (SCALP(istart:iend) == _ZERO_) ZR%local(:) = _ZERO_

  DO J1 = 1, ITS
    ZR%local(:) = ZR%local(:) + PAV(J1)%local(:) * ZRV(J1,IL)
    WHERE (SCALP(istart:iend) == _ZERO_) ZR%local(:) = _ZERO_
    ENDDO

    ZRN = SQRT(DOT_PRODUCT(ZR,ZR))

    IF ( ITS  ==  KSTART ) THEN
      IF ( ZR0  >  _ZERO_ ) ZR0 = _ONE_/ZRN
    ENDIF

!...        If convergence is starting, do inner iterations

!...        Eigenpair satisfies criterion?
    IF ( ZRN*ZR0  <  PEPS ) THEN
      LLDOIN = .TRUE.
      IEIG = IEIG + 1
      PRITZ(IEIG) = ZEI
      WRITE(NULOUT,*) ' CONVERGED EIGENVALUE: ', ZEI
      WRITE(NULOUT,*) ' ITS ', ITS, ' ZRN ', ZRN


      IF ( IEIG  <  KEIG ) THEN

!...               Compute new Ritzvector:
        IL = ITS - IEIG
        ZEI = ZRITZVL(IL)

!...              Compute the Ritzvector:
        ZEIVEC%local(:)  = _ZERO_
        ZBEIVEC%local(:) = _ZERO_
        DO J1 = 1, ITS
          ZEIVEC%local(:)  = ZEIVEC%local(:)+PV(J1)%local(:) * ZRV(J1,IL)
          ZBEIVEC%local(:) = ZBEIVEC%local(:)+PBV(J1)%local(:) * ZRV(J1,IL)
        ENDDO

      ELSE

!...              All wanted eigenpairs are found
        GOTO 1000
      ENDIF
    ENDIF
    WRITE(NULOUT,*) ZRN*ZR0, ZEI, LLDOIN

!...        Too many iterations?
    IF ( ITS  ==  KITER ) THEN
      WRITE(NULOUT,*) ' ONLY ', IEIG, ' EIGENPAIRS CONVERGED '
      GOTO 1000
    ENDIF


!...        Solve Jacobian system:
    IF ( .NOT. LLDOIN .OR. KINNER  ==  0 ) THEN
      PV(ITS+1)%local(:) = ZR%local(:)
    ELSE
      WRITE(NULOUT,*) 'PERFORMING INNER ITERATIONS'

!mf     ZWORK(:,1) = ZR
!mf     ZWORK(:,2) = PV(ITS+1)
!mf     CALL GCR( ZWORK(:,1), ZV, KEQ, KINNER )
!mf     PV(ITS+1) = ZWORK(:,2)

      PV(ITS+1)%local(:) = _ZERO_
      call pcgbfgs (PV(ITS+1),ZR,KEQ,KINNER,GREDBFGS,zsy,MEMBFGS,inp,ip)

!C      NWOOD=3
!C      ZWORK(:,1) = ZR
!C      ZWORK(:,2) = PV(ITS+1)
!C      CALL WOOD(KEQ, ZWORK(:,1), ZV, NWOOD)
!C      PV(ITS+1) = ZWORK(:,2)
    ENDIF

    WRITE(NULOUT,*) 'ITS JACDAV= ',ITS

!...        M-Orthogonalize the new basis vector:
    CALL MORTHODM ( PV, PAV, PBV, ZHES1, KITER, KEQ, ITS+1 )
    GOTO 10

    1000 CONTINUE
    KEIG = IEIG
    KITER= ITS

    IF(KEIG >= 3) GOTO 777

!jan  in case no convergence has reached yet

    IEIG=MIN(3,ITS)
    KEIG=IEIG


    777 CONTINUE

!...     Maybe better approximations for the eigenvalues/vectors
!...     are wanted. If so, uncomment the folowing lines.
!...     the eigenvectors are stored in the array pav, on the
!...     places 1-ieig. If all Ritzpairs are wanted, change the
!...     ieig's into its
!...

    DO J1 = 1, ITS
      IL = ITS - J1 + 1
      PRITZ(J1) = ZRITZVL(IL)
      PAV(J1)%local(:) = _ZERO_
      DO JA = 1, ITS
        PAV(J1)%local(:) = PAV(J1)%local(:)+PV(JA)%local(:) * ZRV(JA,IL)
      ENDDO

!...        The eigenvectors can be B-reorthogonalized here

    ENDDO

    call DEALLOCATE_VECTOR (ZR)
    call DEALLOCATE_VECTOR (ZEIVEC)
    call DEALLOCATE_VECTOR (ZBEIVEC)

    DO i=1,MEMBFGS
      call DEALLOCATE_VECTOR (zsy(i,1))
      call DEALLOCATE_VECTOR (zsy(i,2))
    ENDDO

    RETURN
    END SUBROUTINE JACDAV
