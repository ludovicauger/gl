      SUBROUTINE JACDAV( PRITZ, PV, KEIG, KSTART, KEQ, KINNER,
     &                  KITER, PEPS, PAV, PBV, PHES1, 
     &                  PHESS1, PRV, PRITZVL )

!**********************************************************************

!**** *JACDAV*   - Routine to solve generalized eigenproblem


!     Purpose.
!     --------
!        Solves generalized eigenproblem OPK(x)=c OPM(x)

!**   Interface.
!     ----------
!        *CALL* *JACDAV( PRITZ, PV, KEIG, KSTART, KEQ, KINNER,
!     $                  KITER, PEPS, PAV, PBV, PHES1, 
!     $                  PHESS1, PRV, PRITZVL )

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

      USE YOMLCZ   , ONLY : MEMBFGS  ,GREDBFGS
      USE YOMCVA   , ONLY : NVADIM   ,SCALP
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR4
      USE YOMVAR   , ONLY : LMPCGL
      USE YOM_DISTRIBUTED_VECTORS


      INTEGER          KEQ, KEIG, KITER, KINNER, KSTART
      REAL             PEPS
      REAL             ZEI, PRITZ(KITER), 
     &                 ZWORK(KEQ,3), PHES1(KITER,KITER), 
     &                 PHESS1(KITER,KITER), PRV(KITER,KITER),
     &                 PRITZVL(KITER)

      TYPE (distributed_vector), DIMENSION(KITER) :: PV,PAV,PBV
      TYPE (distributed_vector)                   :: ZR,ZEIVEC,ZBEIVEC

!...     blas:
      REAL             ZR0, ZRN
      INTEGER          INFO, ITS, IEIG, IL

      LOGICAL          LLDOIN

!...     Local variables:
!...        ieig: number of converged eigenpairs

      TYPE (distributed_vector), DIMENSION(MEMBFGS,2) :: zsy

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
        CALL MORTHODM ( PV, PAV, PBV, PHES1, KITER, KEQ, J )
      ENDDO

      ITS = KSTART-1

!...     Initialization completed, start outer iteration loop
      IEIG = 0
      ZRN = 1.0
      ZR0 = 1.0
      LLDOIN = .TRUE.
      ip=0
      inp=0
      zcale = 1.

!...     Begin of outer iteration loop
   10 CONTINUE
      LLDOIN=.TRUE.

      ITS = ITS + 1

!...        Copy projected matrices:
      DO J1 = 1, ITS
        DO J2 = 1, J1
          PHESS1(J1,J2) = PHES1(J2,J1)
        ENDDO
      ENDDO

!...        Compute Ritzvalues/vector
      INFO = 0
      CALL F02FAF ('V','L',ITS,PHESS1,KITER,PRITZVL,ZWORK,3*KEQ,INFO)

      IF ( INFO .NE. 0 ) THEN
          WRITE(NULOUT,*) ' f02abf failed with info=',info
          CALL ABOR1 ('JACDAV: f02abf failed to solve eigensystem')
      ENDIF

      PRV(1:ITS,1:ITS) = PHESS1(1:ITS,1:ITS)

      WRITE(NULOUT,*) 'INTERMEDIATE SPECTRUM, ITS =',ITS
      DO J=1,ITS
        WRITE(NULOUT,201) J,PRITZVL(J)
        WRITE(NULUSR4,201) J,PRITZVL(J)
      ENDDO
      WRITE(NULUSR4,*)
201   FORMAT(I3,1X,E20.12)

      IL = ITS - IEIG
      ZEI = PRITZVL(IL)

!...        Compute the Ritzvector:
      ZEIVEC%local(:)  = 0.0
      ZBEIVEC%local(:) = 0.0
      DO J1 = 1, ITS
        ZEIVEC%local(:)  = ZEIVEC%local(:)
     &                    +PV(J1)%local(:)  * PRV(J1,IL)
        ZBEIVEC%local(:) = ZBEIVEC%local(:)
     &                    +PBV(J1)%local(:) * PRV(J1,IL)
      ENDDO

!...        compute the residual:
 
      ZR%local(:) = -ZEI*ZBEIVEC%local(:)
      WHERE (SCALP(istart:iend).EQ.0.) ZR%local(:) = 0.

      DO J1 = 1, ITS
        ZR%local(:) = ZR%local(:) + PAV(J1)%local(:) * PRV(J1,IL)
        WHERE (SCALP(istart:iend).EQ.0.) ZR%local(:) = 0.
      ENDDO

      ZRN = SQRT(DOT_PRODUCT(ZR,ZR))

      IF ( ITS .EQ. KSTART ) THEN
        IF ( ZR0 .GT. 0. ) ZR0 = 1./ZRN
      ENDIF

!...        If convergence is starting, do inner iterations

!...        Eigenpair satisfies criterion?
      IF ( ZRN*ZR0 .LT. PEPS ) THEN
        LLDOIN = .TRUE.
        IEIG = IEIG + 1
        PRITZ(IEIG) = ZEI
        WRITE(NULOUT,*) ' CONVERGED EIGENVALUE: ', ZEI
        WRITE(NULOUT,*) ' ITS ', ITS, ' ZRN ', ZRN


        IF ( IEIG .LT. KEIG ) THEN

!...               Compute new Ritzvector:
          IL = ITS - IEIG 
          ZEI = PRITZVL(IL)

!...              Compute the Ritzvector:
          ZEIVEC%local(:)  = 0.0
          ZBEIVEC%local(:) = 0.0
          DO J1 = 1, ITS
            ZEIVEC%local(:)  = ZEIVEC%local(:)
     &                        +PV(J1)%local(:) * PRV(J1,IL)
            ZBEIVEC%local(:) = ZBEIVEC%local(:)
     &                        +PBV(J1)%local(:) * PRV(J1,IL)
          ENDDO

        ELSE 

!...              All wanted eigenpairs are found
          GOTO 1000
        ENDIF
      ENDIF
      WRITE(NULOUT,*) ZRN*ZR0, ZEI, LLDOIN

!...        Too many iterations?
      IF ( ITS .EQ. KITER ) THEN
        WRITE(NULOUT,*) ' ONLY ', IEIG, ' EIGENPAIRS CONVERGED '
        GOTO 1000
      ENDIF


!...        Solve Jacobian system:
      IF ( .NOT. LLDOIN .OR. KINNER .EQ. 0 ) THEN
        PV(ITS+1)%local(:) = ZR%local(:)
      ELSE
        WRITE(NULOUT,*) 'PERFORMING INNER ITERATIONS'

!mf     ZWORK(:,1) = ZR
!mf     ZWORK(:,2) = PV(ITS+1)
!mf     CALL GCR( ZWORK(:,1), ZV, KEQ, KINNER )
!mf     PV(ITS+1) = ZWORK(:,2)

        PV(ITS+1)%local(:) = 0.
        imem = MEMBFGS
        call pcgbfgs (PV(ITS+1),ZR,KEQ,KINNER,GREDBFGS,
     +                zsy,MEMBFGS,inp,ip,zcale,LMPCGL)

!C      NWOOD=3
!C      ZWORK(:,1) = ZR
!C      ZWORK(:,2) = PV(ITS+1)
!C      CALL WOOD(KEQ, ZWORK(:,1), ZV, NWOOD)
!C      PV(ITS+1) = ZWORK(:,2)
      ENDIF

      WRITE(NULOUT,*) 'ITS JACDAV= ',ITS

!...        M-Orthogonalize the new basis vector:
      CALL MORTHODM ( PV, PAV, PBV, PHES1, KITER, KEQ, ITS+1 )
      GOTO 10

 1000 CONTINUE
      KEIG = IEIG
      
      IF(KEIG.GE.3) GOTO 777
      
!jan  in case no convergence has reached yet
     
      IEIG=MIN(3,ITS)
      KEIG=IEIG


777   CONTINUE  

!...     Maybe better approximations for the eigenvalues/vectors
!...     are wanted. If so, uncomment the folowing lines.
!...     the eigenvectors are stored in the array pav, on the
!...     places 1-ieig. If all Ritzpairs are wanted, change the
!...     ieig's into its
!...

      DO J1 = 1, ITS
        IL = ITS - J1 + 1
        PRITZ(J1) = PRITZVL(IL)
        PAV(J1)%local(:) = 0.
        DO JA = 1, ITS
          PAV(J1)%local(:) = PAV(J1)%local(:)
     &                      +PV(JA)%local(:) * PRV(JA,IL)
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
