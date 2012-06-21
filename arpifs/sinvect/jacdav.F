      SUBROUTINE JACDAV( PRITZ, PV, KEIG, KSTART, KEQ, KINNER,
     &                  KITER, PEPS, PEIVEC, PBEIVEC, PR, PAV, PBV, PHES1, 
     &                  PHESS1, PRV, PRITZVL, PWORK )

!**********************************************************************

!**** *JACDAV*   - Routine to solve generalized eigenproblem


!     Purpose.
!     --------
!        Solves generalized eigenproblem OPK(x)=c OPM(x)

!**   Interface.
!     ----------
!        *CALL* *JACDAV( PRITZ, PV, KEIG, KSTART, KEQ, KINNER,
!     $                  KITER, PEPS, PEIVEC, PBEIVEC, PR, PAV, PBV, PHES1, 
!     $                  PHESS1, PRV, PRITZVL, PWORK )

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


      USE YOMCVA   , ONLY : NVADIM   ,SCALP
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR4


      INTEGER          KEQ, KEIG, KITER, KINNER, KSTART
      REAL             PEPS
      REAL             ZEI, PR(KEQ), PV(KEQ,KITER), PRITZ(KITER), 
     &                 PAV(KEQ,KITER), PBV(KEQ,KITER),
     &                 PWORK(KEQ,2), PHES1(KITER,KITER), 
     &                 PHESS1(KITER,KITER), PRV(KITER,KITER),
     &                 PEIVEC(KEQ), PRITZVL(KITER),
     &                 PBEIVEC(KEQ), ZOLD(KEQ)

!...     blas:
      REAL             DNRM2
      REAL             ZR0, ZRN
      INTEGER          INFO, ITS, IEIG, IL

      LOGICAL          LLDOIN

!...     Local variables:
!...        ieig: number of converged eigenpairs

!...     Compute M-orthogonal basis pv for the initial KSTART vectors,
!...     Also compute pav and pbv
      
      DO J = 1, KSTART
        CALL MORTHO( PV, PAV, PBV, PHES1, KITER, KEQ, J )
      ENDDO

      ITS = KSTART-1

!...     Initialization completed, start outer iteration loop
      IEIG = 0
      ZRN = 1.0
      ZR0 = 1.0
      LLDOIN = .TRUE.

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

      CALL F02ABF( PHESS1, KITER, ITS, PRITZVL, PRV, KITER, 
     &             PWORK, INFO )
      IF ( INFO .NE. 0 )
     &    WRITE(NULOUT,*) ' f02abf failed to solve an eigensystem '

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
      DO J = 1, KEQ
        PEIVEC(J) = 0.0
        PBEIVEC(J) = 0.0
      ENDDO
      DO J1 = 1, ITS
        DO J2 = 1, KEQ
          PEIVEC(J2) = PEIVEC(J2) + PV(J2,J1) * PRV(J1,IL)
          PBEIVEC(J2) = PBEIVEC(J2) +PBV(J2,J1) * PRV(J1,IL)
        ENDDO
      ENDDO

!...        compute the residual:
 
      DO J = 1, KEQ
        PR(J) = -ZEI * PBEIVEC(J)
        ZOLD(J) = -ZEI * PBEIVEC(J)
        IF(SCALP(J).EQ.0) PR(J)=0.0
      ENDDO

      DO J1 = 1, ITS
        DO J2 = 1, KEQ
          PR(J2) = PR(J2) + PAV(J2,J1) * PRV(J1,IL)
          ZOLD(J2)=ZOLD(J2) + PAV(J2,J1) * PRV(J1,IL)
          IF(SCALP(J2).EQ.0) PR(J2)=0.0
        ENDDO
      ENDDO

      ZRN = DNRM2( KEQ, PR, 1 )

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
          DO J = 1, KEQ
            PEIVEC(J) = 0.0
            PBEIVEC(J) = 0.0
          ENDDO
          DO J1 = 1, ITS
            DO J2 = 1, KEQ
              PEIVEC(J2) = PEIVEC(J2) +  PV(J2,J1) * PRV(J1,IL)
              PBEIVEC(J2) = PBEIVEC(J2) + PBV(J2,J1) * PRV(J1,IL)
            ENDDO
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
        CALL DCOPY( KEQ, PR, 1, PV(1,ITS+1), 1 )
      ELSE
        DO J=1,NVADIM
          ZOLD(J)=PR(J)
        ENDDO
        WRITE(NULOUT,*) 'PERFORMING INNER ITERATIONS'
        CALL GCR( PR, PV(1,ITS+1), KEQ, KINNER )
!C      NWOOD=3
!C      CALL WOOD(KEQ,PR, PV(1,ITS+1),NWOOD)
      ENDIF

      WRITE(NULOUT,*) 'ITS JACDAV= ',ITS

!...        M-Orthogonalize the new basis vector:
      CALL MORTHO( PV, PAV, PBV, PHES1, KITER, KEQ, ITS+1 )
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
        DO J2 = 1, KEQ
          PAV(J2,J1) = 0.
        ENDDO
        DO JA = 1, ITS
          DO JB = 1, KEQ
            PAV(JB,J1) = PAV(JB,J1) + PV(JB,JA) * PRV(JA,IL)
          ENDDO
        ENDDO

!...        The eigenvectors can be B-reorthogonalized here
      ENDDO

      END SUBROUTINE JACDAV

