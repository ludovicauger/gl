      SUBROUTINE TRIDIALCZ(PM,PRHS,PSOL,KN,KSYS,
     &                  KFIRST,KEND)

!**** *TRIDIA*   SOLVES A NUMBER OF TRIDIAGONAL LINEAR SYSTEMS

! ARGUMENTS
!            PM(KSYS,KN,-1:1)   TRIDIAGONAL MATRICES OF THE SYSTEMS
!   PRHS(KSYS,KN)      RIGHT-HAND SIDES OF THE SYSTEMS. LOST IN EXECUTION
!            PSOL(KSYS,KN)      SOLUTIONS OF THE SYSTEMS
!            KN                 DIMENSION OF THE SYSTEMS
!            KSYS               NUMBER OF SYSTEMS TO BE SOLVED

! AUTHOR     OLIVIER TALAGRAND  -  16 SEPTEMBER 1988

! MODIFICATION: ROBERTO BUIZZA - 29 JUL 92

! REMARK     FORTRAN MAY BE CONFUSING BECAUSE BOTH ARRAYS PRHS AND PSOL
!            ARE USED AS WORKING ARRAYS (LOOP 202)

      REAL PM(KSYS,KN,-1:1),PRHS(KSYS,KN),PSOL(KSYS,KN)
!     ------------------------------------------------------------------

!     1.   INITIALIZATIONS.
!          ----------------

!     1.1 FILL IN EXTREMITIES OF SECONDARY DIAGONALS
      DO JS = KFIRST,KEND
        PM(JS,1,-1) = 0.
        PM(JS,KN,1) = 0.
      ENDDO

!     ------------------------------------------------------------------

!     2.   ASCENDING LOOP.
!          ---------------

      DO JS = KFIRST,KEND
        PSOL(JS,1) = -PM(JS,1,1)/PM(JS,1,0)
        PRHS(JS,1) =  PRHS(JS,1)/PM(JS,1,0)
      ENDDO
      DO J = 2,KN
        DO JS = KFIRST,KEND
          ZDEN = 1./(PM(JS,J,-1)*PSOL(JS,J-1) + PM(JS,J,0))
          PSOL(JS,J) = -PM(JS,J,1)*ZDEN
          PRHS(JS,J) = (PRHS(JS,J) - PRHS(JS,J-1)*PM(JS,J,-1))*ZDEN
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

!     3.   DESCENDING LOOP.
!          ----------------

      DO JS = KFIRST,KEND
        PSOL(JS,KN) = PRHS(JS,KN)
      ENDDO
      DO J = KN-1,1,-1
        DO JS = KFIRST,KEND
          PSOL(JS,J) = PRHS(JS,J) + PSOL(JS,J)*PSOL(JS,J+1)
        ENDDO
      ENDDO
      RETURN
      END SUBROUTINE TRIDIALCZ


