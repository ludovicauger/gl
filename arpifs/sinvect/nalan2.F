      SUBROUTINE NALAN2 (KDIM,KITER,KINNER,KWEIG,PKAPA,PVATRA,KMTRA)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF
      USE YOMCVA   , ONLY : NVADIM   ,SCALPSQRT
      USE YOMLCZ   , ONLY : NLANTYPE ,LNEWNORMT0
      USE YOMJG    , ONLY : LSUBFG
      USE YOMGRB   , ONLY : NSEC1
      USE YOMMP    , ONLY : MYPROC
      USE YOMCAIN  , ONLY : CAIN     ,CAININ
      USE YOM_DISTRIBUTED_VECTORS
      USE YOM_LCZTOIFS
      USE SUB_SCAAS

#ifdef DOC

!**** *NALAN2* - Level 1 control for unstable modes computation


!     Purpose.
!     --------
!        Make a Jacobi-Davidson call to compute the eigensystem

!**   Interface.
!     ----------
!        *CALL* *NALAN2 (KDIM,KITER,KINNER,KWEIG,PKAPA,PVATRA,KMTRA)

!        Explicit arguments:
!        -------------------
!        - KDIM    : problem dimension
!        - KITER   : maximum number of JD iterations
!        - KINNER  : inner iterations
!        - KWEIG   : maximum number of wanted eigenvalues
!        - PKAPA   : acceptable precision for the eigenvalues
!     Externals:
!     ----------
!        - JACDAV

!     Author
!     ------
!        JAN BARKMEIJER *ECMWF*

!     Remarks
!     ------------

!        J. Barkmeijer  : adapted from NALAN1 by R. Buizza
!        Mike Fisher    : 97-11-26 - Distributed memory version
!     -----------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     -----------------------------------------------------------------

!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
!  EXTRA ARRAYS

      INTEGER          INEIG, INNER, ISTART
      REAL             ZEPS
      REAL             ZRITZ(KWEIG),ZHES1(KWEIG,KWEIG), 
     &                 ZHESS1(KWEIG,KWEIG), ZRV(KWEIG,KWEIG),
     &                 ZRITZVL(KWEIG)

      TYPE (distributed_vector), DIMENSION(KWEIG) :: ZV,ZAV,ZBV

      INTEGER          IEIG
      INTEGER          KDIM,KITER,KWEIG,KINNER
      REAL             PKAPA

!     -----------------------------------------------------------------
      REAL ZVEIG(KDIM),ZWRK(KDIM),PVATRA(KMTRA)
!     -----------------------------------------------------------------

!*    1. Memory check
!     ---------------

      WRITE(NULOUT,*) 'KMTRA= ',KMTRA
      IF (KDIM.ne.NVADIM) CALL ABOR1 ('KDIM.ne.NVADIM in NALAN2')
!     -----------------------------------------------------------------

!*    2. Compute pointers
!     -------------------

!     Compute pointer for ZRITZ

      IRITZ=1

!     Compute pointer for ZEps

      IBND=KITER+1

!*    2.5 Allocate distributed vectors
!     --------------------------------

      DO i=1,KWEIG
        call ALLOCATE_VECTOR (ZV(i),KDIM)
        call ALLOCATE_VECTOR (ZAV(i),KDIM)
        call ALLOCATE_VECTOR (ZBV(i),KDIM)
      ENDDO

!     -----------------------------------------------------------------

!*    3. Specify constants for Lanczos algorith (routine LANSO)
!     ---------------------------------------------------------
!        ZCONDM : estimate condition number for M
!        ZENDL  : left end of the interval containing the wanted eigenvalues
!        ZENDR  : right end of the interval containing the wanted eigenvalues
!        IEV    : eigensystem output unit of the Lanczos code (pseudo-variables)
!                 - if IEV.GT.0 both the eigenvalues and the eigenvectors are
!                   wanted, and IEV is the output unit
!                 - if IEV.LE.0 only eigenvalues
!        IMSGLVL:



      IMSGLVL=5

!c      IEV96=NULUSR2
!c      IEV99=NULUSR5
!     -----------------------------------------------------------------

!*    4. Make a jacobi-davidson run;
!     -----------------------------------------------------------



      ISTART = 1
      INNER=KINNER

!*  create starting vector

        ZV(1)=PVATRA(1:KDIM)

! Solve generalized eigensystem with the Jacobi-Davidson method
! of Sleijpen and van der Vorst

! input parameters: istart - number of vectors in start-space
!                   kdim    - NVADIM, dimension of problem
!                   ineig   - number of wanted eigenpairs
!                   zeps    - tolerance, relative residual norm
!                               |Ax - eBx|/|Ax0 - e0 Bx0|
!                   inner  - Number of inner iterations to solve 
!                               Jacobian system
!                   kiter  - maximum number of outer iterations

! On input the first istart columns of ZV must be filled with 
! basis-vectors for an initial space
! On output, the largest ineig eigenvectors are written to disk in 
! descending order, the corresponding eigenvalues are stored in 
! the array zritz
! On output the parameter ineig contains the number of converged 
! eigenpairs

      DO J=1,KITER
        ZRITZ(J)=11111.
      ENDDO

      ZEPS  = PKAPA
      INEIG = KWEIG 
      IEIGOK =0
      IERR =0
      CALL JACDAV( ZRITZ, ZV, INEIG, ISTART, KDIM, INNER,
     &             KITER, ZEPS, ZAV, ZBV, ZHES1, 
     &             ZHESS1, ZRV, ZRITZVL )
      
      WRITE(NULOUT,*) 'EIGENVALUES FOUND BY JD, INEIG= ',INEIG
      WRITE(NULOUT,*)
      DO J=1,KITER
        WRITE(NULOUT,*) J,ZRITZ(J)
      ENDDO

      WRITE(NULOUT,'('' >> Sub NALAN2 <<'')')
      WRITE(NULOUT,'('' JD parameters after call JACDAV'')')
      WRITE(NULOUT,'('' - problem dim          = '',I10)') KDIM
      WRITE(NULOUT,'('' - max num of iter      = '',I10)') KITER
      WRITE(NULOUT,'('' - max num of wanted eig= '',I10)') KWEIG
      WRITE(NULOUT,'('' - JD steps taken      = '',I10)')  KITER
      WRITE(NULOUT,'('' - JD inner iterations = '',I10)')  INNER
      WRITE(NULOUT,'('' - OK pairs for machine = '',I10)') IEIGOK
      WRITE(NULOUT,'('' - accept accuracy      = '',E10.5)') PKAPA
      WRITE(NULOUT,'('' - Error status         = '',I10)') IERR
!     -----------------------------------------------------------------

!     Write in the job output all the eigenvalues

      DO JN=1,KITER
        PVATRA(IRITZ-1+JN)=ZRITZ(JN)
        PVATRA(IBND-1+JN)=ZEPS
      ENDDO

      WRITE (NULOUT,'('' J ** RITZ ** EIG=SQRT(ABS(RITZ)) ** BND'')')
      DO JN=1,KITER
        ZPREC=0.0
        IF(JN.LE.INEIG) THEN
          WRITE(NULOUT,'(2X,I3,3(1X,E20.12),'' ** OK **'',1X,E9.4)')
     &    JN, PVATRA(IRITZ-1+JN),
     &    SQRT(ABS(PVATRA(IRITZ-1+JN))), PVATRA(IBND-1+JN), ZPREC
        ELSE
          WRITE(NULOUT,'(2X,I3,3(1X,E20.12),''         '',1X,E9.4)')
     &      JN, PVATRA(IRITZ-1+JN),
     &      SQRT(ABS(PVATRA(IRITZ-1+JN))), PVATRA(IBND-1+JN), ZPREC
        ENDIF
      ENDDO

      WRITE(NULOUT,'('' >> Sub NALAN2 <<'')')

!     -----------------------------------------------------------------

!     Open svifs file svifs where SVs(t=0) are going to be written

      IOMASTER=1
      IF(MYPROC.EQ.IOMASTER) THEN
        IRET=0
        CALL PBOPEN(IINSV,'svifs','W',IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'('' >> Sub NALAN2: PBOPEN FAILED on svifs'')')
          WRITE(NULOUT,'(''                IRET='',I10)') IRET
          CALL ABOR1('NALAN2: PBOPEN ERROR')
        ENDIF
      ENDIF

!     Define the number of SVs computed and set sector parameter

!     NSEC1(44) = number of SVs computed (to be set later in NALAN2
!                 after call to LANCZOS code)

! INEIG contains the number of converged eigenvectors after jacdav

      IRITZREAD=INEIG

      NSEC1(44)=IRITZREAD

! From Euclidean space to spectral space

      IF ((NLANTYPE.EQ.5).OR.(NLANTYPE.EQ.6).OR.
     &    (NLANTYPE.EQ.8).OR.(NLANTYPE.EQ.9)) THEN
        DO JEIG =1,INEIG
          ZVEIG(:)=ZAV(JEIG)
          ITYPE=1
          CALL LCZTOIFS(ITYPE,ZVEIG,ZWRK)
          ZBV(JEIG)=ZWRK(:)
        ENDDO
      ENDIF      

!     -----------------------------------------------------------------
!     -----------------------------------------------------------------

      DO JEIG =1,INEIG
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------


!     - output IEV99 (MONTECARLO) from the fastest to the slowest

!     -----------------------------------------------------------------
        ZVEIG(:)=ZAV(JEIG)

!** check symmetry and some eigenpairs

        CALL CHSYMEIG(ZVEIG,ZRITZ,KWEIG,JEIG,INEIG)

! define 601 SCALP for normalizing SVs

        NCONF=601
        CALL SUSCAL

!     5.1 Coordinate transformation

        IF(NLANTYPE.EQ.1) THEN

!     - from pseudo-variables to IFS-variables

          DO JN=1,KDIM
            IF(SCALPSQRT(JN).EQ.0) THEN
              Z=0.
            ELSE
              Z=1./SCALPSQRT(JN)
            ENDIF
            ZVEIG(JN)=ZVEIG(JN)*Z
          ENDDO

!     - redefinition of norm at t0

          IF (LNEWNORMT0) THEN
            DO JN=1,KDIM
              ZWRK(JN)=ZVEIG(JN)
            ENDDO
            CALL CHNORMTL(ZWRK,ZVEIG)
          ENDIF


        ELSEIF(NLANTYPE.EQ.2.OR.NLANTYPE.EQ.3) THEN

!     - coord transf from real to complex [ R(-1/2) ]

          ITYPE=1
          CALL LCZTOIFS (ITYPE,ZVEIG,ZWRK)

!     - coordinate transformation from the sub-space where the pdf is
!       isotropic to model variables [ V ]

          CALL CAIN (ZWRK)
          LLTOUCHQ=.FALSE.
          CALL CVARU3I(LLTOUCHQ)

!     - from P to T,lnps variables

          CALL CVARU2I

          CALL CAININ (ZVEIG)

        ELSEIF(NLANTYPE.EQ.4) THEN

          DO JN=1,KDIM
            IF(SCALPSQRT(JN).EQ.0) THEN
              Z=0.
            ELSE
              Z=1./SCALPSQRT(JN)
            ENDIF
            ZVEIG(JN)=ZVEIG(JN)*Z
          ENDDO


        ELSEIF((NLANTYPE.EQ.5).OR.(NLANTYPE.EQ.6).OR.
     &   (NLANTYPE.EQ.8).OR.(NLANTYPE.EQ.9)) THEN

          LSUBFG=.FALSE.

          ZVEIG(:)=ZBV(JEIG)
          CALL CAIN (ZVEIG)
          CALL CHAVARIN
          CALL CAININ (ZVEIG)

          LSUBFG=.TRUE.

        ENDIF
     
        IF(NLANTYPE.GT.1) THEN  

!     - renormalize vectors so that to have unitary energy norm

         
          CALL SCAAS (KDIM,ZVEIG,ZVEIG,ZNORM)
          ZNORM=SQRT(ZNORM)
          WRITE(NULOUT,*) 'NCONF= ',NCONF
          WRITE(NULOUT,'('' >> Sub NALAN2 - Normalization'')')
          WRITE(NULOUT,'('' JEIG, SQRT(<V;E*V>)= '',I4,1X,E12.5)')
     &     JEIG,ZNORM
          DO JN=1,KDIM
            ZVEIG(JN)=ZVEIG(JN)/ZNORM
          ENDDO
        ENDIF


!     Define the SVs ordering number and the eigenvalue 
!     Set sector parameter

!     NSEC1(42) = singular vector number 
!     NSEC1(54-55) = they are used to store the ritz numbers (set in
!                    NALAN2). Given RITZ, then:
!                    NSEC1(54)=NINT( LOG10(RITZ)-5 )
!                    NSEC1(55)=NINT( RITZ/( EXP(LOG(10.)*NSEC1(54) )
!                    Thus: RITZ=NSEC1(55)*EXP( LOG(10.)*NSEC1(54) )

        NSEC1(42)=JEIG
        NSEC1(54)=NINT( LOG10(ZRITZ(JEIG))-5 )
        NSEC1(55)=NINT( ZRITZ(JEIG)/(EXP(LOG(10.)*NSEC1(54))) )

!     Define the SVs number and the 

!     5.2 Write the results in the output file IEV99 changing the output
!         format (from IFS format to mars format)

        CALL WRTLLCZ (IINSV,ZVEIG)

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
      
      ENDDO
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!     Close svifs file

      IOMASTER=1
      IF(MYPROC.EQ.IOMASTER) THEN
        IRET=0
        CALL PBCLOSE(IINSV,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'('' >> Sub NALAN2: PBCLOSE FAILED on svifs'')')
          WRITE(NULOUT,'(''                IRET='',I10)') IRET
          CALL ABOR1('NALAN1: PBCLOSE ERROR')
        ENDIF
      ENDIF

!*    6. Dellocate distributed vectors
!     --------------------------------

      DO i=1,KWEIG
        call DEALLOCATE_VECTOR (ZV(i))
        call DEALLOCATE_VECTOR (ZAV(i))
        call DEALLOCATE_VECTOR (ZBV(i))
      ENDDO

      WRITE(*,*) 'EXIT NALAN2'
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE NALAN2
!     -----------------------------------------------------------------

