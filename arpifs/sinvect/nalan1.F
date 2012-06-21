      SUBROUTINE NALAN1 (KDIM,KWRKDIM,KITER,KWEIG,PKAPA,PVATRA,KMTRA)


      USE YOMLUN   , ONLY : NULOUT   ,NULUSR1
      USE YOMCVA   , ONLY : SCALPSQRT
      USE YOMLCZ   , ONLY : NLANTYPE ,LANCZOS  ,LNEWNORMT0
      USE YOMGRB   , ONLY : NSEC1
      USE YOMMP    , ONLY : MYPROC
      USE YOMCAIN  , ONLY : CAIN     ,CAININ
      USE YEMECAIN , ONLY : ECAIN    ,ECAININ
      USE YOM_LCZTOIFS
      USE YEM_LCZTOALD
      USE SUB_SCAAS
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCT0   , ONLY : LELAM

#ifdef DOC

!**** *NALAN1* - Level 1 control for unstable modes computation


!     Purpose.
!     --------
!        Make a Lanczos call to compute the eigensystem

!**   Interface.
!     ----------
!        *CALL* *NALAN1 (KDIM,KWRKDIM,KITER,KWEIG,PKAPA)

!        Explicit arguments:
!        -------------------
!        - KDIM    : problem dimension
!        - KWRKDIM : dimension of the Lanczos working array
!        - KITER   : maximum number of Lanczos iterations
!        - KWEIG   : maximum number of wanted eigenvalues
!        - PKAPA   : acceptable ZPRECision for the eigenvalues
!        - PVATRA  : work array used for Lanczos calculations
!        - KMTRA   : dimension of PVATRA

!     Externals:
!     ----------
!        - LANDR
!        - LOADEV

!     Author
!     ------
!        Roberto Buizza *ECMWF*

!     Modification
!     ------------
!        Original : 92-02-25
!        Roberto Buizza : 93-11-12 Introduction of
!                                  the covariance matrix constraint
!        F. Bouttier    : 94-10-07 New interface to CVARU3I
!        L. Isaksen     : 96-02-20 PVATRA passed as argument
!        R. Buizza      : 96-06-05 Output in GRIB format    
!        T. Bergot      : 98-02    Output in FA format
!        C. Fischer     : 98-05-13 Update for Aladin/LAM model
!     -----------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      REAL PVATRA(KMTRA)
!     -----------------------------------------------------------------
      REAL ZVEIG(KDIM), ZWRK(KDIM),
     &     ZVECT(KDIM,KWEIG), ZRITZ(KWEIG), ZBND(KWEIG)
      CHARACTER*9 CLFNAME
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------

!*    1. Memory check
!     ---------------

      IF(KMTRA<KWRKDIM+2*KITER) CALL ABOR1('NALAN1:ABOR1 CALLED')
!     -----------------------------------------------------------------

!*    2. Compute pointers
!     -------------------

!     Compute pointer for ZRITZ

      IRITZ=KWRKDIM+1

!     Compute pointer for ZBND

      IBND=KWRKDIM+KITER+1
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

      ZCONDM=1.0
      ZENDL=-1.E-30
      ZENDR=1.E-30
      IEV=NULUSR1
      IMSGLVL=5
      WRITE(CLFNAME,'(A,I3.3)') 'lczwrk',MYPROC
      OPEN(IEV,FORM='UNFORMATTED',FILE=CLFNAME)
!     -----------------------------------------------------------------

!*    4. Make a Lanczos run; see LANDR for meanings of parameters
!     -----------------------------------------------------------

      CALL LANDR(KDIM,KITER,KWEIG,ZCONDM,ZENDL,ZENDR,IEV,PKAPA,
     &           ILANSTEP,IEIGOK,PVATRA(IRITZ),PVATRA(IBND),PVATRA(1),
     &           KWRKDIM,IERR,IMSGLVL)

      WRITE(NULOUT,'('' >> Sub NALAN1 <<'')')
      WRITE(NULOUT,'('' Lanczos parameters after call LANDR'')')
      WRITE(NULOUT,'('' - problem dim          = '',I10)') KDIM
      WRITE(NULOUT,'('' - max num of iter      = '',I10)') KITER
      WRITE(NULOUT,'('' - max num of wanted eig= '',I10)') KWEIG
      WRITE(NULOUT,'('' - Lan steps taken      = '',I10)') ILANSTEP
      WRITE(NULOUT,'('' - OK pairs for machine = '',I10)') IEIGOK
      WRITE(NULOUT,'('' - accept accuracy      = '',E12.5)') PKAPA
      WRITE(NULOUT,'('' - Error status         = '',I10)') IERR
!     -----------------------------------------------------------------

!     Write in the job output all the eigenvalues

      WRITE (NULOUT,'('' J ** RITZ ** EIG=SQRT(ABS(RITZ)) ** BND'')')
      DO JN=1,ILANSTEP
        IF(PVATRA(IBND-1+JN).NE.0) THEN
          ZPREC=PVATRA(IBND-1+JN)/(PKAPA*ABS(PVATRA(IRITZ-1+JN)))
        ELSE
          ZPREC=0.
        ENDIF
        IF(ZPREC.LE.1.) THEN
          WRITE(NULOUT,'(2X,I3,3(1X,E20.12),'' ** OK **'',1X,E11.4)')
     &      JN, PVATRA(IRITZ-1+JN),
     &      SQRT(ABS(PVATRA(IRITZ-1+JN))), PVATRA(IBND-1+JN), ZPREC
        ELSE
          WRITE(NULOUT,'(2X,I3,3(1X,E20.12),''         '',1X,E11.4)')
     &      JN, PVATRA(IRITZ-1+JN),
     &      SQRT(ABS(PVATRA(IRITZ-1+JN))), PVATRA(IBND-1+JN), ZPREC
        ENDIF
      ENDDO
!     -----------------------------------------------------------------

!*    5. Retrieve the eigensystem (written by NAG RITVEC in unit IEV)
!     ---------------------------------------------------------------
!        KDIM     : dimension of the problem
!        KWEIG    : upper limit to the wanted eigenpairs
!        KITER    : upper limit to the number of Lanczos steps
!        ILANSTEP : number of Lanczos steps actually taken
!        PKAPA    : relative accuracy of the RITZ acceptable as eigenvalue
!        ZRITZ    : eigenvalues
!        ZBND     : error bounds
!        ZVECT    : eigenvectors
!        IERR     : error status

!     5.0 Read using NAG routine LOADEV

      DO JN=1,KDIM
        DO JS=1,KWEIG
          ZVECT(JN,JS)=0.
        ENDDO
      ENDDO

      CALL LOADEV(IEV,KDIM,KWEIG,IRITZREAD,ZRITZ,ZBND,ZVECT,IERR)

      WRITE(NULOUT,'('' >> Sub NALAN1 <<'')')
      WRITE(NULOUT,'('' Lanczos parameters after call LOADEV'')')
      WRITE(NULOUT,'('' - read eigenvectors = '',I10)') IRITZREAD
      WRITE(NULOUT,'('' - error status      = '',I10)') IERR
!     -----------------------------------------------------------------

!     Open svifs file svifs where SVs(t=0) are going to be written

      IOMASTER=1
      IF(MYPROC.EQ.IOMASTER) THEN
        IRET=0 
        CALL PBOPEN(IINSV,'svifs','W',IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'('' >> Sub NALAN1: PBOPEN FAILED on svifs'')')
          WRITE(NULOUT,'(''                IRET='',I10)') IRET
          CALL ABOR1('NALAN1: PBOPEN ERROR')
        ENDIF
      ENDIF

!     Define the number of SVs computed and set sector parameter

!     NSEC1(44) = number of SVs computed (to be set later in NALAN1
!                 after call to LANCZOS code)

      NSEC1(44)=IRITZREAD

!     IRITZREAD: number of acceptable eigenvectors read from the NAG
!                Lanczos working unit IEV

!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
      DO JEIG =1,IRITZREAD
!     -----------------------------------------------------------------
!     -----------------------------------------------------------------
        IEIG=IRITZREAD-JEIG+1

!     Invert the ordering:
!     - input IEV (NAG-Lanczos) from the slowest to the fastest

!     -----------------------------------------------------------------
        DO JN=1,KDIM
          ZVEIG(JN)=ZVECT(JN,IEIG)
        ENDDO

!     5.1 Coordinate transformation

        IF(NLANTYPE.EQ.1) THEN

!     - from pseudo-variables to IFS-variables

          DO JN=1,KDIM
            IF(SCALPSQRT(JN).EQ.0) THEN
              Z=0.
            ELSE
              Z= 1./SCALPSQRT(JN)
            ENDIF
            ZVEIG(JN)=ZVEIG(JN)*Z
          ENDDO

!     - redefinition of norm at t0

          IF (LNEWNORMT0) THEN
            DO JN=1,KDIM
              ZWRK(JN)=ZVEIG(JN)
            ENDDO
            IF (LELAM) THEN
              CALL ECHNORMTL(ZWRK,ZVEIG)
            ELSE
              CALL CHNORMTL(ZWRK,ZVEIG)
            ENDIF
          ENDIF
        ELSEIF(NLANTYPE.EQ.2.OR.NLANTYPE.EQ.3) THEN

!     - coord transf from real to complex [ R(-1/2) ]

          ITYPE=1
          IF (LELAM) THEN
            CALL LCZTOALD (ITYPE,ZVEIG,ZWRK)
          ELSE
            CALL LCZTOIFS (ITYPE,ZVEIG,ZWRK)
          ENDIF

!     - coordinate transformation from the sub-space where the pdf is
!       isotropic to model variables [ V ]

          IF (LELAM) THEN
            CALL ECAIN (ZWRK)
          ELSE
            CALL CAIN (ZWRK)
          ENDIF
          LLTOUCHQ=.FALSE.
          CALL CVARU3I(LLTOUCHQ)

!     - from P to T,lnps variables

          IF (LELAM) THEN
            CALL ECVARU2I
	    CALL ECAININ (ZVEIG)
          ELSE
            CALL CVARU2I
	    CALL CAININ (ZVEIG)
          ENDIF

!     - renormalize vectors so that to have unitary energy norm

          CALL SCAAS (KDIM,ZVEIG,ZVEIG,ZNORM)
          ZNORM=SQRT(ZNORM)
          WRITE(NULOUT,'('' >> Sub NALAN1 - Normalization'')')
          WRITE(NULOUT,'('' JEIG, IEIG, SQRT(<V;E*V>)= '',E12.5)')
     &          ZNORM
          DO JN=1,KDIM
            ZVEIG(JN)=ZVEIG(JN)/ZNORM
          ENDDO
        ENDIF

!     Define the SVs ordering number and the eigenvalue 
!     Set sector parameter

!     NSEC1(42) = singular vector number 
!     NSEC1(54-55) = they are used to store the ritz numbers (set in
!                    NALAN1). Given RITZ, then:
!                    NSEC1(54)=NINT( LOG10(RITZ)-5 )
!                    NSEC1(55)=NINT( RITZ/( EXP(LOG(10.)*NSEC1(54) )
!                    Thus: RITZ=NSEC1(55)*EXP( LOG(10.)*NSEC1(54) )

        NSEC1(42)=JEIG
        NSEC1(54)=NINT( LOG10(ZRITZ(IEIG))-5 )
        NSEC1(55)=NINT( ZRITZ(IEIG)/(EXP(LOG(10.)*NSEC1(54))) )

!     Define the SVs number and the 

!     5.2 Write the results in the output file IEV99 changing the output
!         format (from IFS format to mars or FA format)

        if (LECMWF) then
          if (LELAM) then
            call EWRTLLCZ(IINSV,ZVEIG)
          else
            call WRTLLCZ (IINSV,ZVEIG)
          endif
        else
          if (LELAM) then
            call EWRTSV(ZVEIG,KDIM,JEIG)
          else
            call WRTSV(ZVEIG,KDIM,JEIG)
          endif
        endif
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
      ENDDO
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!     Close svifs file

      IF(MYPROC.EQ.IOMASTER) THEN
        IRET=0
        CALL PBCLOSE(IINSV,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'('' >> Sub NALAN1: PBCLOSE FAILED on svifs'')')
          WRITE(NULOUT,'(''                IRET='',I10)') IRET
          CALL ABOR1('NALAN1: PBCLOSE ERROR')
        ENDIF
      ENDIF
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE NALAN1
!     -----------------------------------------------------------------
