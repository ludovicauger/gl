      SUBROUTINE CUN3


      USE YOMLUN   , ONLY : NULOUT   ,NULUSR4
      USE YOMCT0   , ONLY : NHISTS   ,NCONF    ,NSTART   ,NSTOP    ,
     &            NFRHIS   ,LOBS     ,LOBSC1   ,LOBSREF  ,LSIMOB
      USE YOMCT1   , ONLY : N1HIS
      USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2   ,NSTP
      USE YOMCVA   , ONLY : NVAFRE   ,NVADIM   ,VAZX     ,VAZG     ,
     &            SCALP
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMLCZ   , ONLY : NITERL   ,NLANTYPE ,NEIGEVO  ,NINNER   ,
     &            NJDSTOP  ,XKAPA    ,LEVOLC   ,LOCNORM
      USE YOMGRB   , ONLY : NSEC1
      USE YOMMP    , ONLY : MYPROC
      USE YOMVRTL  , ONLY : L131TL   ,LOBSTL
      USE YOMJG    , ONLY : LNOQ     ,LSTABAL
      USE YOMCT3   , ONLY : NSTEP
      USE YOMSKF   , ONLY : LWRISKF  ,NWRISKF  ,MSKFVEC  ,LTWSKFY  ,
     &            LTWSKFZ

#ifdef DOC

!**** *CUN3*  - Level 2 control for unstable mode computation


!     Purpose.
!     --------
!           Compute reference trajectory and call the Jacobi-Davidson solver

!**   Interface.
!     ----------
!        *CALL* *CUN3*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.   SU2YOM - initialize level 2 commons
!     ----------   SUALLT - allocate space for trajectory
!                  CNT3   - controls direct integration
!                  SUPERT - initialize perturbation
!                  CAIN   - canonical injection
!                  CNT3TL - controls tangent linear integration
!                  CAININ - inverse of the Canonical injection
!                  SCAAS  - scalar product
!                  CAININAD - adjoint of inverse Canonical injection
!                  CNT3AD - controls adjoint integration
!                  CAINAD - adjoint of Canonical injection
!                  SULCZ  - Set up the Lanczos variables
!                  NALAN2 - Connection to Jacobi-Davidson algorithm
!                  SIM4D  - gradient of costfunction
!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Jan Barkmeijer :  adapted from CUN2 by Roberto Buizza

!     Modifications.
!     --------------
!        Original : 96-09-23
!        Modified : 97-01-31 M. Fisher - write vectors for SKF
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------
      REAL ZVEIG(NVADIM), ZVAZX(NVADIM), ZVATRA(NVADIM)
!     ------------------------------------------------------------------

!*    1. Initializations.
!     -------------------
      WRITE(NULOUT,*) 'ROUTINE CUN3'

!     1.a Setting logicals as used in configuration 601

      WRITE(NULOUT,*) 'VARIATIONAL LOGICALS BEFORE CUN3'

      WRITE(NULOUT,'('' L131TL='',L1)') L131TL
      WRITE(NULOUT,'('' LOBSTL='',L1)') LOBSTL
      WRITE(NULOUT,'('' LSIMOB='',L1)') LSIMOB
      WRITE(NULOUT,'('' LOBSREF='',L1)') LOBSREF
      WRITE(NULOUT,'('' LOBSC1='',L1)') LOBSC1
      WRITE(NULOUT,'('' LOBS='',L1)') LOBS

!     setting in 601

      
      L131TL=.FALSE.
      LOBSTL=.FALSE.
      LSIMOB=.TRUE.
      LOBS=.FALSE.

!     1.b Relevant parameter settings

      NCONF=601
      LNOQ=.TRUE.      
      IDIM=NVADIM

      NSTOP=NJDSTOP
!j      NITERL=2
!j      NINNER=2 
      IWEIG=NITERL
      ZKAPA=XKAPA

!     1.1 Initialize YOMCT2

      CALL SU2YOM

!     1.2 Allocate extra space for SPA3T/SPA2T and compute 601 SCALP
!         first deallocate SP5A3/SP5A2 and SPA3T/SPA2T

      CALL SUUNLT
      CALL SUALLT

      IF(LSTABAL) THEN
        LSTABAL=.FALSE.
        CALL SUSCAL
        LSTABAL=.TRUE.
      ELSE
        CALL SUSCAL
      ENDIF

      WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',
     &               NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

!      1.4 Trajectory computation

      CALL CAIN(NVADIM,VAZX)
      CALL CHAVARIN

      CALL CAININ(NVADIM,ZVAZX)
      CALL SCAAS(NVADIM,ZVAZX,ZVAZX,ZNORMV0)
      WRITE(NULOUT,*) NCONF,ZNORMV0

      N1HIS=1
      CALL CNT3
      CALL CAININ(NVADIM,ZVAZX)
      CALL SCAAS(NVADIM,ZVAZX,ZVAZX,ZNORMV1)
      WRITE(NULOUT,*) 'ENERGY REF RUN =',ZNORMV0,ZNORMV1

!     1.5 resetting logicals to configuration 131

      L131TL=.TRUE.
      LOBSTL=.TRUE.
      LSIMOB=.FALSE.
      LOBS=.TRUE. 
!     -----------------------------------------------------------------

!*    2. Calculation of the modes that maximize the ratio between the  
!      the SUSCAL (nconf=601) norm and the Hessian norm. 
!     --------------------------------------------------------------------

!*    2.3 Jacobi-Davidson computation of the eigensystem:
!         - define the parameters
!           - IDIM    : problem dimension
!           - NITERL   : maximum number of JD outer iterations
!           - NINNER   : number of JD inner iterations
!           - IWEIG   :  maximum number of wanted eigenvalues
!           - ZKAPA   : accetable precision for an eigenvalue
!           - call routine at level 1 NALAN2

!     -----------------------------------------------------------------

      REWIND(NULUSR4)
      WRITE(NULUSR4,*) 'MITER= ',NITERL,' ','INNER= ',NINNER
      WRITE(NULUSR4,*) IDIM,ZKAPA,NSTOP
      WRITE(NULUSR4,*) 'NLANTYPE= ',NLANTYPE

!    create starting vector 
!    scalp is related to 601 inner product 

      DO J=1,NVADIM
        ZVATRA(J)=(1.+SIN(1.+J))*1.E-2
        IF(SCALP(J).EQ.0.0) THEN
          ZVATRA(J)=0.0
        ENDIF
      ENDDO

!* surface pressure is zero in control space

      IF((NLANTYPE.GT.4).AND.(.NOT.LSTABAL)) THEN
        DO J=NVADIM-NVAFRE,NVADIM
          ZVATRA(J)=0.0
        ENDDO
      ENDIF

! compute gradient VAZG at background VAZX (LNOQ=.TRUE.)
! used in OPM

      NSIM4D=1
      NCONF=131
      CALL SUSCAL
      ISTOP=NSTOP
      NSTOP=0
      CALL SIM4D(4,NVADIM,VAZX,ZF,VAZG,NSIM4D)
      NSTOP=ISTOP
      CALL SCAAS(NVADIM,VAZG,VAZG,ZDUMMY)
      WRITE(NULOUT,*) 'NORM VAZG IN CUN3=',ZDUMMY

      CALL NALAN2 (IDIM,NITERL,NINNER,IWEIG,ZKAPA,ZVATRA,NVADIM)

!* 3.  Test eigenvector and growth rate 
!  ------------------------------------

      IF(LEVOLC) THEN
        NCONF=601
        IF(LSTABAL) THEN
          LSTABAL=.FALSE.
          CALL SUSCAL
          LSTABAL=.TRUE.
        ELSE
          CALL SUSCAL
        ENDIF

!     Open files: input svifs where SVs(t=0) have been written by NALAN2
!                 output svevo where to write SVs(t=tend)

        IOMASTER=1
        IF(MYPROC.EQ.IOMASTER) THEN
          IRET=0
          CALL PBOPEN(IINSV,'svifs','R',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'('' >> Sub CVA1: PBOPEN FAILED on svifs'')')
            WRITE(NULOUT,'(''              IRET='',I10)') IRET
            CALL ABOR1('CUN2: PBOPEN FAILED')
          ENDIF

          IRET=0
          CALL PBOPEN(IOUSV,'svevo','W',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'('' >> Sub CVA1: PBOPEN FAILED on svevo'')')
            WRITE(NULOUT,'(''              IRET='',I10)') IRET
            CALL ABOR1('CUN2: PBOPEN FAILED')
          ENDIF
        ENDIF

        L131TL=.FALSE.
        LOBSTL=.FALSE.
        LOBS  =.FALSE.
        LSIMOB=.FALSE.

! needed for nstar2 & nstop2 & nstp
! and to allocate sp5 again (suunlt in sim4d)

        CALL SU2YOM
        CALL SUALLT
        WRITE(NULOUT,*) 'NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2 =',
     &   NSTOP,NSTART,NSTP,NSTEP,NSTAR2,NSTOP2

        IRITZREAD=1
        MSKFVEC=1

!    IRITZREAD is reset to NSEC1(44) later

!       ---------------------------------------------------------------
        DO JEIG=1,NEIGEVO
!       ---------------------------------------------------------------
          IF(JEIG.LE.IRITZREAD) THEN

!     3.2 Read a perturbation

            CALL RDTLLCZ(IINSV,ZVEIG)

!     - control

!     NSEC1(42) = singular vector number
!     NSEC1(54-55) = they are used to store the ritz numbers (set in
!                    NALAN1). Given RITZ, then:
!                    NSEC1(54)=NINT( LOG10(RITZ)-5 )
!                    NSEC1(55)=NINT( RITZ/( EXP(LOG(10.)*NSEC1(54) )
!                    Thus: RITZ=NSEC1(55)*EXP( LOG(10.)*NSEC1(54) )

            WRITE(NULOUT,'('' >> CVA1: JEIG='',I5)') JEIG
            WRITE(NULOUT,'('' SV number -  NSEC1(42)='',I5)')
     &        NSEC1(42)
            WRITE(NULOUT,'('' NSEC1(54)='',I10)') NSEC1(54)
            WRITE(NULOUT,'('' NSEC1(55)='',I10)') NSEC1(55)
            ZRITZ=NSEC1(55)*EXP( LOG(10.)*NSEC1(54) )
            WRITE(NULOUT,'('' RITZ     ='',E12.5)') ZRITZ

            IRITZREAD=NSEC1(44)

!     3.3 Linear model integration

            CALL SCAAS(NVADIM,ZVEIG,ZVEIG,ZPS01)
            CALL CAIN(NVADIM,ZVEIG)
!JAN            NSIM4D=NSIM4DL

!     3.3.1 TL integration

            IF (LWRISKF) THEN
              N1HIS=1
              NFRHIS = 1
              NHISTS(0) = 1
              NHISTS(1) = NWRISKF
            ELSE
              N1HIS=0
            ENDIF

            LTWSKFY=.TRUE.
            CALL CNT3TL
            LTWSKFY=.FALSE.

!     3.3.2 Local projection operator

!           IF(LOCNORM) CALL LCNORTL

!     3.3.3 Output the final state in unit IEV98

            CALL CAININ  (NVADIM,VAZG)
            CALL WRTLLCZ (IOUSV,VAZG)

            CALL SCAAS(NVADIM,VAZG,VAZG,ZPS03)
            WRITE(NULOUT,'('' Growth rate test '')')
            WRITE(NULOUT,'('' <x;M*x>       = '',E26.20)') ZPS01
            WRITE(NULOUT,'('' <TL*x;M*TL*x> = '',E26.20)') ZPS03
            WRITE(NULUSR4,'('' Growth rate test '')')
            WRITE(NULUSR4,'('' <x;M*x>       = '',E26.20)') ZPS01
            WRITE(NULUSR4,'('' <TL*x;M*TL*x> = '',E26.20)') ZPS03

!      3.3.4 Adjoint integration for Simplified Kalman Filter vectors

            IF (LWRISKF) THEN
              CALL CAININAD(NVADIM,VAZG)
              IF (LOCNORM) CALL LCNORAD
              N1HIS=1
              NFRHIS = 1
              NHISTS(0) = 1
              NHISTS(1) = NWRISKF
              LTWSKFZ=.TRUE.
              CALL CNT3AD
              LTWSKFZ=.FALSE.
            ENDIF

            MSKFVEC=MSKFVEC+1
          ENDIF
!       --------------------------------------------------------------
        ENDDO
!       --------------------------------------------------------------
      ENDIF
!     -----------------------------------------------------------------

!     Close files svifs and svevo

      IOMASTER=1
      IF(MYPROC.EQ.IOMASTER) THEN     
        IRET=0
        CALL PBCLOSE(IINSV,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'('' >> Sub CUN2: PBCLOSE FAILED on svifs'')')
          WRITE(NULOUT,'(''              IRET='',I10)') IRET
          CALL ABOR1('CUN2: PBCLOSE FAILED')
        ENDIF

        IRET=0
        CALL PBCLOSE(IOUSV,IRET)
        IF(IRET.NE.0) THEN
          WRITE(NULOUT,'('' >> Sub CUN2: PBCLOSE FAILED on svevo'')')
          WRITE(NULOUT,'(''              IRET='',I10)') IRET
          CALL ABOR1('CUN2: PBCLOSE FAILED')
        ENDIF
      ENDIF
!     -----------------------------------------------------------------

      WRITE(NULOUT,*) 'END OF JACOBI-DAVIDSON'
      STOP
      RETURN
      END SUBROUTINE CUN3
!     -----------------------------------------------------------------
