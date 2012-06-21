      SUBROUTINE CUN2


      USE YOMDIM   , ONLY : NFGPUA   ,LGPL     ,LGPI     ,LGPA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LTRAJ
      USE YOMCT1   , ONLY : N1POS    ,N1HIS    ,N1GDI    ,N1SDI
      USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG
      USE YOMVAR   , ONLY : NSIM4D   ,NSIM4DL
      USE YOMLCZ   , ONLY : NITERL   ,NEIGEVO  ,XKAPA    ,LANCZOS  ,
     &            LEVOLC
      USE YOMGRB   , ONLY : NSEC1
      USE YOMMP    , ONLY : MYPROC

#ifdef DOC

!**** *CUN2*  - Level 2 control for unstable mode computation


!     Purpose.
!     --------
!           Compute mean trajectory and call the Lanczos NAG solver

!**   Interface.
!     ----------
!        *CALL* *CUN2*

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
!                  NALAN1 - Connection to Lanczos algorithm
!     Reference.
!     ----------
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Roberto Buizza :                   *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-02-25
!        Modification: R Buizza  93-10-27 Covariance matrix constraint
!                      R Buizza  94-01-28 To read trajectory from miotra
!                      R Buizza  94-11-02 To avoid memory overwrite
!                      L Isaksen 96-02-20 Change VATRA to ZVATRA
!                       Buizza   96-06-05 Output in GRIB format 
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------
      REAL ZVEIG(NVADIM)
      REAL,ALLOCATABLE :: ZVATRA(:)
!     ------------------------------------------------------------------

!*    1. Initializations.
!     -------------------

!     1.1 Initialize YOMCT2

      CALL SU2YOM

!     1.2  Allocate extra space for trajectory

      CALL SUALLT

!     1.3 Initialization of the perturbation

      ZVALU=.000001
      CALL SUPERT(0,VAZX,ZVALU)

!     1.4 Trajectory computation

      CALL SPNORM(0)
      N1HIS=1

!     Trajectory computation
!     (trajectory is computed only if LTRAJ=.F., otherwise it is read
!      from the file miotra, where it has been writted before, e.g.
!      because computed at higher resolution)

      IF(.NOT.LTRAJ) THEN     
        WRITE(NULOUT,'('' >> Sub CUN2 : COMPUTE TRAJECTORY'')')
        CALL CNT3
      ELSE
        WRITE(NULOUT,'('' >> Sub CUN2 : TRAJECTORY READ'')')
      ENDIF
!     -----------------------------------------------------------------

!*    2. Calculation of the modes that maximize the norm defined by SUSCAL
!     --------------------------------------------------------------------

!*    2.1 Define parameters

      IMPX=NVADIM+1
      NSIM4D=0
      N1SDI=0
      N1GDI=0
      N1POS=0

!     Re-set some variable used in the prognostic cloud scheme to
!     run TL and AD

      WRITE(NULOUT,'('' >> Sub CUN2 '')')
      WRITE(NULOUT,'('' Progn cloud scheme: traj computed with:'')')
      WRITE(NULOUT,'('' LGPL='',L1)') LGPL
      WRITE(NULOUT,'('' LGPI='',L1)') LGPI
      WRITE(NULOUT,'('' LGPA='',L1)') LGPA
      WRITE(NULOUT,'('' NFGPUA='',I5)') NFGPUA
      WRITE(NULOUT,'('' Re-set these variables to run TL-AD'')')

      LGPL=.FALSE.
      LGPI=.FALSE.
      LGPA=.FALSE.
      NFGPUA=0

      WRITE(NULOUT,'('' Progn cloud scheme: TL/AD computed with:'')')
      WRITE(NULOUT,'('' LGPL='',L1)') LGPL
      WRITE(NULOUT,'('' LGPI='',L1)') LGPI
      WRITE(NULOUT,'('' LGPA='',L1)') LGPA
      WRITE(NULOUT,'('' NFGPUA='',I5)') NFGPUA

!*    2.2 Define the initial vector for Lanczos

      IF(LANCZOS) THEN

!*    2.3 Lanczos computation of the eigensystem:
!         - define the Lanczos parameters
!           - IDIM    : problem dimension
!           - IWRKDIM : dimension of the working array
!           - IITER   : maximum number of Lanczos iteration
!           - IWEIG   : maximum number of wanted eigenvalues
!           - ZKAPA   : accetable precision for an eigenvalue
!             (see LANNAG documentation for further details)
!         - call routine at level 1 NALAN1

        IDIM=NVADIM
        IITER=NITERL

!     To avoid the possibility of memory overwriting the maximum 
!     number of wanted eigenvalues has been set equal to the maximum 
!     number of iterations (R Buizza - 02/11/94)

!       IWEIG=NWEIGL

        IWEIG=NITERL

        IWRKDIM=6*IDIM+10+4*IITER+IITER*IITER
        ZKAPA=XKAPA

        IMTRA=IWRKDIM+2*NITERL+1
        WRITE(NULOUT,*) ' Work array size (ex-NMTRA) = ',IMTRA
        ALLOCATE(ZVATRA(IMTRA))
        DO J=1,NVADIM
          ZVATRA(J)=VAZX(J)
        ENDDO

        CALL NALAN1 (IDIM,IWRKDIM,IITER,IWEIG,ZKAPA,ZVATRA,IMTRA)
      ENDIF
!     ------------------------------------------------------------------

!*    3. Test the growth rate of some modes
!     -------------------------------------

      IF(LEVOLC) THEN

!     Open files: input svifs where SVs(t=0) have been written by NALAN1
!                 output svevo where to write SVs(t=tend)

        IOMASTER=1
        IF(MYPROC.EQ.IOMASTER) THEN
          IRET=0
          CALL PBOPEN(IINSV,'svifs','R',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'('' >> Sub CUN2: PBOPEN FAILED on svifs'')')
            WRITE(NULOUT,'(''              IRET='',I10)') IRET
            CALL ABOR1('CUN2: PBOPEN FAILED')
          ENDIF

          IRET=0
          CALL PBOPEN(IOUSV,'svevo','W',IRET)
          IF(IRET.NE.0) THEN
            WRITE(NULOUT,'('' >> Sub CUN2: PBOPEN FAILED on svevo'')')
            WRITE(NULOUT,'(''              IRET='',I10)') IRET
            CALL ABOR1('CUN2: PBOPEN FAILED')
          ENDIF
        ENDIF

!       Set IRITZREAD equal to the number of computed singular vectors
!       (local sector NSEC1(44)

        IRITZREAD=1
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

            WRITE(NULOUT,'('' >> CUN2: JEIG='',I5)') JEIG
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
            NSIM4D=NSIM4DL

!     3.3.1 TL integration

            N1HIS=0
            CALL CNT3TL
            N1HIS=1

!     3.3.2 Local projection operator

!           IF(LOCNORM) THEN
!             CALL LCNORTL
!           ENDIF

!     3.3.3 Ouput the finale state in unit IEV98

            CALL CAININ(NVADIM,VAZG)
            CALL WRTLLCZ (IOUSV,VAZG)

            CALL SCAAS(NVADIM,VAZG,VAZG,ZPS03)
            WRITE(NULOUT,'('' Growth rate test '')')
            WRITE(NULOUT,'('' <x;M*x>       = '',E26.19)') ZPS01
            WRITE(NULOUT,'('' <TL*x;M*TL*x> = '',E26.19)') ZPS03
          ENDIF
!       --------------------------------------------------------------
        ENDDO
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
!       --------------------------------------------------------------
      ENDIF
!     -----------------------------------------------------------------
      RETURN
      END SUBROUTINE CUN2
!     -----------------------------------------------------------------
