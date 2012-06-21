      SUBROUTINE SUVAR(KULOUT)

!**** *SUVAR*   - Routine to initialize variational flags common

!     Purpose.
!     --------
!           Initialize variational control common
!**   Interface.
!     ----------
!        *CALL* *SUVAR(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMVAR

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Authors.
!     -------
!        Philippe Courtier  and Jean-Noel Thepaut *DMN/ECMWF*

!     Modifications.
!     --------------
!        Original : 90-12-01
!        modified by F.Rabier and J.N Thepaut : 91-01-15
!        J.N Thepaut : 91-02-15  (JC management)
!        J.N Thepaut : 91-08-22  (diagnostics 4D var with real obs.)
!        Bill Heckley: 91-06-06  (Jg management)
!        Bill Heckley and Ross Hoffman: 92-03-06  (RXMIN defined in SUVAR)
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by J.N. Thepaut : 93-06-10 Lanczos parameters.
!        Modified by F. Rabier : 95-01-25 Option LSTEP for sensitivity.
!        Modified by Mike Fisher  : 95-01-20 CGL parameters
!        Modified by Mike Fisher  : 95-09-20 setup for RCVGE
!        Modified by F. Bouttier  : 96-01-12 replace .not.LOBSDIF by LOBSTL
!        Modified by Mike Fisher  : 95-09-20 setup for RCVGE
!        Modified by J.N. Thepaut : 95-01-10 Full-Pos parameters in variational.
!        Modified by E. Andersson : 98-06-18 Bg errors for radiances
!        Modified by E. Andersson : 98-08-05 TOVS control variable
!     -------------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULNAM
      USE YOMVAR   , ONLY : JPNRFT   ,NREFTS   ,NANATS   ,NGRATS   ,
     &            NCANTS   ,CFNSIGB  ,CFNSIGA  ,CFNSIGF  ,CFNPCV   ,
     &            CIOANE   ,NITER    ,NSIMU    ,NINFRA   ,NCVGE    ,
     &            NMIMP    ,N1GC     ,NSIM4D   ,NTRNC    ,NDIAG    ,
     &            NFRREF   ,NFRANA   ,NFRCAN   ,NFRGRA   ,NSIM4DL  ,
     &            NUPTRA   ,NMAXLAN  ,NEWITER  ,NPCVECS  ,NBGVECS  ,
     &            NFGFCLEN ,RDX      ,ALPHAG   ,RXMIN    ,EVBCGL   ,
     &            RCVGE    ,R_NORM_REDUCTION_ABORT_LEVEL,LINDES   ,
     &            LTEST    ,LTRREF   ,LOBSNMI  ,LZOWA    ,LNORT0   ,
     &            LJC      ,LJCNMI   ,LJCNMTL  ,LANDIA   ,LFODIA   ,
     &            LMADIA   ,LWRIFI   ,LTWANA   ,LTWGRA   ,LAVCGL   ,
     &            LMPCGL   ,LTWINC   ,LMOSCA   ,LMOSCARQ ,LVARLAN  ,
     &            LGRASCAL ,LWRIBVEC ,LWRIEVEC ,LWRISIGB ,LWRISIGA ,
     &            LWRISIGF ,LIOANE   ,LIOPCCGL ,LIOWKCGL ,LIOEVCGL ,
     &            L_CHECK_CONVERGENCE,NBGTRUNC ,LBGTRUNC ,LADVSIGA ,
     &            LTOVSCV  ,LBGOBS   ,LBGM     ,LEKF     ,LWREINI
      USE YOMSENS  , ONLY : LGRVOL   ,NPSCAL   ,NGNMI    ,NJROPT   ,
     &            RPLON    ,RPLAT    ,SIGOR    ,ESIGOR   ,SCALOR   ,
     &            LOROCTV  ,LSTEP    ,LMINI
      USE YOMVRTL  , ONLY : L131TL   ,L801TL   ,LTLINT   ,LTRJPR   ,
     &            LOBSTL
      USE YOMVFP   , ONLY : LREFFP   ,LRFTLFP  ,LANAFP   ,LARCHFP  ,
     &            LSPINT
      USE YOMCT0   , ONLY : NCONF    ,LOBSC1
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMTNEWT , ONLY : LTNEWT   ,NITERIN  ,GREDTN   ,MEMTN

      IMPLICIT LOGICAL(L)
#include "namvar.h"
#include "namvrtl.h"
#include "namsens.h"
#include "namvfp.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

!        1.1 Set implicit default values

      LINDES=.TRUE.
      LTEST =.FALSE.
      L_CHECK_CONVERGENCE = .TRUE.
      R_NORM_REDUCTION_ABORT_LEVEL = 0.01
      LEKF=.FALSE.
      IF (NCONF/100.EQ.0) THEN
        LJC   =.FALSE.
      ELSE
        LJC   =.TRUE.
      ENDIF
      LJCNMI=.FALSE.
      LJCNMTL=.TRUE.
      LANDIA=.FALSE.
      LFODIA=.FALSE.
      LMADIA=.FALSE.
      LTRREF=.FALSE.
      LAVCGL=.FALSE.
      LMPCGL=.FALSE.
      LIOPCCGL=.FALSE.
      LIOWKCGL=.FALSE.
      LIOEVCGL=.FALSE.
      LWRIBVEC=.FALSE.
      LWRIEVEC=.FALSE.
      LWRISIGB=.FALSE.
      LWRISIGA=.FALSE.
      LWRISIGF=.FALSE.
      LADVSIGA=.FALSE.
      LIOANE=.FALSE.
      CIOANE = 'CANERV'
      LOBSNMI=.FALSE.
      LZOWA=.TRUE.
      LWREINI=.FALSE.         
      LNORT0=.FALSE.
      LWRIFI=.TRUE.
      LTWANA=.FALSE.
      LTWGRA=.FALSE.
      LTWINC=.FALSE.
      LOROCTV=.FALSE.
      IF(NCONF/100.EQ.8.AND.NCONF.NE.801) LOROCTV=.TRUE.
      LSTEP=.FALSE.
      LMINI=.FALSE.
      NITER =50
      NSIMU =60
      NINFRA=10
      NPCVECS = 10
      EVBCGL = 1e-1
!  NINFRA WILL BE CHANGED IN SUIOMI ACCORDING TO LWARM
      NCVGE=-1
      RCVGE=10.
      NFGFCLEN=6
      NMIMP=4
      N1GC=13
      NSIM4D=0
      NSIM4DL=999
      NTRNC=0
      NDIAG=1
      RDX=1.E-13
      ALPHAG=1.E+6
      RXMIN = SQRT(EPSILON(Z))
      NFRREF=1
      DO J=0,JPNRFT
        NREFTS(J)=0
      ENDDO
      NFRANA=10
      DO J=0,JPNRFT
        NANATS(J)=0
      ENDDO
      NFRGRA=1000
      DO J=0,JPNRFT
        NGRATS(J)=0
      ENDDO
      NFRCAN=6
      DO J=0,JPNRFT
        NCANTS(J)=0
      ENDDO
      LMOSCARQ=.FALSE.
      LMOSCA=.FALSE.
      LVARLAN=.FALSE.
      LGRASCAL=.FALSE.
      NUPTRA=99999
      NMAXLAN=10
      NEWITER=NITER
      NBGVECS=0
      LBGTRUNC=.TRUE.
      NBGTRUNC=1000
      LBGOBS=.FALSE.
      LBGM=.FALSE.
      LTOVSCV=.FALSE.
      CFNSIGB='sigma_b'
      CFNSIGA='sigma_a'
      CFNSIGF='sigma_f'
      CFNPCV ='precon'
! Variables related to NAMSENS
      NPSCAL=1
      NGNMI=0
      RPLON=0.
      RPLAT=45.
      SIGOR=0.1
      ESIGOR=10.
      SCALOR=1.

      L131TL=.FALSE.
      L801TL=.FALSE.
      LOBSTL=.FALSE.
      LTLINT=.FALSE.
      LTRJPR=.FALSE.
      LGRVOL=.FALSE.
      NJROPT=1

      LARCHFP=.FALSE.
      LSPINT=.FALSE.

      LTNEWT =.FALSE.
      NITERIN=10
      MEMTN=10
      GREDTN=0.1

!     1.2 Modify default values according to LECMWF

      IF (LECMWF) THEN
        NGRATS(0)=1
        NGRATS(1)=1
        LWRIFI=.FALSE.
      ELSE
      ENDIF

!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

      CALL POSNAM(NULNAM,'NAMVAR')
      READ(NULNAM,NAMVAR)

      CALL POSNAM(NULNAM,'NAMVRTL')
      READ(NULNAM,NAMVRTL)

      CALL POSNAM(NULNAM,'NAMSENS')
      READ(NULNAM,NAMSENS)

      CALL POSNAM(NULNAM,'NAMVFP')
      READ(NULNAM,NAMVFP)

      IF(.NOT.LJCNMI.AND..NOT.LJCNMTL) THEN
        LJC=.FALSE.
      ENDIF

!*       2.1   Make sure AN diagnostics switches don't interfere
!*             with other configurations.
      IF (NCONF/100.NE.1) THEN
        NFRANA=1
        DO J=0,JPNRFT
          NANATS(J)=0
        ENDDO
        NFRGRA=1
        DO J=0,JPNRFT
          NGRATS(J)=0
        ENDDO
      ENDIF

!*       2.2   Sensitivity configurations 8xx
      IF (NCONF/100.EQ.8) THEN
        NFRGRA=1
        NGRATS(0)=0
        LWRIFI=.FALSE.
      ENDIF

!*       2.3   Check & Alter obviously wrong namelist variables

!     check: OBSTL requires L131TL
      IF (.NOT.L131TL) LOBSTL=.FALSE.

!*    check: LAVCGL requires config 131
      IF (NCONF.NE.131) LAVCGL = .FALSE.

!*    check: Set default convergence critereon
      IF (MIN(10.**(-NCVGE) , RCVGE) .GE. 1.) NCVGE = 2
      RCVGE = MIN (10.**(-NCVGE) , RCVGE)

!*    check: NUPTRA must be specified in the namelist for security
      IF ( (LOBSC1.OR.(NCONF==131)) .AND. (NUPTRA==99999) )
     &  CALL ABOR1('NUPTRA must be specified in NAMVAR (e.g.-1)')

!*    check: LBGOBS and LBGM require randomisation
      IF(LBGOBS .AND. NBGVECS.EQ.0)
     &  CALL ABOR1('LBGOBS requires randomisation, but NBGVECS=0')
      IF(LBGM .AND. NBGVECS.EQ.0)
     &  CALL ABOR1('LBGM requires randomisation, but NBGVECS=0')

!      -----------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(KULOUT,'('' COMMON YOMVAR '')')
      WRITE(KULOUT,'('' LINDES = '',L2,'' LTEST = '',L2
     &    ,'' LTRREF = '',L2,'' LOBSNMI = '',L2,'' LZOWA = '',L2
     &    ,'' LWREINI = '',L2)')
     & LINDES,LTEST,LTRREF,LOBSNMI,LZOWA,LWREINI
      WRITE(KULOUT,'('' LJC = '',L2,'' LJCNMI = '',L2
     &    ,'' LJCNMTL= '',L2,'' ALPHAG = '',E13.7,/
     &    ,'' LANDIA = '',L2,'' LMADIA = '',L2
     &    ,'' LFODIA = '',L2,'' LGRASCAL = '',L2,'' LAVCGL = '',L2,/
     &    ,'' LWRISIGB= '',L2,'' LWRISIGA= '',L2,'' LWRISIGF= '',L2,/
     &    ,'' LWRIBVEC= '',L2,'' LWRIEVEC= ''L2,'' LMPCGL= '',L2)')
     & LJC,LJCNMI,LJCNMTL,ALPHAG,LANDIA,LMADIA,LFODIA,LGRASCAL,
     & LAVCGL,LWRISIGB,LWRISIGA,LWRISIGF,LWRIBVEC,LWRIEVEC,LMPCGL
      WRITE(KULOUT,'('' NITER  = '',I6,'' NSIMU  = '',I6
     &     ,'' NINFRA = '',I6,'' RCVGE  = '',E13.7
     &     ,'' NEWITER= '',I6,'' NMIMP  = '',I6)')
     & NITER ,NSIMU ,NINFRA,RCVGE, NEWITER,NMIMP
      WRITE(KULOUT,'('' N1GC = '',I6,'' NSIM4D = '',I6
     &     ,'' NDIAG = '',I6,'' NSIM4DL = '',I6)')
     & N1GC,NSIM4D,NDIAG,NSIM4DL
      WRITE(KULOUT,'('' RDX  = '',E13.7,'' RXMIN = '',E13.7)')RDX,RXMIN
      WRITE(KULOUT,'('' NFRREF = '',I6,'' NFRANA = '',I6
     & ,'' NFRGRA = '',I6,'' NFRCAN = '',I6)')
     & NFRREF,NFRANA,NFRGRA,NFRCAN
      WRITE(KULOUT,*)' NREFTS = '
     & ,NREFTS(0),(NREFTS(J),J=1,ABS(NREFTS(0)))
      WRITE(KULOUT,*)' NANATS = '
     & ,NANATS(0),(NANATS(J),J=1,ABS(NANATS(0)))
      WRITE(KULOUT,*)' NGRATS = '
     & ,NGRATS(0),(NGRATS(J),J=1,ABS(NGRATS(0)))
      WRITE(KULOUT,*)' NCANTS = '
     & ,NCANTS(0),(NCANTS(J),J=1,ABS(NCANTS(0)))
      WRITE(KULOUT,'('' NUPTRA = '',I6,'' NBGVECS= '',I6
     &    ,'' LBGTRUNC= '',L2,'' NBGTRUNC= '',I6
     &    ,'' LBGOBS= '',L2,'' LBGM= '',L2)')
     & NUPTRA,NBGVECS,LBGTRUNC,NBGTRUNC,LBGOBS,LBGM
      WRITE(KULOUT,*) ' LTOVSCV=',LTOVSCV
      WRITE(KULOUT,*) ' LEKF=',LEKF
      WRITE(KULOUT,*) ' L_CHECK_CONVERGENCE = ',L_CHECK_CONVERGENCE
      WRITE(KULOUT,*) ' R_NORM_REDUCTION_ABORT_LEVEL = ',
     &                  R_NORM_REDUCTION_ABORT_LEVEL

      WRITE(KULOUT,'('' COMMON YOMSENS'')')
      WRITE(KULOUT,'('' LOROCTV = '',L2,'' LMINI = '',L2
     &    ,'' LSTEP = '',L2,'' NPSCAL = '',I6,'' NGNMI = '',I6)')
     & LOROCTV,LMINI,LSTEP,NPSCAL,NGNMI
      WRITE(KULOUT,'('' RPLON = '',E9.3,'' RPLAT = '',
     & E9.3,'' SIGOR = '',E9.3,'' ESIGOR = '',E9.3)')
     & RPLON,RPLAT,SIGOR,ESIGOR
      WRITE(KULOUT,'('' SCALOR = '',E9.3,'' LGRVOL = '',L2,
     & '' NJROPT = '',I6)') SCALOR,LGRVOL,NJROPT

      WRITE(KULOUT,'('' COMMON YOMVRTL '')')
      WRITE(KULOUT,'('' L131TL = '',L2,'' L801TL = '',L2
     &    ,'' LTRJPR = '',L2,'' LOBSTL = '',L2)')
     & L131TL,L801TL,LTRJPR,LOBSTL

      WRITE(KULOUT,'('' COMMON YOMVFP '')')
      WRITE(KULOUT,'('' LARCHFP = '',L2,'' LREFFP = '',L2
     &   ,'' LRFTLFP = '',L2,'' LANAFP = '',L2,'' LSPINT = '',L2)')
     & LARCHFP,LREFFP,LRFTLFP,LANAFP,LSPINT

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUVAR
