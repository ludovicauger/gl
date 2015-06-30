SUBROUTINE SUSCAL (YDFIELDS,YDMTRAJ,STRUCT)

!**** *SUSCAL*  - Initialize scalar product for variational job

!     Purpose.
!     --------
!           Initialize scalar product used for e.g. the minimization
!        and testing of adjoints.
!**   Interface.
!     ----------
!        *CALL* *SUSCAL

!        Explicit arguments :
!        --------------------
!        struct - the SCALP_STRUCT_TYPE structure to initialise

!        Implicit arguments :
!        --------------------
!        Too many

!     Method.
!     -------
!        See documentation

!     Externals.    CAININ - inverse of the Canonical injection
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*  87-10-15

!     Modifications.
!     --------------
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Y.Tremolet  02-08-06 : Use control_vectors.
!      D.Dee       04-01-23 : Variational bias correction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher      17-Mar-2004 Wavelet Jb
!      Y.Tremolet    10-Jun-2004 Initial condition optional in control variable
!      P.Burton :  29-09-04 LVARBC cleanup
!      M.Hamrud      01-May-2006 Generalized IO scheme
!      N.Gustafsson  07-Mar-2011 Bug-fixing for the lelam case
!      M.Fisher      15-Feb-2013 put SCALP arrays in a structure
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!    ----------------------------------------------------------------

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYN   , ONLY : YRDYN
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : NCONF, NCNTVAR, LGUESS, LBACKG, LELAM, LECMWF
USE YOMCST   , ONLY : RCPD, RLVTT
USE YOMCVA   , ONLY : CVA_DATA, SCALP_STRUCT_TYPE
USE YOMVAR   , ONLY : LTOVSCV, LJCDFI, LMODERR, LVARBC, LINITCV, LTSCV
USE YOMLCZ   , ONLY : NLANNORM, COEQTERM, LSCALC, LFORCE, &
 & L_UNPREDICTABLE_COMPONENTS, NRITZNUMB, NRITZGBH1, NRITZGBH2
USE YOMMP0   , ONLY : MY_REGION_NS, MY_REGION_EW
USE YOMMP    , ONLY : YRMP
USE YOMJG    , ONLY : JB_STRUCT
USE YOMVERT  , ONLY : YRVAB
USE VARBC_TABLE, ONLY : YVARBC
USE VARBC_SETUP, ONLY : NOBGROUP ,NOBPARAM
USE IOSTREAM_MIX, ONLY : SETUP_IOSTREAM,TYPE_IOSTREAM,CLOSE_IOSTREAM
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC, INVERSE
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
USE YOMLAP, ONLY : YRLAP

IMPLICIT NONE

TYPE(FIELDS), INTENT(INOUT)      :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
TYPE(SCALP_STRUCT_TYPE), POINTER :: STRUCT

TYPE(CONTROL_VECTOR) :: YL_ZSCAL
TYPE(TYPE_IOSTREAM)  :: YL_IOSTR_SCALW

INTEGER(KIND=JPIM) :: ILEV, IM, INM, IOMASTER, JIR,&
 & JLEV, JMLOC, JN, JSCALE, JLON, ISTLON, IENDLON, ILATG, JGLAT, &
 & IOFF1, IOFF2, IOFF3, JFLD, JG  

REAL(KIND=JPRB) :: ZMFACT, ZRGEO, ZSIQR, ZQFACT, ZFRAC, ZPRES, ZGAW
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "abor1.intfb.h"
#include "cainin.intfb.h"
#include "scaljgg.intfb.h"
#include "scaljgs.intfb.h"
#include "suprepjcdfi.intfb.h"
#include "wrtllcz.intfb.h"
#include "wrtsv.intfb.h"
#include "suscalmerr.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSCAL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF)
ASSOCIATE(NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, NUMP=>YRDIM%NUMP, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, &
 & REFGEO=>YRDYN%REFGEO, SIDELP=>YRDYN%SIDELP, SIRPRG=>YRDYN%SIRPRG, &
 & SIRPRN=>YRDYN%SIRPRN, SITR=>YRDYN%SITR, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0, RLAPDI=>YRLAP%RLAPDI, &
 & RLAPIN=>YRLAP%RLAPIN, &
 & MYLEVS=>YRMP%MYLEVS, NPSP=>YRMP%NPSP)

!      -----------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

CALL GSTATS(1830,0)
JB_STRUCT%JB_DATA%SPJB = 1.0_JPRB
ZSIQR=1.E-5_JPRB

IF (LVARBC) THEN
  IF (NOBPARAM/=CVA_DATA%NVAPARAM) &
   & CALL ABOR1('SUSCAL: Parameter section of control variable wrong length')  
  DO JG = 1, NOBGROUP
    YVARBC(JG)%APARAMS(:) = 1.0_JPRB
  ENDDO
ENDIF

!     Energy in configuration 601 - Modification Roberto Buizza
!     - if NLANNORM=1 norm=total energy with q-term
!     - if NLANNORM=2 norm=kinetic energy
!     - if NLANNORM=3 norm=squared vorticity
!     - if NLANNORM=4 norm=squared stream-function
!     - if NLANNORM=5 norm=rotational kinetic energy
!     - if NLANNORM=6 norm=analytical function (to be coded)

!*       1.1  SCALAR PRODUCT ENERGY 3D

IF((NCONF == 131 .AND..NOT.LGUESS).OR.(&
   & NCONF == 601 .AND. .NOT.L_UNPREDICTABLE_COMPONENTS) .OR. &
   & ANY(SPREAD(NCONF,1,4) == (/1,401,501,801/))) THEN  
  JB_STRUCT%JB_DATA%SPJB = 0.0_JPRB
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          IF(NCONF == 601) THEN
            IF(NLANNORM == 1) THEN
              JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=COEQTERM*ZMFACT &
               & *( (RLVTT**2)/(RCPD*SITR) )&
               & *SIDELP(ILEV)/2.0_JPRB  
            ELSEIF(NLANNORM == 2) THEN
              JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
            ELSEIF(NLANNORM == 3) THEN
              JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*SIDELP(ILEV)/2.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=0.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
            ELSEIF(NLANNORM == 4) THEN
              JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=+ZMFACT*(RLAPIN(JN)**2)*SIDELP(ILEV)/2.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=0.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
            ELSEIF(NLANNORM == 5) THEN
              JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=0.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
            ELSEIF(NLANNORM == 6) THEN
              JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=1.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=1.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=1.0_JPRB
              JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=1.0_JPRB
            ENDIF
          ELSE
            JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
            JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
            JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
            IF(NCONF == 801) THEN
              ZQFACT=0.0_JPRB
              ZFRAC =0.8
              ZPRES=YRVAB%VAH(ILEV)+YRVAB%VBH(ILEV)*1013.0E2
              IF ((ZPRES>3.E4).AND.(ZPRES<=8.E4)) THEN
                ZQFACT=(ZPRES-30000.)/50000.
              ELSEIF(ZPRES>8.E4) THEN
                ZQFACT=((ZFRAC-1.)*ZPRES+1013.0E2-&
                 & 80000.*ZFRAC)/(1013.0E2-80000.)  
              ENDIF
              IF (ZQFACT /= 0.0_JPRB) ZQFACT=1./ZQFACT 

              JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=  COEQTERM*ZMFACT*ZQFACT &
               & *( (RLVTT**2)/(RCPD*SITR) )&
               & *SIDELP(ILEV)/2.0_JPRB  
            ELSE
              JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=ZMFACT*RLVTT*SIDELP(ILEV)/ZSIQR/2.0_JPRB
            ENDIF
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDDO

  IF (NPSP==1) THEN
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
      DO JIR=0,MIN(1,IM)
        DO JN=IM,NSMAX
          INM=NASM0(IM)+(JN-IM)*2+JIR
          IF(NCONF == 601) THEN
            IF(NLANNORM == 1) THEN
              JB_STRUCT%JB_DATA%SPJB%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
            ELSEIF(NLANNORM > 1.AND.NLANNORM <= 5) THEN
              JB_STRUCT%JB_DATA%SPJB%SP(INM)=0.0_JPRB
            ELSEIF(NLANNORM == 6) THEN
              JB_STRUCT%JB_DATA%SPJB%SP(INM)=1.0_JPRB
            ENDIF
          ELSE
            JB_STRUCT%JB_DATA%SPJB%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
          ENDIF
          IF(LFORCE) JB_STRUCT%JB_DATA%SPJB%SP(INM)=0.0_JPRB
        ENDDO
      ENDDO
    ENDDO
  ENDIF
ENDIF

IF( NCONF == 801 .AND. LBACKG) THEN
  NCNTVAR=2
  CALL SCALJGS
  NCNTVAR=1
  JB_STRUCT%JB_DATA%SPJB%Q(:,:)=COEQTERM*JB_STRUCT%JB_DATA%SPJB%Q(:,:)
ENDIF

!*       1.2   VORTICITY EQUATION MODEL
!           (SCALAR PRODUCT ENSTROPHY OR ENERGY)

IF(ANY(SPREAD(NCONF,1,3) == (/202,422,522/))) THEN
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        JB_STRUCT%JB_DATA%SPJB%VOR(1,INM)=-ZMFACT*RLAPIN(JN)/2.0_JPRB
        JB_STRUCT%JB_DATA%SPJB%DIV(1,INM)=0.0_JPRB
        IF (NPSP == 1) JB_STRUCT%JB_DATA%SPJB%SP(  INM)=0.0_JPRB
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       1.3   SHALLOW-WATER

IF(ANY(SPREAD(NCONF,1,3) == (/201,421,521/))) THEN
!        --- SCALAR PRODUCT ENERGY ---
  ZRGEO=REFGEO
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        JB_STRUCT%JB_DATA%SPJB%VOR(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/2.0_JPRB
        JB_STRUCT%JB_DATA%SPJB%DIV(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/2.0_JPRB
        IF (NPSP == 1) THEN
          JB_STRUCT%JB_DATA%SPJB%SP (  INM)= ZMFACT/2.0_JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       1.5   3-D VARIATIONAL JOB

IF (NCONF == 131 .AND. LGUESS) THEN
!        COMPUTE INNER PRODUCT FOR JG - grid point computations
  IF (NCNTVAR == 1) THEN
    IF (JB_STRUCT%WJBCONF%LJBWAVELET) CALL ABOR1 ('WAVELET JB IS INCOMPATIBLE WITH NCNTVAR==1')
    CALL SCALJGG
  ENDIF

!        COMPUTE INNER PRODUCT FOR JG - spectral space computations

  IF (.NOT. JB_STRUCT%WJBCONF%LJBWAVELET) CALL SCALJGS
ENDIF

!*       1.6   FORECAST MODEL ENTROPY JOB

IF (NCONF==601 .AND. L_UNPREDICTABLE_COMPONENTS) THEN
  WRITE (NULOUT,*) 'UNPREDICTABLE COMPONENTS JOB: SCALAR PRODUCT IS SPECTRAL INNER PRODUCT'
  NCNTVAR=2
  CALL SCALJGS
  NCNTVAR=1
ENDIF

CALL GSTATS(1830,1)

!      -----------------------------------------------------------

!*       2.    Allocate scalar product array.
!              ------------------------------

  CALL ALLOCATE_CTLVEC(STRUCT%YSCALP)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'YSCALP  ',STRUCT%YSCALP%NSIZEL

  CALL ALLOCATE_CTLVEC(STRUCT%YRSCALP)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'YRSCALP ',STRUCT%YRSCALP%NSIZEL

  CALL ALLOCATE_CTLVEC(STRUCT%YSCALPSQRT)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'SCALPSQRT_',STRUCT%YSCALPSQRT%NSIZEL

  CALL ALLOCATE_CTLVEC(STRUCT%YRSCALPSQRT)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'RSCALPSQRT',STRUCT%YRSCALPSQRT%NSIZEL


!*       2.05  Initialize scalar product array.
!              --------------------------------

IF (LINITCV) THEN
  IF (JB_STRUCT%WJBCONF%LJBWAVELET) THEN
    STRUCT%YSCALP%INITCV%DATA = 0.0_JPRB

    DO JSCALE=1,JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1
      IOFF1=0
      IOFF3=0
      ILATG=JB_STRUCT%GRID_DEFINITION(JSCALE)%NPTRFLOFF
      DO JGLAT=JB_STRUCT%GRID_DEFINITION(JSCALE)%NFRSTLAT(MY_REGION_NS), &
         & JB_STRUCT%GRID_DEFINITION(JSCALE)%NLSTLAT(MY_REGION_NS)  

        ILATG=ILATG+1
        ISTLON  = JB_STRUCT%GRID_DEFINITION(JSCALE)%NSTA(ILATG,MY_REGION_EW)
        IENDLON = ISTLON-1 + JB_STRUCT%GRID_DEFINITION(JSCALE)%NONL(ILATG,MY_REGION_EW)
        ZGAW = JB_STRUCT%GRID_DEFINITION(JSCALE)%GW(JGLAT)/JB_STRUCT%GRID_DEFINITION(JSCALE)%NLOENG(JGLAT)
 
        DO JLON=ISTLON,IENDLON

          IOFF2=0
          DO JFLD=1,CVA_DATA%NVA3D
            DO JLEV=1,NFLEVG
              STRUCT%YSCALP%INITCV%DATA(STRUCT%YSCALP%INITCV%IBGN_SCALE(JSCALE)+IOFF1+IOFF2+IOFF3) = ZGAW
              IOFF2=IOFF2+NPROMA
            ENDDO
          ENDDO
          DO JFLD=1,CVA_DATA%NVA2D
            STRUCT%YSCALP%INITCV%DATA(STRUCT%YSCALP%INITCV%IBGN_SCALE(JSCALE)+IOFF1+IOFF2+IOFF3) = ZGAW
            IOFF2=IOFF2+NPROMA
          ENDDO

          IOFF1=IOFF1+1

          IF (MOD(IOFF1,NPROMA)==0) THEN
            IOFF1=0
            IOFF3=IOFF3 + NPROMA*(NFLEVG*CVA_DATA%NVA3D+CVA_DATA%NVA2D)
          ENDIF

        ENDDO
      ENDDO
    ENDDO
  ELSE
    STRUCT%YSCALP%INITCV%DATA=JB_STRUCT%JB_DATA%SPJB
  ENDIF
ENDIF

IF (LMODERR) CALL SUSCALMERR(STRUCT%YSCALP)
IF (LTOVSCV)    STRUCT%YSCALP%TOVSCV(:)=1.0_JPRB
IF (LELAM)      STRUCT%YSCALP%LAMCV (:)=1.0_JPRB
IF (CVA_DATA%NVAPARAM>0) STRUCT%YSCALP%PARAMS(:)=1.0_JPRB
IF (LTSCV)      STRUCT%YSCALP%TSCV(:)=1.0_JPRB

!     Overwrite SPA3-SPA2 and SPA1 to define the inner product for the Jc
!     cost function based on the digital filter.

IF (LJCDFI .AND. .NOT. LELAM) THEN
  CALL SUPREPJCDFI(NULOUT)
ENDIF

!     2.1   For nconf=801, scalp multiplied by 2 to get the gradient equal to
!           the final difference field at nstep=nstop
!           J=SCALP*(Xnstop - Xref)**2 ===> GradJ = Xnstop - Xref

IF (NCONF == 801) THEN
  STRUCT%YSCALP%DATA=2.0_JPRB*STRUCT%YSCALP%DATA
ENDIF

!*    2.2   Check positivness.

IF (MINVAL(STRUCT%YSCALP%DATA)<0.0_JPRB) CALL ABOR1('SUSCAL:SCALP NEGATIVE')

STRUCT%YSCALPSQRT%DATA = SQRT(STRUCT%YSCALP%DATA)
CALL INVERSE(STRUCT%YSCALP, STRUCT%YRSCALP)
CALL INVERSE(STRUCT%YSCALPSQRT, STRUCT%YRSCALPSQRT)

!     2.4   Write the weight SCALP  

IF(NCONF == 601) THEN
  IF(LSCALC) THEN
    IF (LECMWF) THEN

! grib format

      IOMASTER=1
      CALL SETUP_IOSTREAM(YL_IOSTR_SCALW,'CIO','scalw',CDMODE='w',KIOMASTER=IOMASTER)


!     Set some local sectors: set the singular vector number,
!     and the ritz values to 0

      NRITZNUMB=0
      NRITZGBH1=0
      NRITZGBH2=0

!     Write using wrtllcz subroutine
      CALL WRTLLCZ(YL_IOSTR_SCALW,STRUCT%YSCALP)

      CALL CLOSE_IOSTREAM(YL_IOSTR_SCALW)
    ELSE

! FA format

      WRITE(NULOUT,'('' >> Sub SUSCAL: ecriture fic FA'')')
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(JN-IM)*2+JIR
            DO JLEV=1,NFLEVL
              ILEV=MYLEVS(JLEV)
              JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)&
               & *RLAPDI(JN)*RLAPDI(JN)*RLAPDI(JN)  
              JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)&
               & *RLAPDI(JN)*RLAPDI(JN)*RLAPDI(JN)  
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      CALL ALLOCATE_CTLVEC(YL_ZSCAL)
      CALL CAININ(YDGFL,YL_ZSCAL)
      CALL WRTSV(YDFIELDS,YDMTRAJ,YL_ZSCAL,0)
      CALL DEALLOCATE_CTLVEC(YL_ZSCAL)
    ENDIF
  ENDIF
ENDIF
!      -----------------------------------------------------------
9910 FORMAT(' >> Subroutine SUSCAL <<')
9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!      -----------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSCAL',1,ZHOOK_HANDLE)
END SUBROUTINE SUSCAL
