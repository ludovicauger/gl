SUBROUTINE SUSCAL(YDGEOMETRY,YDFIELDS,YDMTRAJ,STRUCT,YDVARBC,YD_JB_STRUCT)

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
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!    ----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYN   , ONLY : YRDYN
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : NCONF, NCNTVAR, LGUESS, LBACKG, LELAM, LECMWF
USE YOMCST   , ONLY : RCPD, RLVTT
USE YOMCVA   , ONLY : CVA_DATA, SCALP_STRUCT_TYPE
USE YOMVAR   , ONLY : LTOVSCV, LJCDFI, LMODERR, LVARBC, LINITCV, LTSCV
USE YOMLCZ   , ONLY : NLANNORM, COEQTERM, LSCALC, LFORCE,&
 & L_UNPREDICTABLE_COMPONENTS, NRITZNUMB, NRITZGBH1, NRITZGBH2
USE YOMMP0   , ONLY : MY_REGION_NS, MY_REGION_EW
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMVERT  , ONLY : YRVAB
USE IOSTREAM_MIX, ONLY : SETUP_IOSTREAM,TYPE_IOSTREAM,CLOSE_IOSTREAM
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR, ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC, INVERSE
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
USE YOMLAP, ONLY : YRLAP
USE VARBC_CLASS,ONLY: CLASS_VARBC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)      :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

TYPE(SCALP_STRUCT_TYPE), POINTER :: STRUCT

TYPE(CONTROL_VECTOR) :: YL_ZSCAL
TYPE(TYPE_IOSTREAM)  :: YL_IOSTR_SCALW

INTEGER(KIND=JPIM) :: ILEV, IM, INM, IOMASTER, JIR,&
 & JLEV, JMLOC, JN, JSCALE, JLON, ISTLON, IENDLON, ILATG, JGLAT,&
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
#include "suscal_jb.intfb.h"
#include "suscalmerr.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSCAL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NPROMA=>YDDIM%NPROMA, NSMAX=>YDDIM%NSMAX, NUMP=>YDDIM%NUMP, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & REFGEO=>YRDYN%REFGEO, SIDELP=>YRDYN%SIDELP, SIRPRG=>YRDYN%SIRPRG, &
 & SIRPRN=>YRDYN%SIRPRN, SITR=>YRDYN%SITR, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0, RLAPDI=>YRLAP%RLAPDI, &
 & RLAPIN=>YRLAP%RLAPIN, &
 & MYLEVS=>YDMP%MYLEVS, NPSP=>YDMP%NPSP)

!      -----------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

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

IF (LINITCV) CALL SUSCAL_JB(YDGEOMETRY,YDFIELDS,YDMTRAJ,STRUCT%YSCALP%INITCV,YD_JB_STRUCT)
IF (LMODERR) CALL SUSCALMERR(YDMP,STRUCT%YSCALP)
IF (LTOVSCV)    STRUCT%YSCALP%TOVSCV(:)=1.0_JPRB
IF (LELAM)      STRUCT%YSCALP%LAMCV (:)=1.0_JPRB
IF (CVA_DATA%NVAPARAM>0) STRUCT%YSCALP%PARAMS(:)=1.0_JPRB
IF (LTSCV)      STRUCT%YSCALP%TSCV(:)=1.0_JPRB
IF (LVARBC) CALL YDVARBC%PARAM_ONE

!     Overwrite SPA3-SPA2 and SPA1 to define the inner product for the Jc
!     cost function based on the digital filter.

IF (LJCDFI .AND. .NOT. LELAM) THEN
  CALL SUPREPJCDFI(YDGEOMETRY,NULOUT)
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
      CALL WRTLLCZ(YDGEOMETRY,YL_IOSTR_SCALW,STRUCT%YSCALP)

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
              YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)&
               & *RLAPDI(JN)*RLAPDI(JN)*RLAPDI(JN)  
              YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)&
               & *RLAPDI(JN)*RLAPDI(JN)*RLAPDI(JN)  
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      CALL ALLOCATE_CTLVEC(YL_ZSCAL)
      CALL CAININ(YDGEOMETRY,YDGFL,YL_ZSCAL,YDVARBC)
      CALL WRTSV(YDGEOMETRY,YDFIELDS,YDMTRAJ,YL_ZSCAL,0,YDVARBC)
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
