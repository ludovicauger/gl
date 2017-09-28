SUBROUTINE CPCLIMI(YDFPGEOMETRY,YDFPWSTD,YDFPSTRUCT,YDGEOMETRY,YDSURF,YDMODEL,YDCFU,YDXFU,KFLD,KOD,PHALO,PFPOUT)

!**** *CPCLIMI*  - Interpolate climatology fields

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!       *CALL* *CPCLIMI*

!        EXPLICIT ARGUMENTS
!        --------------------

!     INPUT:
!     ------
!        KFLD         : number of gridpoint fields in output gridpoint buffer 
!        KOD          : grib codes

!     OUTPUT:
!     -------
!        PHALO        : interpolation buffer
!        PFPOUT       : output gridpoint buffer

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!         Called by SUFPWFPBUF.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      K. YESSAD (MARCH 1997) after routine CPCLIMO.

!     MODIFICATIONS.
!     --------------
!      G.Mozdzynski 02-10-01: support for radiation on-demand comms
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      R. El Khatib  20-May-2005 NFPWIDE moved to YOMWFPDS
!      R. El Khatib  17-Oct-2008 bf for ALADIN fullpos with equal distribution
!                             of C+I+E (RDISTR_E=1.)
!      K. Yessad Dec 2008: merge SLCOMM+SLCOMM1 -> SLCOMM.
!      K. Yessad Dec 2008: merge the different (E)SLEXTPOL.. -> (E)SLEXTPOL.
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!      G. Mozdzynski (May 2012): further cleaning
!      R. El Khatib  04-Dec-2012 Fix bounds checking issues created by recent "cleanings"
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2 (differentiation
!      between interpolation grid and output grid)
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      R. El Khatib 27-Jul-2016 interpolations over C+I+E
!      R. El Khatib 09-Sep-2016 Cleaning + temporary option for Boyd
!     ------------------------------------------------------------------

USE TYPE_MODEL         , ONLY : MODEL
USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMCFU             , ONLY : TCFU
USE YOMXFU             , ONLY : TXFU
USE PARKIND1           , ONLY : JPIM, JPRB
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMLUN             , ONLY : NULOUT
USE YOMCT0             , ONLY : LELAM
USE YOMMP0             , ONLY : NPROC
USE YOMFPC             , ONLY : NFPBOYD, LALLOFP, NFPCLI
USE PTRFP4             , ONLY : YRQGFP
USE YOMFPGEOMETRY, ONLY : TFPGEOMETRY, LFPDISTRIB
USE YOMWFPB, ONLY : TFPWSTD, TFPSUW
USE YOMFPDIM           , ONLY : NFPBFIN, NFPBFOUT
USE EINT_MOD, ONLY : SL_STRUCT
USE TYPE_FPRQPHYS, ONLY : ALLOCATE_FPRQPHY, DEALLOCATE_FPRQPHY
USE YOMAFN             , ONLY : GFP_PHYDS
USE YOMXFUB       , ONLY : XFUBUF
USE YOMGFUB       , ONLY : GFUBUF

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE (TFPGEOMETRY),  INTENT(IN) :: YDFPGEOMETRY
TYPE (TFPWSTD),  INTENT(IN) :: YDFPWSTD
TYPE(SL_STRUCT),   INTENT(IN) :: YDFPSTRUCT
TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)       ,INTENT(IN)    :: YDSURF
TYPE(MODEL)       ,INTENT(IN)    :: YDMODEL
TYPE(TCFU)        ,INTENT(IN)    :: YDCFU
TYPE(TXFU)        ,INTENT(IN)    :: YDXFU
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD
INTEGER(KIND=JPIM),INTENT(IN)    :: KOD (KFLD)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHALO(YDFPSTRUCT%NASLB1,KFLD) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFPOUT(YDFPGEOMETRY%YFPGEO_DEP%NFPRGPL,KFLD) 
!-----------------------------------------------------------------------------
CHARACTER (LEN = 9) ::  CLCONF

LOGICAL :: LLINC, LLCTLCLIM
LOGICAL :: LLAUX=.FALSE.
INTEGER(KIND=JPIM) :: JFLD, JKGLO, IBL, JROF, IST, IEND, JBLOC, IFPVT0, IRFPOS, ICLI, IFPLAKE, IOFF, ISURFEX
INTEGER(KIND=JPIM) :: IDUMARR(2)
INTEGER(KIND=JPIM) :: IORDER(KFLD)

REAL(KIND=JPRB) :: ZCORE(YDGEOMETRY%YRDIM%NPROMA,KFLD), ZPARITY(KFLD)
REAL(KIND=JPRB) :: ZROW_DEP(YDFPGEOMETRY%YFPGEO_DEP%NFPROMA,KFLD,YDFPGEOMETRY%YFPGEO_DEP%NFPBLOCS)
REAL(KIND=JPRB) :: ZROW(YDFPGEOMETRY%YFPGEO%NFPROMA,KFLD,YDFPGEOMETRY%YFPGEO%NFPBLOCS)
REAL(KIND=JPRB) :: ZFPAUX(0,0), ZCLI(0,0:0)

TYPE (TFPSUW) :: YLFPSUW

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

#include "scan2m_hpos.intfb.h"
#include "fptensor.intfb.h"
#include "fphalo.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"
#include "fposhor.intfb.h"
#include "fptrdtoa.intfb.h"
#include "fptratod.intfb.h"
#include "fposhorlag.intfb.h"
#include "fpcorphy.intfb.h"

!-----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPCLIMI',0,ZHOOK_HANDLE)
ASSOCIATE(LFPOSHOR=>YDFPGEOMETRY%LFPOSHOR, YDFPUSERGEO=>YDFPGEOMETRY%YFPUSERGEO,&
 & YDFPGEO_DEP=>YDFPGEOMETRY%YFPGEO_DEP, YDFPGEO=>YDFPGEOMETRY%YFPGEO, YDFPGIND=>YDFPGEOMETRY%YFPGIND, &
 & YDDIM=>YDGEOMETRY%YRDIM,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NGPTOT=>YDGEM%NGPTOT, &
 & NFPBLOCS_DEP=>YDFPGEO_DEP%NFPBLOCS, NFPROMA_DEP=>YDFPGEO_DEP%NFPROMA, &
 & NFPEND_DEP=>YDFPGEO_DEP%NFPEND, NFPRGPL_DEP=>YDFPGEO_DEP%NFPRGPL, &
 & NFPBLOCS=>YDFPGEO%NFPBLOCS, NFPROMA=>YDFPGEO%NFPROMA, NFPEND=>YDFPGEO%NFPEND)
!-----------------------------------------------------------------------------

!*       4.1 Setup request

WRITE(NULOUT,'('' CPCLIMI CALLED '')')

CALL ALLOCATE_FPRQPHY(YRQGFP,SIZE(YDFPUSERGEO),KFLD,KOD,NULOUT,LALLOFP)

NFPBFIN =KFLD
NFPBFOUT=KFLD

!*       4.2 Get halo and interpolated/output field

ICLI=0
ISURFEX=0
LLCTLCLIM=.FALSE.

ZPARITY(:)=1.0_JPRB
IF (LFPOSHOR) THEN
  ! Tensors aspects :
  DO JFLD=1,KFLD
    IORDER(JFLD)=ABS(GFP_PHYDS(YRQGFP%ICOD(JFLD))%IORDR)
  ENDDO
ENDIF

CALL GSTATS(1434,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JKGLO,IEND,IBL,JROF,JFLD,IOFF,ZCORE)
DO JKGLO=1,NGPTOT,NPROMA

  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

  CALL SCAN2M_HPOS(LLCTLCLIM,JKGLO,IBL,IEND,KFLD,LFPOSHOR,ICLI,ISURFEX, &
     & YDGEOMETRY,YDSURF,YDCFU,YDXFU,YDMODEL,GFUBUF,XFUBUF,ZCORE)

  IF (LFPOSHOR) THEN
    CALL FPTENSOR(1,IEND,NPROMA,KFLD,IORDER,YDGEOMETRY%YRGSGEOM(IBL)%GM,ZCORE,ZPARITY)
  ENDIF
  CALL FPHALO(YDFPSTRUCT,NPROMA,KFLD,JKGLO,IEND,KFLD,ZCORE,PHALO)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1434,1)


IF (YDFPSTRUCT%NSLWIDE > 0) THEN

!*          COMMUNICATION BETWEEN PROCESSORS TO MAKE HALOS

  IF (NPROC > 1) THEN
    LLINC=.FALSE.
    CALL SLCOMM(YDFPSTRUCT,IDUMARR,KFLD,LLINC,0,PHALO)
  ENDIF

!*          POLAR OR E-ZONE EXTENSIONS

  IF (LELAM) THEN
    CALL ESLEXTPOL(YDGEOMETRY,YDFPSTRUCT,KFLD,IDUMARR,1,PHALO)
  ELSE
    CALL SLEXTPOL(YDGEOMETRY%YRDIM,YDFPSTRUCT,KFLD,IDUMARR,1,ZPARITY,PHALO)
  ENDIF

ENDIF



CLCONF='G'

IFPLAKE=0

IF (LFPDISTRIB(YDFPGEOMETRY)) THEN

  CALL FPOSHOR(YDFPGEOMETRY,YLFPSUW,YDFPWSTD,YDFPSTRUCT,YDFPGEO_DEP,PHALO,CLCONF,ICLI,ZROW_DEP)
  CALL FPTRDTOA(YDFPGEO_DEP,YDFPGIND,YDFPGEO,KFLD,ZROW_DEP,ZROW)
  ! Correction over the arrival geometry
  CALL FPOSHORLAG(YDFPGEO,YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRPHY,YDMODEL%YRML_PHY_MF%YRPHY1,ZROW,CLCONF,LFPOSHOR,NFPCLI,IFPLAKE)
  IF (NFPBOYD /=0) THEN
    IRFPOS=0
    IFPVT0=0
    ! Correction over the (larger) departure geometry
    DO JBLOC=1,NFPBLOCS_DEP
      IST =1
      IEND=NFPEND_DEP(JBLOC)
      CALL FPCORPHY(YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRPHY,YDMODEL%YRML_PHY_MF%YRPHY1, &
       & IST,IEND,NFPROMA_DEP,LFPOSHOR,KFLD,IFPLAKE,ICLI,ZROW_DEP(:,:,JBLOC),IFPVT0,ZFPAUX,IRFPOS,ZCLI(:,:),LLAUX)
      !   Though the call to fpcorphy should be theorically correct, 
      !   setting to zero seems to lead to smoother fields in the extension zone
      !   - as it was coded before - but it could have been 1. as well ...
      !   this option is not documented yet. REK
      IF (NFPBOYD==1) THEN
        ZROW_DEP(IST:IEND,:,JBLOC)=0._JPRB
      ELSEIF (NFPBOYD==-1) THEN
        ZROW_DEP(IST:IEND,:,JBLOC)=1._JPRB
      ENDIF
    ENDDO
  ENDIF
  ! Return to departure geometry (=> Combine corrections for Boyd)
  CALL FPTRATOD(YDFPGEO_DEP,YDFPGIND,YDFPGEO,KFLD,ZROW,ZROW_DEP)
  DO JBLOC=1,NFPBLOCS_DEP
    IST =1
    IEND=NFPEND_DEP(JBLOC)
    DO JFLD=1,KFLD
      DO JROF=IST,IEND
        PFPOUT((JBLOC-1)*NFPROMA_DEP+JROF,JFLD)=ZROW_DEP(JROF,JFLD,JBLOC)
      ENDDO
    ENDDO
  ENDDO

ELSE

  CALL FPOSHOR(YDFPGEOMETRY,YLFPSUW,YDFPWSTD,YDFPSTRUCT,YDFPGEO_DEP,PHALO,CLCONF,ICLI,ZROW)
  CALL FPOSHORLAG(YDFPGEO,YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRPHY,YDMODEL%YRML_PHY_MF%YRPHY1,ZROW,CLCONF,LFPOSHOR,NFPCLI,IFPLAKE)
  DO JBLOC=1,NFPBLOCS
    IST =1
    IEND=NFPEND(JBLOC)
    DO JFLD=1,KFLD
      DO JROF=IST,IEND
        PFPOUT((JBLOC-1)*NFPROMA+JROF,JFLD)=ZROW(JROF,JFLD,JBLOC)
      ENDDO
    ENDDO
  ENDDO

ENDIF

  
CALL DEALLOCATE_FPRQPHY(YRQGFP)

! ---------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPCLIMI',1,ZHOOK_HANDLE)
END SUBROUTINE CPCLIMI
