SUBROUTINE CPCLIMI(YDGEOMETRY,YDSURF,YDMODEL,YDCFU,YDXFU,KFLD,KOD,PSD_VF,PGPIN,PFPOUT)

!**** *CPCLIMI*  - STORES INPUT CLIMATOLOGY IN AN INTERPOLATION BUFFER.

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
!        PSD_VF       : climatological/geographical diagnostic fields

!     OUTPUT:
!     -------
!        PGPIN        : interpolation buffer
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
USE YOMFPC             , ONLY : NFPCLI, NFPBOYD, LALLOFP
USE YOMFPG             , ONLY : NFPRGPL_DEP, NFPDISTRIB, NFPSIZEG
USE PTRFP4             , ONLY : YRQGFP
USE YOMFPSC2           , ONLY : NFPBLOCS_DEP, NFPROMA_DEP, NFPSTART_DEP, NFPEND_DEP, &
 &                              NFPBLOCS,     NFPROMA,     NFPSTART,     NFPEND
USE YOMFPDIM           , ONLY : NFPBFIN, NFPAUXB, NFPBFOUT
USE EINT_MOD           , ONLY : YRFP
USE TYPE_FPRQPHYS      , ONLY : ALLOCATE_FPRQPHY, INQUIRE_FPRQPHY
USE YOMXFUB            , ONLY : XFUBUF

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TSURF)       ,INTENT(IN)    :: YDSURF
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
TYPE(TCFU)        ,INTENT(INOUT) :: YDCFU
TYPE(TXFU)        ,INTENT(INOUT) :: YDXFU
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD
INTEGER(KIND=JPIM),INTENT(IN)    :: KOD (KFLD)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VF(:,:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPIN(YRFP%NASLB1,KFLD) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFPOUT(NFPRGPL_DEP,KFLD) 
!-----------------------------------------------------------------------------
CHARACTER (LEN = 9) ::  CLCONF

LOGICAL :: LLINC=.FALSE.
LOGICAL :: LLAUX=.FALSE.
INTEGER(KIND=JPIM) :: JF, JD, JKGLO, ICEND, IBL, JROF, IOFFBL, IST, IEND, JBLOC, IFPVT0, IRFPOS, ICLI, IFPLAKE
INTEGER(KIND=JPIM) :: IDUMARR(2), IFPDOM

REAL(KIND=JPRB) :: ZFPBUF1AUX(YDGEOMETRY%YRDIM%NPROMA,KFLD), ZPARFP1(KFLD)
REAL(KIND=JPRB) :: ZROW_DEP(NFPROMA_DEP,KFLD,NFPBLOCS_DEP)
REAL(KIND=JPRB) :: ZROW(NFPROMA,KFLD,NFPBLOCS)
REAL(KIND=JPRB) :: ZXFU(YDGEOMETRY%YRDIM%NPROMA,YDXFU%NFDXFU)
REAL(KIND=JPRB) :: ZDUM2D(1,1), ZDUM3D(1,1,1), ZFPAUX(0,0), ZCLI(0,0:0)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

#include "hpos.intfb.h"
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
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP)
!-----------------------------------------------------------------------------

!*       4.1 Setup request

WRITE(NULOUT,'('' CPCLIMI CALLED '')')


NFPBFIN =KFLD
NFPBFOUT=KFLD
NFPAUXB=0
IFPVT0=0
IRFPOS=0

IFPDOM=SIZE(NFPSIZEG)

CALL ALLOCATE_FPRQPHY(YRQGFP,IFPDOM,1,KFLD)
IF (LALLOFP) THEN
  CALL INQUIRE_FPRQPHY(YRQGFP,'YRQGFP',NULOUT)
ENDIF
DO JF=1,KFLD
  YRQGFP%ICOD(JF)=KOD(JF)
  YRQGFP%ILEV(JF)=1
  YRQGFP%IDOM(1,JF)=IFPDOM
  YRQGFP%IVEC(JF)=0
ENDDO
DO JF=1,KFLD
  DO JD=1,IFPDOM
    YRQGFP%IDMP(JD,1,JF)=JD
  ENDDO
ENDDO


!*       4.2 Get halo and interpolated/output field

PGPIN(:,:)=0._JPRB
! Halo

! yet another dirty trick
ICLI=NFPCLI
IFPLAKE=0
NFPCLI=0

DO JKGLO=1,NGPTOT,NPROMA
  ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  IF (YDXFU%NFDXFU > 0) THEN
    ZXFU(:,:)=XFUBUF(:,:,IBL)
  ELSE
    ZXFU(:,:)=HUGE(1._JPRB)
  ENDIF
  CALL HPOS(YDGEOMETRY,YDSURF,YDCFU,YDXFU,YDMODEL,ICEND,JKGLO,&
   & ZDUM3D,ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,PSD_VF(:,:,IBL),ZDUM2D,&
   & ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,ZDUM3D,ZDUM2D,ZXFU,ZPARFP1,ZFPBUF1AUX)
  IF (YRFP%NSLWIDE > 0) THEN
    DO JF=1,NFPBFIN
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
        PGPIN(YRFP%NSLCORE(JROF),JF)=ZFPBUF1AUX(JROF-JKGLO+1,JF)
      ENDDO
    ENDDO
  ELSE
    IOFFBL=(IBL-1)*NPROMA
    DO JF=1,NFPBFIN
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,NGPTOT)
        PGPIN(IOFFBL+JROF-JKGLO+1,JF)=ZFPBUF1AUX(JROF-JKGLO+1,JF)
      ENDDO
    ENDDO
  ENDIF
ENDDO
IF (YRFP%NSLWIDE > 0) THEN
  IF (NPROC > 1) THEN
    CALL SLCOMM(YRFP,IDUMARR,NFPBFIN,LLINC,0,PGPIN)
  ENDIF
  IF (LELAM) THEN
    CALL ESLEXTPOL(YDGEOMETRY,YRFP,NFPBFIN,IDUMARR,1,PGPIN)
  ELSE
    CALL SLEXTPOL(YDGEOMETRY%YRDIM,YRFP,NFPBFIN,IDUMARR,1,ZPARFP1,PGPIN)
  ENDIF
ENDIF

CLCONF='G'

CALL FPOSHOR(PGPIN,CLCONF,ZROW_DEP)

IF (NFPDISTRIB > 0) THEN
  CALL FPTRDTOA(KFLD,ZROW_DEP,ZROW)
ENDIF

IF (NFPBOYD /=0) THEN
  ! Correction over the (larger) departure geometry
  DO JBLOC=1,NFPBLOCS_DEP
    IST =NFPSTART_DEP(JBLOC)
    IEND=NFPEND_DEP(JBLOC)
    CALL FPCORPHY(YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRPHY,YDMODEL%YRML_PHY_MF%YRPHY1,JBLOC,IST,IEND,NFPROMA_DEP,KFLD, &
 & IFPLAKE,ZROW_DEP(:,:,JBLOC),IFPVT0,ZFPAUX,IRFPOS,ZCLI(:,:),LLAUX)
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

! End trick
NFPCLI=ICLI

IF (NFPDISTRIB > 0) THEN
  ! Correction over the arrival geometry
  CALL FPOSHORLAG(YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRPHY,YDMODEL%YRML_PHY_MF%YRPHY1,PFP=ZROW,CDCONF=CLCONF)
  ! Return to departure geometry (=> Combine corrections for Boyd)
  CALL FPTRATOD(KFLD,ZROW,ZROW_DEP)
  DO JBLOC=1,NFPBLOCS_DEP
    IST =NFPSTART_DEP(JBLOC)
    IEND=NFPEND_DEP(JBLOC)
    DO JF=1,KFLD
      DO JROF=IST,IEND
        PFPOUT((JBLOC-1)*NFPROMA_DEP+JROF,JF)=ZROW_DEP(JROF,JF,JBLOC)
      ENDDO
    ENDDO
  ENDDO
ELSE
! nfproma=nfproma_dep
  CALL FPOSHORLAG(YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRPHY,YDMODEL%YRML_PHY_MF%YRPHY1,PFP=ZROW_DEP,CDCONF=CLCONF)
  DO JBLOC=1,NFPBLOCS
    IST =NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)
    DO JF=1,KFLD
      DO JROF=IST,IEND
        PFPOUT((JBLOC-1)*NFPROMA+JROF,JF)=ZROW_DEP(JROF,JF,JBLOC)
      ENDDO
    ENDDO
  ENDDO
ENDIF

! ---------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPCLIMI',1,ZHOOK_HANDLE)
END SUBROUTINE CPCLIMI
