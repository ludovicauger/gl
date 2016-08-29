SUBROUTINE CPCLIMI(YDGEOMETRY,YDSURF,KFLD,KOD,PSD_VF,PGPIN,PFPOUT)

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
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LALLOPR, LELAM
USE YOMMP0   , ONLY : NPRINTLEV, NPROC
USE YOMFPC   , ONLY : NFPDOM
USE YOMFPG   , ONLY : LFPOSBUF ,NFPRGPL_DEP  ,NFPDISTRIB, NFPRGPL
USE PTRFP4   , ONLY : YRQGFP
USE YOMFPSC2 , ONLY : NFPROMA, NFPBLOCS, NFPSTART, NFPEND, NFPBLOCS_DEP, NFPROMA_DEP
USE YOMFPDIM , ONLY : NFPBFIN, NFPAUXB, NFPBFOUT
USE YOMOROG  , ONLY : YROROG
USE EINT_MOD , ONLY : YRFP
USE TYPE_FPRQPHYS, ONLY : ALLOCATE_FPRQPHY, INQUIRE_FPRQPHY

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD
INTEGER(KIND=JPIM),INTENT(IN)    :: KOD (KFLD)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VF(:,:,:)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPIN(YRFP%NASLB1,KFLD) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFPOUT(NFPRGPL_DEP,KFLD) 
!-----------------------------------------------------------------------------
CHARACTER (LEN = 9) ::  CLCONF

LOGICAL :: LLINC=.FALSE.
LOGICAL :: LLCHECK_CLIM=.FALSE.
INTEGER(KIND=JPIM) :: JF, JD, JKGLO, ICEND, IBL, JROF, IOFFBL, IST, IEND
INTEGER(KIND=JPIM) :: IDUMARR(2)
INTEGER(KIND=JPIM) :: IGPCOMP, IFLDS, IC

REAL(KIND=JPRB), ALLOCATABLE :: ZFPBUF1AUX(:,:), ZPARFP1(:), ZBUF(:,:)
REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: ZROW_DEP(:,:,:)
REAL(KIND=JPRB), POINTER              :: ZROW(:,:,:)
REAL(KIND=JPRB)  :: ZAUX(YDGEOMETRY%YRDIM%NPROMA,0), ZPADD
REAL(KIND=JPRB) :: ZDUM2D(1,1), ZDUM3D(1,1,1)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

#include "fposhor.intfb.h"
#include "fptrdtoa.intfb.h"
#include "fptratod.intfb.h"
#include "fposhorlag.intfb.h"
#include "hpos.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"

!-----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPCLIMI',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDSTA=>YDGEOMETRY%YRSTA,  &
 & YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDSTADLR=>YDGEOMETRY%YRSTADLR,  &
 & YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDVSPLIP=>YDGEOMETRY%YRVSPLIP,  &
 & YDVSLETA=>YDGEOMETRY%YRVSLETA, &
  & YDHSLMER=>YDGEOMETRY%YRHSLMER, YDCSGEOM=>YDGEOMETRY%YRCSGEOM, YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,  &
  & YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOT_CAP=>YDGEM%NGPTOT_CAP)

!-----------------------------------------------------------------------------

!*       4.1 Setup request

WRITE(NULOUT,'('' CPCLIMI CALLED '')')


NFPBFIN =KFLD
NFPBFOUT=KFLD
NFPAUXB=0

! Changed NGPTOT into IGPCOMP in order to pass properly
! the scan of NFPCORE values for the LAM models
IF (LELAM.AND.LFPOSBUF) THEN
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ELSE
  IGPCOMP=NGPTOT
ENDIF

CALL ALLOCATE_FPRQPHY(YRQGFP,NFPDOM,1,KFLD)
IF (NPRINTLEV >= 1.OR. LALLOPR) THEN
  CALL INQUIRE_FPRQPHY(YRQGFP,'YRQGFP',NULOUT)
ENDIF
DO JF=1,KFLD
  YRQGFP%ICOD(JF)=KOD(JF)
  YRQGFP%ILEV(JF)=1
  YRQGFP%IDOM(1,JF)=NFPDOM
  YRQGFP%IVEC(JF)=0
ENDDO
DO JF=1,KFLD
  DO JD=1,NFPDOM
    YRQGFP%IDMP(JD,1,JF)=JD
  ENDDO
ENDDO

CLCONF(1:9)='0000G0000'

!*       4.2 Get halo and interpolated/output field

PGPIN(:,:)=0._JPRB
! Halo
ALLOCATE(ZPARFP1(NFPBFIN))
ALLOCATE(ZFPBUF1AUX(NPROMA,NFPBFIN))
DO JKGLO=1,IGPCOMP,NPROMA
  ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  CALL HPOS(YDGEOMETRY,YDSURF,CLCONF(5:5),ICEND,JKGLO,YDGSGEOM(IBL),YROROG(IBL),LLCHECK_CLIM,&
   & ZDUM3D,ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,PSD_VF(:,:,IBL),ZDUM2D,&
   & ZDUM2D,ZDUM2D,ZDUM2D,ZDUM2D,ZPARFP1,ZFPBUF1AUX,ZAUX)
  IF (YRFP%NSLWIDE > 0) THEN
    DO JF=1,NFPBFIN
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
        PGPIN(YRFP%NSLCORE(JROF),JF)=ZFPBUF1AUX(JROF-JKGLO+1,JF)
      ENDDO
    ENDDO
  ELSE
    IOFFBL=(IBL-1)*NPROMA
    DO JF=1,NFPBFIN
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
        PGPIN(IOFFBL+JROF-JKGLO+1,JF)=ZFPBUF1AUX(JROF-JKGLO+1,JF)
      ENDDO
    ENDDO
  ENDIF
ENDDO
DEALLOCATE(ZFPBUF1AUX)
IF (YRFP%NSLWIDE > 0) THEN
  IF (NPROC > 1) THEN
    CALL SLCOMM(YRFP,IDUMARR,NFPBFIN,LLINC,0,PGPIN)
  ENDIF
  IF (LELAM) THEN
    CALL ESLEXTPOL(YDGEOMETRY%YRDIM,YRFP,NFPBFIN,IDUMARR,1,PGPIN)
  ELSE
    CALL SLEXTPOL(YDGEOMETRY%YRDIM,YRFP,NFPBFIN,IDUMARR,1,ZPARFP1,PGPIN)
  ENDIF
ENDIF
DEALLOCATE(ZPARFP1)

ALLOCATE(ZROW_DEP(NFPROMA_DEP,KFLD,NFPBLOCS_DEP))
NULLIFY(ZROW)
CALL FPOSHOR(PGPIN,CLCONF(5:5),ZROW_DEP)

IF (NFPDISTRIB > 0) THEN
  ALLOCATE(ZROW(NFPROMA,KFLD,NFPBLOCS))
  CALL FPTRDTOA(KFLD,ZROW_DEP,ZROW)
  DEALLOCATE(ZROW_DEP)
  CALL FPOSHORLAG(YDSTA,PFP=ZROW,CDCONF=CLCONF(5:5))
  ALLOCATE(ZBUF(NFPRGPL,KFLD))
  DO JD=1,NFPBLOCS
    IST =NFPSTART(JD)
    IEND=NFPEND(JD)
    DO JF=1,KFLD
      DO JROF=IST,IEND
        ZBUF((JD-1)*NFPROMA+JROF,JF)=ZROW(JROF,JF,JD)
      ENDDO
    ENDDO
  ENDDO
  DEALLOCATE(ZROW)
  IC=1
  IFLDS=1
! Remark : instead of padding with zero, the code should
! enable the production of fields on the interpolation grid.
! But for now fposhorlag is bound to work on the target grid, not the
! interpolation grid
  ZPADD=0._JPRB
  DO JF=1,KFLD
    CALL FPTRATOD(IC,IFLDS,ZBUF(:,JF),ZPADD,PFPOUT(:,JF))
  ENDDO
  DEALLOCATE(ZBUF)
ELSE
! nfproma=nfproma_dep
  ZROW => ZROW_DEP(:,:,:)
  CALL FPOSHORLAG(YDSTA,PFP=ZROW,CDCONF=CLCONF(5:5))
  DO JD=1,NFPBLOCS
    IST =NFPSTART(JD)
    IEND=NFPEND(JD)
    DO JF=1,KFLD
      DO JROF=IST,IEND
        PFPOUT((JD-1)*NFPROMA+JROF,JF)=ZROW(JROF,JF,JD)
      ENDDO
    ENDDO
  ENDDO
  DEALLOCATE(ZROW_DEP)
  NULLIFY(ZROW)
ENDIF

! ---------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPCLIMI',1,ZHOOK_HANDLE)
END SUBROUTINE CPCLIMI

