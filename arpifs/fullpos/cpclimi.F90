#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPCLIMI(KFLD,KOD, &
 & PSP_SB, PSP_SG, PSP_RR, PSP_CI, PSD_WS, PSD_VD, PSD_VX,&
 & PSD_VF, PSD_VV, PSD_VP, PSD_VA, PSD_VC, PSD_X2, &
 & PGPIN,PFPOUT)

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
!        PSP_SB       : soil prognostic quantities for the different reservoirs
!        PSP_SG       : surface snow prognostic quantities
!        PSP_RR       : surface prognostic quantities 
!        PSP_X2       : extra 2-d prognostic fields
!        PSP_CI       : 2-d prognostic fields for CANARI
!        PSD_WS       : surface prognostic quantities over sea 
!        PSD_VD       : (ECMWF) diagnostic fields
!        PSD_VX       : auxilary climatological diagnostic fields
!        PSD_VV       : vegetation diagnostic fields
!        PSD_VP       : deep soil diagnostic fields
!        PSD_VA       : aerosol diagnostic fields
!        PSD_VC       : climatological ozone profiles diagnostic fields
!        PSD_X2       : extra 2-d diagnostic fields

!     INPUT/OUTPUT:
!     -------------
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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LALLOPR  ,NPRINTLEV, NPROC   ,LELAM
USE YOMFPC   , ONLY : NFPDOM
USE YOMPFPB  , ONLY : NLENGFPB ,GFPBUF   ,NSTAGFPB
USE YOMFPG   , ONLY : LFPOSBUF ,NFPRGPL
USE PTRFP4   , ONLY : YRQGFP
USE TYPE_FPRQPHYS, ONLY : ALLOCATE_FPRQPHY,INQUIRE_FPRQPHY
USE YOMFPSC2 , ONLY : NFPROMA  ,NFPBLOCS ,NFPSTART ,NFPEND
USE YOMFPDIM , ONLY : NFPBFIN  ,NFPBFOUT
USE YOMDIM   , ONLY : NPROMA   ,NGPBLKS
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOT_CAP
USE YOMGC    , ONLY : YRGSGEOM ,YROROG
USE EINT_MOD , ONLY : YRFP
USE SURFACE_FIELDS_MIX, ONLY : & 
 & YSP_SBD, YSP_SGD, YSP_RRD, YSP_CID, YSD_WSD, YSD_VDD, YSD_VXD,&
 & YSD_VFD, YSD_VVD, YSD_VPD, YSD_VAD, YSD_VCD, YSD_X2D

!-----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLD
INTEGER(KIND=JPIM),INTENT(IN)    :: KOD (KFLD)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_SB(NPROMA,YSP_SBD%NLEVS,YSP_SBD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_SG(NPROMA,YSP_SGD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_RR(NPROMA,YSP_RRD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP_CI(NPROMA,YSP_CID%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_WS(NPROMA,YSD_WSD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VD(NPROMA,YSD_VDD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VX(NPROMA,YSD_VXD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSD_VF(NPROMA,YSD_VFD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VV(NPROMA,YSD_VVD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VP(NPROMA,YSD_VPD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VA(NPROMA,YSD_VAD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_VC(NPROMA,YSD_VCD%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSD_X2(NPROMA,YSD_X2D%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPIN(YRFP%NASLB1,KFLD) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFPOUT(NFPRGPL,KFLD) 

!-----------------------------------------------------------------------------

CHARACTER (LEN = 9) ::  CLCONF

LOGICAL :: LLINC=.FALSE.
INTEGER(KIND=JPIM) :: JF, JD, JKGLO, ICEND, IBL, JROF, IOFFBL, IST, IEND
INTEGER(KIND=JPIM) :: IDUMARR(2)
INTEGER(KIND=JPIM) :: IGPCOMP

REAL(KIND=JPRB), ALLOCATABLE :: ZFPBUF1AUX(:,:), ZPARFP1(:)
REAL(KIND=JPRB) :: ZGFP(NFPROMA,KFLD)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

#include "fposhor.intfb.h"
#include "hpos.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "eslextpol.intfb.h"
#include "sufpsc2b.intfb.h"

!-----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPCLIMI',0,ZHOOK_HANDLE)

!-----------------------------------------------------------------------------

!*       4.1 Setup request

WRITE(NULOUT,'('' CPCLIMI CALLED '')')


NFPBFIN =KFLD
NFPBFOUT=KFLD

! Changed NGPTOT into IGPCOMP in order to pass properly
! the scan of NFPCORE values for the LAM models
IF (LELAM.AND.LFPOSBUF) THEN
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ELSE
  IGPCOMP=NGPTOT
ENDIF

CALL ALLOCATE_FPRQPHY(YRQGFP,NFPDOM,1,NFPBFOUT)
IF (NPRINTLEV >= 1.OR. LALLOPR) THEN
  CALL INQUIRE_FPRQPHY(YRQGFP,'YRQGFP',NULOUT)
ENDIF
DO JF=1,NFPBFOUT
  YRQGFP%ICOD(JF)=KOD(JF)
  YRQGFP%ILEV(JF)=1
  YRQGFP%IDOM(1,JF)=NFPDOM
  YRQGFP%IVEC(JF)=0
ENDDO
DO JF=1,NFPBFOUT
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
  CALL HPOS(CLCONF(5:5),ICEND,JKGLO,YRGSGEOM(IBL),YROROG(IBL),&
   & PSP_SB(1,1,1,IBL),PSP_SG(1,1,IBL),PSP_RR(1,1,IBL),PSP_CI(1,1,IBL),&
   & PSD_WS(1,1,IBL),PSD_VD(1,1,IBL),PSD_VX(1,1,IBL),PSD_VF(1,1,IBL),PSD_VV(1,1,IBL),&
   & PSD_VP(1,1,IBL),PSD_VA(1,1,IBL),PSD_VC(1,1,IBL),PSD_X2(1,1,IBL), &
   & ZPARFP1,ZFPBUF1AUX)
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
    CALL ESLEXTPOL(YRFP,NFPBFIN,IDUMARR,1,PGPIN)
  ELSE
    CALL SLEXTPOL(YRFP,NFPBFIN,IDUMARR,1,ZPARFP1,PGPIN)
  ENDIF
ENDIF
DEALLOCATE(ZPARFP1)

! Interpolated or output field
ALLOCATE(NSTAGFPB(NFPBLOCS))
CALL SUFPSC2B(NFPBFOUT,NSTAGFPB,NLENGFPB,NFPROMA,NFPBLOCS)
ALLOCATE(GFPBUF(NLENGFPB))
IF (LALLOPR) THEN
  WRITE(NULOUT,9990) 'NSTAGFPB ',SIZE(NSTAGFPB),SHAPE(NSTAGFPB)
  WRITE(NULOUT,9990) 'GFPBUF   ',SIZE(GFPBUF),SHAPE(GFPBUF)
ENDIF
CALL FPOSHOR(PGPIN,CLCONF(5:5))
DO JD=1,NFPBLOCS
  IST =NFPSTART(JD)
  IEND=NFPEND(JD)
  CALL SC2RDGFP(NFPROMA,NFPBFOUT,GFPBUF,NSTAGFPB(JD),IST,IEND,ZGFP)
  DO JF=1,NFPBFOUT
    DO JROF=IST,IEND
      PFPOUT((JD-1)*NFPROMA+JROF,JF)=ZGFP(JROF,JF)
    ENDDO
  ENDDO
ENDDO
DEALLOCATE(NSTAGFPB)
DEALLOCATE(GFPBUF)

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPCLIMI',1,ZHOOK_HANDLE)
END SUBROUTINE CPCLIMI

