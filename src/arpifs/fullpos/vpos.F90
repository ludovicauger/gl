#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE VPOS(KST,KEND,KSTGLO,KGFL,CDCONF,YDIN,YDGFL, &
 & PRCORI,PGM,PGEMU,PGELAM,POROG,POROGL,POROGM, &
 & PEV,PU,PUL,PDIV,PV,PVL,PVOR,PT,PTL,PTM,PSPD,PSPDL,PSPDM,PSVD,PNHX,&
 & PSP,PSPL,PSPM,PGFL)

!**** *VPOS*  - VERTICAL POST-PROCESSING - FULL POS

! PURPOSE.
! --------
!  Full-POS interface to POS.

! INTERFACE.
! ----------
!   *CALL* *VPOS*

! EXPLICIT ARGUMENTS
! --------------------
! KST,KEND     : First and last adress of computation in NPROMA-sized arrays
! KSTGLO       : Start adress of computation in NGPTOT-sized arrays
! KGFL         : Number of GFL fields in PGFL
! CDCONF       : Configuration of work
! YDIN         : Pointers allowing to retrieve individual fields in PGFL
! YDGFL        : says if GFL is active or not
! PRCORI       : Coriolis parameter
! PGM          : Map factor
! PGEMU        : sine of geographic latitude
! PGELAM       : geographic longitude
! POROG        : Surface geopotential
! POROGL,POROGM: Surface geopotential longitudinal/x and meridional/y derivatives
! PEV          : <eta dot dp/deta> on top of the atmosphere
! PU, PUL      : U-wind, its longitudinal/x derivative
! PDIV         : Divergence
! PV, PVL      : V-wind, its longitudinal/x derivative
! PVOR         : Vorticity
! PT           : Temperature (or virtual temperature if LSPRT)
! PTL,PTM      : Temperature (or virtual temperature if LSPRT) longitudinal/x and meridional/y derivatives
! PSPD         : pressure departure variable
! PSPDL,PSPDM  : pressure departure variable longitudinal/x and meridional/y derivatives
! PSVD         : vertical divergence variable
! PNHX         : term NHX (NH model) 
! PSP,PSPL,PSPM: Surface pressure var., its longitudinal/x and meridional/y derivatives
!                (PSP contains log(presims) if lrwsdlr=T)
! PGFL         : GFL fields

! IMPLICIT ARGUMENTS
! --------------------

! METHOD.
! -------
!   SEE DOCUMENTATION

! EXTERNALS.
! ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      N. Wedi   : 01-11-08 Correct fullpos extrapolation
!      R. El Khatib : 01-04-23 send RHcls instead of Qcls to PHYMFPOS
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-08-12 gfl
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      R. Engelen      15-Mar-2005 Greenhouse Gases
!      A. Untch      15-Mar-2005 Aerosols
!      J. Flemming   11-Apr-2005 Aerosol replaced with GRG
!      G. Hello     : 05-01-26 arome gfl
!      R. El Ouaraini & R. El Khatib : 05-07-28 Full-pos of CUF fields
!      M. Bellus    : 29-Sep-2006 Prognostic convection and MAC scheme (ALARO-0)
!      S. Serrar    : 07-09-2006 include tracers used for diagnostics only (GEMS)
!      M.Hamrud      01-Jul-2006 Revised surface fields
!      S. Serrar    : 22-03-2007 Post-Process ERA40 diagnostic fields
!      S. Serrar    : 17-07-2007 Two GFL fields methane related
!      N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      K. Yessad (Aug 2009): rewrite vertical interpolator in post-processing.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LFPART2  ,LNHDYN
USE YOMDYNA  , ONLY : LRWSDLR
USE YOMDYN   , ONLY : RCORPDH  ,RCORPDF
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMVC  ,NPROMDLR
USE YOMFPDIM , ONLY : NFPGT1   ,NFPAUXB
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMPHY   , ONLY : LMPHYS
USE YOMCST   , ONLY : RV       ,RCPD     ,RCPV     ,RETV     ,&
 & RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,&
 & RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,&
 & RGAMS    ,RALPD    ,RBETD    ,RGAMD    ,RG
USE YOMSTA   , ONLY : RDTDZ1   ,NLEXTRAP
USE YOMGEM   , ONLY : VBH      ,VAH
USE YOMXFUB  , ONLY : XFUBUF
USE YOMXFU   , ONLY : NFDXFU
USE PTRXFU   , ONLY : MXRHCLS   ,MXTCLS  ,MXUCLS   ,MXVCLS, MXQCLS
USE YOMFPG   , ONLY : FPVALH   ,FPVBH    ,NFPLEV
USE YOMVPOS  , ONLY : XFPLEV   ,NXFPLEV
USE YOMOMPDIST , ONLY : GPP
USE SURFACE_FIELDS_MIX , ONLY : SP_RR, YSP_RR,&
 & SD_VF, YSD_VF, SD_VV, YSD_VV, SD_XA, SP_SG, YSP_SG
USE YOMMCUF  , ONLY : RMCUFGP  ,NCUFNR
USE TYPE_GFLFLDS, ONLY: TYPE_IGFLFLDD,TYPE_LGFLFLDD
USE YOMAFN   , ONLY : TFP_T,TFP_Q
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMFPC   , ONLY : LFPCLSTOGMV

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGFL
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
TYPE(TYPE_IGFLFLDD),INTENT(IN)   :: YDIN
TYPE(TYPE_LGFLFLDD),INTENT(IN)   :: YDGFL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KEND) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KEND)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KEND) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KEND)
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KEND) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KEND) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KEND)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEV(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPD(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVD(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,KGFL) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF, JLEV, IBL
INTEGER(KIND=JPIM) :: ICODLOC,JL,ILPT,ILOC

REAL(KIND=JPRB) :: ZDTDZSG    ! dT/g.dZ

REAL(KIND=JPRB) :: ZTSO(NPROMA)           ! Output surface temperature
REAL(KIND=JPRB) :: ZIOROG(NPROMA)         ! Interpolated surface geopotential
REAL(KIND=JPRB) :: ZTSI(NPROMA)           ! Interpolated surface temperature
REAL(KIND=JPRB) :: ZXFU(NPROMA,0:NFDXFU)  ! Instantaneous fields
REAL(KIND=JPRB) :: ZAUX(NPROMA,NFPAUXB)   !
REAL(KIND=JPRB) :: ZOROG(NPROMA),ZOROGL(NPROMA),ZOROGM(NPROMA)
REAL(KIND=JPRB) :: ZGEMU(NPROMA),ZGELAM(NPROMA)
REAL(KIND=JPRB) :: ZRCORI(NPROMA),ZGM(NPROMA),ZGRHL(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZEW

REAL(KIND=JPRB),ALLOCATABLE :: ZIPH(:,:), ZIPF(:,:), ZTSEA(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ctstar.intfb.h"
#include "gppre.intfb.h"
#include "phymfpos.intfb.h"
#include "pos.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "fcttrm.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VPOS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS
!              ------------

IBL=(KSTGLO-1)/NPROMA+1

ZDTDZSG=RDTDZ1/RG

DO JROF=KST,KEND
  ZOROG (JROF)=POROG (JROF)
  ZRCORI(JROF)=PRCORI(JROF)
  ZGM   (JROF)=PGM   (JROF)
  ZGEMU (JROF)=PGEMU (JROF)
  ZGELAM (JROF)=PGELAM (JROF)
  ZOROGL(JROF)=POROGL(JROF)
  ZOROGM(JROF)=POROGM(JROF)
  IF (LFPART2) THEN
    ZIOROG(JROF)=SD_VF(JROF,YSD_VF%YFP1%MP,IBL)
  ELSE
    ZIOROG(JROF)=ZOROG(JROF)
  ENDIF
ENDDO

IF (LMPHYS) THEN
  DO JROF=KST,KEND
    IF (LFPART2) THEN
      ZTSI(JROF)=SP_RR(JROF,YSP_RR%YFP1%MP0,IBL)
    ELSE
      ZTSI(JROF)=SP_RR(JROF,YSP_RR%YT%MP0,IBL)
    ENDIF
    ZTSO(JROF)=SP_RR(JROF,YSP_RR%YT%MP0,IBL)
  ENDDO
ELSE
  ! ECMWF: only one T profile
  !  ZTSI extrapolated from T(NLEXTRAP)
  !  ZTSO not used
  ! Compute surface temperatures :
  ALLOCATE(ZIPH(NPROMA,0:NFLEVG))
  ALLOCATE(ZIPF(NPROMA,NFLEVG))
  ALLOCATE(ZTSEA(NPROMA))
  DO JROF=KST,KEND
    ZIPH(JROF,NFLEVG)=EXP(PSP(JROF))
  ENDDO
  CALL GPPRE(NPROMA,KST,KEND,NFLEVG,VAH,VBH,ZIPH,ZIPF)
  IF (LNHDYN.AND.LRWSDLR) THEN
    ! ZIPH and ZIPF contain "presim", but CTSTAR requires something
    ! looking like "prehyd": simplified conversion done using a reference
    ! profile of "presim/prehyd".
    DO JROF=KST,KEND
      ZIPH(JROF,NFLEVG)=(1.0_JPRB/EXP(RCORPDH(NFLEVG)))*ZIPH(JROF,NFLEVG)
      ZIPF(JROF,NLEXTRAP)=(1.0_JPRB/EXP(RCORPDF(NLEXTRAP)))*ZIPF(JROF,NLEXTRAP)
    ENDDO
  ENDIF
  CALL CTSTAR(NPROMA,KST,KEND,PT(1,NLEXTRAP),ZIPH(1,NFLEVG), &
   & ZIPF(1,NLEXTRAP),ZIOROG,ZTSI,ZTSEA)  
  DO JROF=KST,KEND
    ZTSO(JROF)=ZTSEA(JROF)+ZDTDZSG*ZOROG(JROF)
  ENDDO
  DEALLOCATE(ZIPH)
  DEALLOCATE(ZIPF)
  DEALLOCATE(ZTSEA)
ENDIF

IF (NFDXFU > 0) THEN
  CALL SC2RDG(XFUBUF,KSTGLO,KST,KEND,ZXFU(1:NPROMA,1:NFDXFU))
ENDIF

!*       2.    PERFORM VERTICAL POST-PROCESSING
!              --------------------------------

CALL POS(NPROMA,NPROMVC,NPROMDLR,KST,KEND,&
 & NXFPLEV,KGFL,NFPGT1,NFPAUXB,NFPLEV,CDCONF,&
 & YDIN,YDGFL,FPVALH,FPVBH,ZRCORI,ZGM,ZOROG,ZOROGL,ZOROGM,ZIOROG,&
 & XFPLEV,ZTSI,ZTSO,PEV, &
 & PU,PUL,PDIV,PV,PVL,PVOR,PT,PTL,PTM,PSPD,PSPDL,PSPDM,PSVD,PNHX,&
 & PSP,PSPL,PSPM,PGFL,&
 & SD_XA(1,1,1,IBL),RMCUFGP(KSTGLO:KSTGLO+NPROMA-1,1:NCUFNR),&
 & GPP(1,1,IBL),ZAUX)

!*       3.    PERFORM PHYSICO-DYNAMIC POST-PROCESSING OVER THE MODEL SURFACE
!              --------------------------------------------------------------

ZGRHL(:,:)=0._JPRB
IF(YDGFL%LLG) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      IF (YDGFL%LLH) THEN
        ZGRHL(JROF,JLEV)=PGFL(JROF,JLEV,YDIN%IG)+PGFL(JROF,JLEV,YDIN%IH)
      ELSE
        ZGRHL(JROF,JLEV)=PGFL(JROF,JLEV,YDIN%IG)
      ENDIF
    ENDDO
  ENDDO
ENDIF

CALL PHYMFPOS(NPROMA,NPROMDLR,KST,KEND,NFPAUXB,NFPGT1,KGFL,YDIN,YDGFL,&
 & ZOROG,ZGM,ZGEMU,ZGELAM,PU,PV,PT,PSPD,ZGRHL,PGFL,PSP,&
 & SP_RR(1,YSP_RR%YT%MP0,IBL),&
 & SP_SG(1,YSP_SG%YF%MP0,IBL),SP_RR(1,YSP_RR%YW%MP0,IBL),&
 & SP_RR(1,YSP_RR%YRR(4)%MP0,IBL),SD_VV(1,YSD_VV%YHV%MP,IBL),&
 & SD_VF(1,YSD_VF%YZ0F%MP,IBL), SD_VF(1,YSD_VF%YLSM%MP,IBL),&
 & SD_VV(1,YSD_VV%YZ0H%MP,IBL),SD_VF(1,YSD_VF%YVEG%MP,IBL),&
 & SD_VV(1,YSD_VV%YIVEG%MP,IBL),SD_VV(1,YSD_VV%YARG%MP,IBL),&
 & SD_VV(1,YSD_VV%YD2%MP,IBL),SD_VV(1,YSD_VV%YSAB%MP,IBL),&
 & ZXFU(1,MXTCLS),ZXFU(1,MXRHCLS),ZXFU(1,MXQCLS),&
 & ZXFU(1,MXUCLS),ZXFU(1,MXVCLS),ZAUX,GPP(1,1,IBL))  

! Copy CLS fields T and Q into last model level, used for varpack when
! the last model level correspond approximatively to 2m height.
IF (LFPCLSTOGMV) THEN
   IF (LFPART2) THEN

      ICODLOC=TFP_T%ICOD
      ILOC=QFPTYPE%IGT1(ICODLOC,1)+NXFPLEV-1
      GPP(KST:KEND,ILOC,IBL)=ZXFU(KST:KEND,MXTCLS)
      
      ICODLOC=TFP_Q%ICOD
      ILOC=QFPTYPE%IGT1(ICODLOC,1)+NXFPLEV-1
      DO JL=KST,KEND
         ZEW=FOEW(ZXFU(JL,MXTCLS),0._JPRB)
         GPP(JL,ILOC,IBL)=(ZXFU(JL,MXRHCLS)*ZEW)/(exp(PSP(JL))*(RETV+1.0_JPRB)-RETV*ZEW*ZXFU(JL,MXRHCLS))
     END DO

   END IF
END IF

!*       4.    WRITE OUT GRIDPOINT FIELDS INTO BUFFERS/WORKFILES
!              -------------------------------------------------

IF (NFPAUXB > 0) THEN
  CALL SC2WRG(GAUXBUF,KSTGLO,KST,KEND,ZAUX)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VPOS',1,ZHOOK_HANDLE)
END SUBROUTINE VPOS
