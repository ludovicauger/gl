SUBROUTINE STEPO_FPOS(CDV,CDH,CDL,CDW)

!**** *STEPO_FPOS*  - Controls Fullpos job at lowest level

!     Purpose.
!     --------
!        CONTROLS THE POST-PROCESSING.

!**   Interface.
!     ----------
!        *CALL* *STEPO_FPOS(CDV,CDH,CDL,CDW)

!        Explicit arguments :
!        --------------------
!         CDV : configuration of vertical post-processing (in)
!         CDH : configuration of horizontal post-processing (in)
!         CDL : configuration of lagged vertical post-processing (in)
!         CDW : configuration of I/Os for post-processing (in)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.    see includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Ryad El Khatib  *Meteo-France*
!      Original : 16-Jul-2012 from STEPO

! Modifications
! -------------
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping, memory savings
!      R. El Khatib 17-Jul-2013 FABEC post-processing
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM     ,ONLY : NPROMA   ,NGPBLKS
USE YOMOMPDIST ,ONLY : GPP
USE YOMFPC   , ONLY : NFPDOM   ,LTRACEFP  ,LALLOFP  ,CFPFMT
USE YOMFPG   , ONLY : LFPEZO   ,NFPDISTRIB
USE YOMFPDIM , ONLY : NFPAUXB  ,NFPDYNB  ,NFPGT0B  ,NFPGT1   ,NFPUVMN  &
 & ,NFPSCA  ,NFPSPB  ,NFPVEC   ,NFPISCA  ,NFPIVEC  ,NFPSPD   ,NAFPOS   &
 & ,NFPVECG ,NFPSCAG ,NFPIVECG ,NFPISCAG ,NFPBFIN  ,NFPBFOUT
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPBLOCS_DEP,NFPROMA_DEP
USE YOMDFPB  , ONLY : HFPBUF   ,HFPBUF_DEP
USE YOMFPSP  , ONLY : SPBFP    ,UMEAN    ,VMEAN
USE YOMFPTRANS , ONLY : NMDLRESOL,NFPRESOL ,NFPSPEC2 ,NMDLSPEC2
USE EINT_MOD , ONLY : YRFP
USE YOMCT0   , ONLY : NFPOS    ,LFPART2  ,LELAM

!      -----------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDV
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDH
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDL
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDW

CHARACTER(LEN=1) :: CLBIP   ! config for biperiodicization
! CLCONF(character*9) :
! configuration of post-processing computation built from dimensionning and arguments
! 1  : vertical post-processing
! 2  : model direct Legendre / North/South Fourier transforms
! 3  : spectral filters in model space
! 4  : model inverse Legendre / North/South Fourier transforms
! 5  : horizontal post processing
! 6  : lagged vertical post-processing 
! 7  : output direct Legendre / North/South Fourier transforms
! 8  : spectral filters in output spectral space
! 9  : output inverse Legendre / East/West Fourier transforms
CHARACTER(LEN=9) :: CLCONF
CHARACTER(LEN=35) :: CLFMT1='(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)'
CHARACTER(LEN=33) :: CLFMT0='(1X,''ARRAY '',A10,'' DEALLOCATED '')'

LOGICAL :: LLSPOSGF, LLSPOSLP
INTEGER(KIND=JPIM) :: ISPEC2, IRESOL, IFIT

REAL(KIND=JPRB), ALLOCATABLE :: ZSPSCA(:,:), ZSPVOR(:,:), ZSPDIV(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZMEANU(:), ZMEANV(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZFPBUF1(:,:)

REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: ZABUF_DEP(:,:,:)
REAL(KIND=JPRB), POINTER              :: ZABUF(:,:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "abor1.intfb.h"

#include "transdir_fp.intfb.h"
#include "transinv_fp.intfb.h"
#include "fpezo2h.intfb.h"
#include "scan2m_vpos.intfb.h"
#include "scan2m_mpos.intfb.h"
#include "scan2m_hpos.intfb.h"
#include "fposhor.intfb.h"
#include "fptrdtoa.intfb.h"
#include "fposhorlag.intfb.h"
#include "endvpos.intfb.h"
#include "sposgf.intfb.h"
#include "spos.intfb.h"
#include "fptsa_dir.intfb.h"
#include "fptsa_inv.intfb.h"
#include "cpvpospr.intfb.h"
#include "sufpfit.intfb.h"
#include "suvfpos.intfb.h"
#include "suvfposl.intfb.h"
#include "iofpos.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPO_FPOS',0,ZHOOK_HANDLE)

!      -----------------------------------------------------------

!*       0.    VARIOUS INITIALIZATION
!              ----------------------

CLCONF(1:9)='000000000'
IF (LTRACEFP) CALL PRINT_DIMS(CDV,CDH,CDW)

!     ------------------------------------------------------------------
!*       1.   VERTICAL INTERPOLATION
!             ----------------------

CLCONF(1:1)=CDV
CALL CPVPOSPR(CDV)
CALL SUFPFIT(CDV,IFIT)

ALLOCATE(GPP(NPROMA,NFPGT1,NGPBLKS))
IF (LALLOFP) THEN
  WRITE(NULOUT,CLFMT1) 'GPP       ',SIZE(GPP),SHAPE(GPP)
ENDIF

IF (NFPGT1 > 0 .OR. CDH == '0') THEN

  ALLOCATE(HFPBUF(NPROMA,NFPAUXB,NGPBLKS))
  IF (LALLOFP) THEN
    WRITE(NULOUT,CLFMT1) 'HFPBUF    ',SIZE(HFPBUF),SHAPE(HFPBUF)
  ENDIF

  CALL SCAN2M_VPOS(CDV)

! Validation process for fullpos-2: biperiodicization takes place after the vertical interpolations
  IF (NFPOS==928 .AND. LFPART2 .AND. LELAM) THEN
    CLBIP='A'
    CALL FPEZO2H(CLBIP)
  ENDIF

ENDIF

IF (CDH == '0' .AND. NFPGT1 == 0) THEN
  DEALLOCATE(GPP)
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'GPP '
ENDIF

!     ------------------------------------------------------------------

!*       2.    MODEL DIRECT TRANSFORMS.
!              -----------------------

IF (NFPGT1 > 0 .AND. (IFIT==1)) THEN

  CLCONF(2:2)='P'
  IRESOL=NMDLRESOL
  ISPEC2=NMDLSPEC2
  ALLOCATE(ZSPSCA(NFPSCA,ISPEC2),ZSPVOR(NFPVEC,ISPEC2),ZSPDIV(NFPVEC,ISPEC2))
  ALLOCATE(ZMEANU(NFPVEC),ZMEANV(NFPVEC))

  CALL TRANSDIR_FP(IRESOL,GPP,ZSPSCA,ZSPVOR,ZSPDIV,ZMEANU,ZMEANV)

  DEALLOCATE(GPP)
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'GPP '

  ALLOCATE(SPBFP(NFPSPB,ISPEC2),UMEAN(NFPUVMN),VMEAN(NFPUVMN))
  IF (LALLOFP) THEN
    WRITE(NULOUT,CLFMT1) 'SPBFP    ',SIZE(SPBFP),SHAPE(SPBFP)
    WRITE(NULOUT,CLFMT1) 'UMEAN    ',SIZE(UMEAN),SHAPE(UMEAN)
    WRITE(NULOUT,CLFMT1) 'VMEAN    ',SIZE(VMEAN),SHAPE(VMEAN)
  ENDIF

  CALL GSTATS(1992,0)
  CALL FPTSA_DIR(KRESOL=IRESOL,PSCA=ZSPSCA(:,:),PVOR=ZSPVOR(:,:),PDIV=ZSPDIV(:,:), &
   & PUMEAN=ZMEANU(:),PVMEAN=ZMEANV(:),PSPBFP=SPBFP(:,:),PUMEANFP=UMEAN(:),PVMEANFP=VMEAN(:))
  CALL GSTATS(1992,1)

  DEALLOCATE(ZSPSCA,ZSPVOR,ZSPDIV,ZMEANU,ZMEANV)

ENDIF

!     ------------------------------------------------------------------

!*       3.    SPECTRAL FILTERS IN MODEL SPACE
!              -------------------------------

IF (NFPGT1 > 0 .AND. (IFIT==1)) THEN
! Gaussian filter
  CALL SPOSGF(IRESOL,SPBFP,LLSPOSGF)
! Low-pass filter
  CALL SPOS(IRESOL,SPBFP,LLSPOSLP)
  IF (LLSPOSGF.AND.LLSPOSLP) THEN
    CLCONF(3:3)='P'
  ELSEIF(LLSPOSGF) THEN
    CLCONF(3:3)='G'
  ELSEIF(LLSPOSLP) THEN
    CLCONF(3:3)='T'
  ELSE
    CLCONF(3:3)='0'
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    MODEL INVERSE TRANSFORMS.
!              ------------------------

IF (CDH /= '0' .AND. NFPGT0B > 0 .AND. (IFIT==1)) THEN

  CLCONF(4:4)='P'
  ALLOCATE(ZSPSCA(NFPISCA,ISPEC2),ZSPVOR(NFPIVEC,ISPEC2),ZSPDIV(NFPIVEC,ISPEC2))
  ALLOCATE(ZMEANU(NFPIVEC),ZMEANV(NFPIVEC))

  CALL FPTSA_INV(KRESOL=IRESOL,PSPBFP=SPBFP(:,:),PUMEANFP=UMEAN(:), &
   & PVMEANFP=VMEAN(:),PSCA=ZSPSCA(:,:),PVOR=ZSPVOR(:,:),PDIV=ZSPDIV(:,:), &
   & PUMEAN=ZMEANU(:),PVMEAN=ZMEANV(:))

  DEALLOCATE(SPBFP,UMEAN,VMEAN)
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'SPBFP    '
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'UMEAN    '
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'VMEAN    '

  ALLOCATE (GPP(NPROMA,NFPGT0B,NGPBLKS))
  IF (LALLOFP) THEN
    WRITE(NULOUT,CLFMT1) 'GPP       ',SIZE(GPP),SHAPE(GPP)
  ENDIF

  CALL TRANSINV_FP(IRESOL,ZSPSCA,ZSPVOR,ZSPDIV,ZMEANU,ZMEANV,GPP)

  DEALLOCATE(ZSPSCA,ZSPVOR,ZSPDIV,ZMEANU,ZMEANV)

ENDIF

!     ------------------------------------------------------------------

!*       5.    HORIZONTAL INTERPOLATIONS
!              -------------------------

IF ((CDH == 'A').OR.(CDH == 'I')) THEN

! Make interpolation halos

  CALL GSTATS(8,0)

  CLCONF(5:5)=CDH

  NFPBFIN =NFPGT0B+NFPAUXB
  NFPBFOUT=NFPDYNB

  ALLOCATE(ZFPBUF1(YRFP%NASLB1,NFPBFIN))
  IF (NFPGT1 > 0) THEN
    CALL SCAN2M_HPOS(CDH,ZFPBUF1)
    DEALLOCATE(HFPBUF)
    IF (LALLOFP) THEN
      WRITE(NULOUT,CLFMT0) 'HFPBUF   '
    ENDIF
  ELSE
    CALL SCAN2M_MPOS(CDV,CDH,ZFPBUF1)
  ENDIF
  DEALLOCATE(GPP)
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'GPP '

! Interpolate

  IF (CDH == 'I') THEN

    ALLOCATE(ZABUF_DEP(NFPROMA_DEP,NFPBFOUT,NFPBLOCS_DEP))
    IF (LALLOFP) THEN
      WRITE(NULOUT,CLFMT1) 'ZABUF_DEP ',SIZE(ZABUF_DEP),SHAPE(ZABUF_DEP)
    ENDIF
    NULLIFY(ZABUF)
    CALL FPOSHOR(ZFPBUF1,CDH,ZABUF_DEP)
    DEALLOCATE(ZFPBUF1)

    IF (NFPDISTRIB > 0) THEN
      ALLOCATE(ZABUF(NFPROMA,NFPBFOUT,NFPBLOCS))
      CALL FPTRDTOA(NFPBFOUT,ZABUF_DEP,ZABUF)
      DEALLOCATE(ZABUF_DEP)
    ELSE
!     nfproma=nfproma_dep
      ZABUF => ZABUF_DEP(:,:,:)
    ENDIF

    CALL FPOSHORLAG(ZABUF,CDH)

  ELSE

    ALLOCATE(HFPBUF_DEP(NFPROMA_DEP,NFPBFOUT,NFPBLOCS_DEP))
    NULLIFY(HFPBUF)
    CALL FPOSHOR(ZFPBUF1,CDH,HFPBUF_DEP)
    DEALLOCATE(ZFPBUF1)

    IF (NFPDISTRIB > 0) THEN
      ALLOCATE(HFPBUF(NFPROMA,NFPBFOUT,NFPBLOCS))
      IF (LALLOFP) THEN
        WRITE(NULOUT,CLFMT1) 'HFPBUF_DEP ',SIZE(HFPBUF_DEP),SHAPE(HFPBUF_DEP)
      ENDIF
      CALL FPTRDTOA(NFPBFOUT,HFPBUF_DEP,HFPBUF)
      DEALLOCATE(HFPBUF_DEP)
    ELSE
!     nfproma=nfproma_dep
      HFPBUF => HFPBUF_DEP(:,:,:)
    ENDIF

    CALL FPOSHORLAG(HFPBUF,CDH)

!   Validation process for fullpos-2: biperiodicization takes place after the vertical interpolations
    IF (.NOT.(NFPOS==928 .AND. (.NOT.LFPART2) .AND. CFPFMT=='LELAM')) THEN
      IF (LFPEZO) THEN
        CLBIP='B'
        CALL FPEZO2H(CLBIP)
      ENDIF
    ENDIF

  ENDIF

  CALL GSTATS(8,1)

ENDIF

!     ------------------------------------------------------------------

!*       6.    LAGGED VERTICAL INTERPOLATIONS
!              ------------------------------

IF ((CDL == 'Z').OR.(CDL == 'E').OR.(CDL == 'L')) THEN

  CLCONF(6:6)=CDL

  CALL SUVFPOS(CDL,NFPGT1,NFPAUXB,NFPSPD,NFPSPB,NFPVEC,NFPSCA,&
   & NFPGT0B,NFPDYNB,NFPVECG,NFPSCAG,NFPIVEC,NFPISCA,NFPIVECG,NFPISCAG,&
   & NFPUVMN)
  IF (LTRACEFP) CALL PRINT_DIMS(CDH,CDL,CDW)
  CALL CPVPOSPR(CDL)
  CALL SUFPFIT(CDL,IFIT)
  NFPBFIN =0
  NFPBFOUT=NFPDYNB

  ALLOCATE(HFPBUF(NFPROMA,NFPAUXB,NFPBLOCS))
  IF (LALLOFP) THEN
    WRITE(NULOUT,CLFMT1) 'HFPBUF    ',SIZE(HFPBUF),SHAPE(HFPBUF)
  ENDIF
  ALLOCATE(GPP(NFPROMA,NFPGT1,NFPBLOCS))
  IF (LALLOFP) THEN
    WRITE(NULOUT,CLFMT1) 'GPP       ',SIZE(GPP),SHAPE(GPP)
  ENDIF

  CALL ENDVPOS(CDL,ZABUF,GPP)

  IF (NFPDISTRIB > 0) THEN
    DEALLOCATE(ZABUF)
  ELSE
    DEALLOCATE(ZABUF_DEP)
    NULLIFY(ZABUF)
  ENDIF
  IF (LALLOFP) THEN 
    WRITE(NULOUT,CLFMT0) 'ZABUF  '
  ENDIF

  IF (NFPGT1 == 0) THEN
    DEALLOCATE(GPP)
    IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'GPP '
  ENDIF


  IF (LFPEZO.AND.((CDL == 'Z').OR.(CDL == 'E').OR.(CDL == 'L'))) THEN
    CLBIP='A'
    CALL FPEZO2H(CLBIP)
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       7.    OUTPUT DIRECT TRANSFORMS.
!              ------------------------

IF (NFPGT1 > 0 .AND. IFIT==2) THEN

  CLCONF(7:7)='F'

  IF (NFPDOM > 1) CALL ABOR1 ('STEPO_FPOS : NOT READY FOR MULTI-SPECTRAL TRANSFORMS')
  IRESOL=NFPRESOL(1)
  ISPEC2=NFPSPEC2
  ALLOCATE(ZSPSCA(NFPSCA,ISPEC2),ZSPVOR(NFPVEC,ISPEC2),ZSPDIV(NFPVEC,ISPEC2))
  ALLOCATE(ZMEANU(NFPVEC),ZMEANV(NFPVEC))

  CALL TRANSDIR_FP(IRESOL,GPP,ZSPSCA,ZSPVOR,ZSPDIV,ZMEANU,ZMEANV)

  DEALLOCATE(GPP)
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'GPP '

  ALLOCATE(SPBFP(NFPSPB,ISPEC2),UMEAN(NFPUVMN),VMEAN(NFPUVMN))
  IF (LALLOFP) THEN
    WRITE(NULOUT,CLFMT1) 'SPBFP    ',SIZE(SPBFP),SHAPE(SPBFP)
    WRITE(NULOUT,CLFMT1) 'UMEAN    ',SIZE(UMEAN),SHAPE(UMEAN)
    WRITE(NULOUT,CLFMT1) 'VMEAN    ',SIZE(VMEAN),SHAPE(VMEAN)
  ENDIF

  CALL GSTATS(1992,0)
  CALL FPTSA_DIR(KRESOL=IRESOL,PSCA=ZSPSCA(:,:),PVOR=ZSPVOR(:,:),PDIV=ZSPDIV(:,:), &
   & PUMEAN=ZMEANU(:),PVMEAN=ZMEANV(:),PSPBFP=SPBFP(:,:),PUMEANFP=UMEAN(:),PVMEANFP=VMEAN(:))
  CALL GSTATS(1992,1)

  DEALLOCATE(ZSPSCA,ZSPVOR,ZSPDIV,ZMEANU,ZMEANV)

ENDIF

!     ------------------------------------------------------------------

!*       8.    SPECTRAL FILTERS IN OUTPUT SPACE
!              --------------------------------

IF (NFPGT1 > 0 .AND. IFIT==2) THEN
! Gaussian filter
  IF (NFPDOM > 1) CALL ABOR1 ('STEPO_FPOS : NOT READY FOR MULTI-SPECTRAL FILTERS')
  IRESOL=NFPRESOL(1)
! Gaussian filter
  CALL SPOSGF(IRESOL,SPBFP,LLSPOSGF)
! Low-pass filter
  CALL SPOS(IRESOL,SPBFP,LLSPOSLP)
  IF (LLSPOSGF.AND.LLSPOSLP) THEN
    CLCONF(8:8)='P'
  ELSEIF(LLSPOSGF) THEN
    CLCONF(8:8)='G'
  ELSEIF(LLSPOSLP) THEN
    CLCONF(8:8)='T'
  ELSE
    CLCONF(8:8)='0'
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       9.    OUTPUT INVERSE TRANSFORMS.
!              -------------------------

IF (NFPGT0B > 0 .AND. IFIT==2) THEN

  CLCONF(9:9)='F'

  IF (NFPDOM > 1) CALL ABOR1 ('STEPO_FPOS : NOT READY FOR MULTI-SPECTRAL TRANSFORMS')
  IRESOL=NFPRESOL(1)
  ISPEC2=NFPSPEC2
  ALLOCATE(ZSPSCA(NFPISCA,ISPEC2),ZSPVOR(NFPIVEC,ISPEC2),ZSPDIV(NFPIVEC,ISPEC2))
  ALLOCATE(ZMEANU(NFPIVEC),ZMEANV(NFPIVEC))

  CALL FPTSA_INV(KRESOL=IRESOL,PSPBFP=SPBFP(:,:),PUMEANFP=UMEAN(:), &
   & PVMEANFP=VMEAN(:),PSCA=ZSPSCA(:,:),PVOR=ZSPVOR(:,:),PDIV=ZSPDIV(:,:), &
   & PUMEAN=ZMEANU(:),PVMEAN=ZMEANV(:))

  DEALLOCATE(SPBFP,UMEAN,VMEAN)
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'SPBFP    '
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'UMEAN    '
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'VMEAN    '

  ALLOCATE (GPP(NPROMA,NFPGT0B,NGPBLKS))
  IF (LALLOFP) THEN
    WRITE(NULOUT,CLFMT1) 'GPP       ',SIZE(GPP),SHAPE(GPP)
  ENDIF

  CALL TRANSINV_FP(IRESOL,ZSPSCA,ZSPVOR,ZSPDIV,ZMEANU,ZMEANV,GPP)

  DEALLOCATE(ZSPSCA,ZSPVOR,ZSPDIV,ZMEANU,ZMEANV)

  CALL ABOR1('STEPO_FPOS:GPP TO BE TRANSFERRED TO HFPBUF')

  DEALLOCATE(GPP)
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'GPP '

ENDIF

!     ------------------------------------------------------------------

!*       8.    IO
!              --

! Allocate and initialize descriptors
CALL SUVFPOSL(.TRUE.)
! Physical I/O
CALL IOFPOS(CDW)
! Deallocate descriptors
CALL SUVFPOSL(.FALSE.)
  
IF (ALLOCATED(SPBFP)) THEN
  DEALLOCATE(SPBFP,UMEAN,VMEAN)
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'SPBFP    '
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'UMEAN    '
  IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'VMEAN    '
ENDIF

IF (NFPDISTRIB > 0) THEN
  IF (ASSOCIATED(HFPBUF)) THEN      
    DEALLOCATE(HFPBUF)
    IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'HFPBUF   '
  ENDIF
ELSE
  IF (ALLOCATED(HFPBUF_DEP)) THEN      
    DEALLOCATE(HFPBUF_DEP)
    NULLIFY(HFPBUF)
    IF (LALLOFP) WRITE(NULOUT,CLFMT0) 'HFPBUF_DEP'
  ENDIF
ENDIF


WRITE(NULOUT,'('' STEPO_FPOS WAS : '',A10)') CLCONF//CDW
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('STEPO_FPOS',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE PRINT_DIMS(CD1,CD2,CD3)

CHARACTER(LEN=1),INTENT(IN) :: CD1
CHARACTER(LEN=1),INTENT(IN) :: CD2
CHARACTER(LEN=1),INTENT(IN) :: CD3
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('STEPO_FPOS:PRINT_DIMS',0,ZHOOK_HANDLE)

  WRITE(UNIT=NULOUT,FMT='('' FULLPOS DIMENSIONNING FOR CONFIGURATION '',3A1)') &
   & CD1,CD2,CD3
  WRITE(UNIT=NULOUT,FMT='('' NFPGT1 = '',I4,'' NFPAUXB = '',I4,'' NFPSPD = '',I4, &
   & '' NFPSPB = '',I4,'' NFPVEC = '',I4,'' NFPSCA = '',I4,'' NFPGT0B = '',I4,&
   & '' NFPDYNB = '',I4)') NFPGT1,NFPAUXB,NFPSPD,NFPSPB,NFPVEC,NFPSCA,NFPGT0B,NFPDYNB
  WRITE(UNIT=NULOUT,FMT='('' NAFPOS = '',I4)') NAFPOS
  WRITE(UNIT=NULOUT,FMT='('' NFPVEC = '',I4,'' NFPSCA = '',I4,'' NFPVECG = '',I4, &
   & '' NFPSCAG = '',I4)') NFPVEC,NFPSCA,NFPVECG,NFPSCAG
  WRITE(UNIT=NULOUT,FMT='('' NFPIVEC = '',I4,'' NFPISCA = '',I4,'' NFPIVECG = '', &
   & I4,'' NFPISCAG = '',I4)') NFPIVEC,NFPISCA,NFPIVECG,NFPISCAG
  WRITE(UNIT=NULOUT,FMT='('' NFPUVMN = '',I4)') NFPUVMN

IF (LHOOK) CALL DR_HOOK('STEPO_FPOS:PRINT_DIMS',1,ZHOOK_HANDLE)

END SUBROUTINE PRINT_DIMS

END SUBROUTINE STEPO_FPOS
