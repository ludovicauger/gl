SUBROUTINE SPCM(CDCONF)

!------------------------------------------------------------------------------
! SPCM* - Interface to spectral calculations

! Purpose
! -------

! Interface
! ---------
!   CDCONF - configuration of work (see doc.)
!            CDCONF='0': nothing done
!            CDCONF='A': SI scheme and horizontal diffusion done.
!            CDCONF='I': SI scheme done; no horizontal diffusion.

! Externals
! ---------

! Method
! ------

! Reference
! ---------
!   ECMWF Research Department documentation of the IFS
!   Documentation about FULL-POS.

! Author
! ------
!   24-Nov-1987 Mats Hamrud and Philippe Courtier (ECMWF)

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud     CY28 Cleaning
!   10-Jan-2004 M. Hamrud     CY28R1 Cleaning
!   10-Jun-2004 J. Masek      NH cleaning (LFULLIMP)
!   15-Nov-2004 K. Yessad     Update the enhanced diffusion
!   08-Feb-2005 K. Yessad     SI scheme for ARPEGE NH model
!   08-Feb-2005 K. Yessad     Mass correction moved in SPCMASCOR
!   17-Jul-2005 R. Brozkova   Move old VDAUX to SPNHX structure ("X" term) 
!   K. Yessad 15-May-2006: memory optimisations for stretched geometry
!   08-Feb-2008 N.Wedi        call to SPCMASCOR changed
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   T.Wilhelmsson 09-09-25: Remove LFULLM requirement for LIMPF
!   K. Yessad (Feb 2012): simplifications for tests and CDCONF.
!   01-Nov-2011 N. Wedi :     introduce LGRADSP
!   R. El Khatib 18-Jul-2012 Fullpos move away
!   P. Marguinaud (Sep 2012): make ZSPAUXG argument of SPCSI optional 
!                             to avoid passing a NULL pointer
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LR3D     ,LNHDYN
USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSMAX    ,NSPEC2   ,NUMP   
USE YOMDYNA  , ONLY : LNH_PDVD ,LNH_GEOGW
USE YOMDYNDIFF,ONLY : LGRADSP
USE YOMDYN   , ONLY : LIMPF    ,LSIDG    ,NSITER   ,NCURRENT_ITER
USE YOMLAP   , ONLY : MYMS     ,NASM0
USE YOMMP    , ONLY : MYSETN   ,NPTRMF   ,NSPSTAF  ,NPSP     ,NSPEC2V  , &
 &                    NSPEC2VF ,MYSETW   ,NPROCM 
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSPD    ,SPSVD    , &
 &                    SPNHX    ,SPSP     ,SPGFL    ,SPVOR_FLT,SPDIV_FLT
USE YOMMASS  , ONLY : LMASCOR 
USE YOMSPDDH , ONLY : SPTNDHD_VOR      ,SPTNDHD_DIV      ,SPTNDHD_T    , &
 &                    SPTNDHD_GFL      ,SPTNDSI_VOR      ,SPTNDSI_DIV  , &
 &                    SPTNDSI_T        ,SPTNDHD_SPD      ,SPTNDHD_SVD  , &
 &                    SPTNDHD_SNHX     ,SPTNDSI_SPD      ,SPTNDSI_SVD
USE YOMLDDH  , ONLY : LRSIDDH

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, IM, IMLOC, ISTA, JMLOC, ISPEC2V

LOGICAL :: LLONEM
LOGICAL :: LLMASCOR, LLDO, LLDOSI, LLDOHD

REAL(KIND=JPRB),ALLOCATABLE ::  ZSPVORG(:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPDIVG(:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPTG  (:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPSPDG(:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPSVDG(:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPSPG (:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPAUX (:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPAUXG(:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPTNDSI_VORG(:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPTNDSI_DIVG(:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPTNDSI_TG(:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPTNDSI_SPDG(:,:)
REAL(KIND=JPRB),ALLOCATABLE ::  ZSPTNDSI_SVDG(:,:)

REAL(KIND=JPRB) ::  Z, ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "spcimpfinit.intfb.h"
#include "spcsi.intfb.h"
#include "spcimpfpost.intfb.h"
#include "spchor.intfb.h"
#include "spcmascor.intfb.h"
#include "spnhsi.intfb.h"
#include "spnhsi_geogw.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"
#include "spfilt.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPCM',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (LSIDG.OR.(LNHDYN.AND.LIMPF)) THEN
  LLONEM=.TRUE.
ELSE
  LLONEM=.FALSE.
ENDIF

ISPEC2V=MAX(NSPEC2V,NSPEC2VF)

IF (CDCONF == 'A'.OR.CDCONF == 'I') THEN

 IF (LR3D) THEN

  ! * SPECTRAL MASS CORRECTOR.
  !   ncurrent_iter=nsiter: always done if lmascor=T.
  !   ncurrent_iter<nsiter: never done.

  LLDO=(MYSETW == NPROCM(0).AND.(NPSP==1))
  LLMASCOR=LMASCOR.AND.(CDCONF == 'A'.OR.CDCONF == 'I').AND.LLDO.AND.(NCURRENT_ITER==NSITER)
  IF( LLMASCOR ) CALL SPCMASCOR

  ! * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.
  LLDOSI=(CDCONF == 'A'.OR.CDCONF == 'I')

  IF (LLDOSI) THEN

    ALLOCATE(ZSPVORG(NFLEVG,ISPEC2V))
    ALLOCATE(ZSPDIVG(NFLEVG,ISPEC2V))
    ALLOCATE(ZSPTG  (NFLEVG,ISPEC2V))
    ALLOCATE(ZSPSPDG(NFLEVG,ISPEC2V))
    ALLOCATE(ZSPSVDG(NFLEVG,ISPEC2V))
    ALLOCATE(ZSPSPG (ISPEC2V))

    IF (LRSIDDH) THEN
      ALLOCATE(ZSPTNDSI_VORG(NFLEVG,ISPEC2V))
      ALLOCATE(ZSPTNDSI_DIVG(NFLEVG,ISPEC2V))
      ALLOCATE(ZSPTNDSI_TG(NFLEVG,ISPEC2V))
      IF (LNHDYN) ALLOCATE(ZSPTNDSI_SPDG(NFLEVG,ISPEC2V))
      IF (LNHDYN) ALLOCATE(ZSPTNDSI_SVDG(NFLEVG,ISPEC2V))
    ELSE
      ALLOCATE(ZSPTNDSI_VORG(1,1))
      ALLOCATE(ZSPTNDSI_DIVG(1,1))
      ALLOCATE(ZSPTNDSI_TG(1,1))
      IF (LNHDYN) ALLOCATE(ZSPTNDSI_SPDG(1,1))
      IF (LNHDYN) ALLOCATE(ZSPTNDSI_SVDG(1,1))
    ENDIF
      
    IF (LIMPF.AND..NOT.LNHDYN) THEN
      ALLOCATE(ZSPAUX(NFLSUR,NSPEC2))
      ALLOCATE(ZSPAUXG(NFLEVG,ISPEC2V))
    ENDIF

    CALL GSTATS(9,0)
    IF (LIMPF.AND..NOT.LNHDYN) THEN
      CALL GSTATS(1022,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JMLOC,IM,ISTA,IEND)
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ISTA=NASM0(IM)
        IEND=ISTA+2*(NSMAX+1-IM)-1
        CALL SPCIMPFINIT(IM,ISTA,IEND,SPVOR,ZSPAUX)  
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1022,1)
    ENDIF

    !     - Transpose spectral data to vertical columns

    CALL GSTATS(9,2)
    CALL GSTATS(54,0)
    ! Could be optimized by transposing spvor only if (limpf and lnhdyn)
    IF (LIMPF.AND..NOT.LNHDYN) THEN
      CALL TRMTOS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,PSPSPD=SPSPD,&
        & PSPSVD=SPSVD,PSPSP=SPSP,PSPAUX=ZSPAUX,&
        & PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,PSPSPDG=ZSPSPDG,&
        & PSPSVDG=ZSPSVDG,PSPSPG=ZSPSPG,PSPAUXG=ZSPAUXG,&
        & LDFULLM=LLONEM)  
    ELSE
      CALL TRMTOS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,PSPSPD=SPSPD,&
        & PSPSVD=SPSVD,PSPSP=SPSP,&
        & PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,PSPSPDG=ZSPSPDG,&
        & PSPSVDG=ZSPSVDG,PSPSPG=ZSPSPG,&
        & LDFULLM=LLONEM)
    ENDIF
    CALL GSTATS(54,2)
    CALL GSTATS(9,3)

    IF (LLONEM) THEN

      !     - Each zonal wave number has to be treated separately

      CALL GSTATS(1023,0)
!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) PRIVATE(JMLOC,IM,ISTA,IEND)
      DO JMLOC=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
        IM=MYMS(JMLOC)
        ISTA=NSPSTAF(IM)
        IEND=ISTA+2*(NSMAX+1-IM)-1
        IF (LNHDYN) THEN
          IF (LNH_PDVD) THEN
            CALL SPNHSI(IM,JMLOC,ISTA,IEND,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG,&
             & ZSPTNDSI_VORG,ZSPTNDSI_DIVG,ZSPTNDSI_TG,ZSPTNDSI_SPDG,ZSPTNDSI_SVDG)
          ELSEIF (LNH_GEOGW) THEN
            CALL SPNHSI_GEOGW(IM,JMLOC,ISTA,IEND,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
          ENDIF
        ELSE
          IF (LIMPF) THEN
            CALL SPCSI(IM,JMLOC,ISTA,IEND,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPTNDSI_VORG,&
             & ZSPTNDSI_DIVG,ZSPTNDSI_TG,PSPAUXG=ZSPAUXG)  
          ELSE
            CALL SPCSI(IM,JMLOC,ISTA,IEND,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPTNDSI_VORG,&
             & ZSPTNDSI_DIVG,ZSPTNDSI_TG)  
          ENDIF
        ENDIF
      ENDDO
!$OMP END PARALLEL DO
      CALL GSTATS(1023,1)

    ELSE

      !     - All spectral colunms can be done in one go

      IF (NSPEC2V > 0) THEN
        IM=-999
        IMLOC=-999
        IF (LNHDYN) THEN
          IF (LNH_PDVD) THEN
            CALL SPNHSI(IM,IMLOC,1,NSPEC2V,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG,&
             & ZSPTNDSI_VORG,ZSPTNDSI_DIVG,ZSPTNDSI_TG,ZSPTNDSI_SPDG,ZSPTNDSI_SVDG)
          ELSEIF (LNH_GEOGW) THEN
            CALL SPNHSI_GEOGW(IM,IMLOC,1,NSPEC2V,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
          ENDIF
        ELSE
          IF (LIMPF) THEN
            CALL SPCSI(IM,IMLOC,1,NSPEC2V,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPTNDSI_VORG,&
             & ZSPTNDSI_DIVG,ZSPTNDSI_TG,PSPAUXG=ZSPAUXG)
          ELSE
            CALL SPCSI(IM,IMLOC,1,NSPEC2V,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPTNDSI_VORG,&
             & ZSPTNDSI_DIVG,ZSPTNDSI_TG)
          ENDIF
        ENDIF
      ENDIF

    ENDIF

    !     - Transpose spectral data back to level structure

    CALL GSTATS(9,2)
    CALL GSTATS(54,3)
    ! Could be optimized by transposing zspvorg only if (limpf and lnhdyn)
    CALL TRSTOM(&
     & PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,PSPSPDG=ZSPSPDG,&
     & PSPSVDG=ZSPSVDG,PSPSPG=ZSPSPG,&
     & PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,PSPSPD=SPSPD,&
     & PSPSVD=SPSVD,PSPSP=SPSP,&
     & LDFULLM=LLONEM,LDNEEDPS=.TRUE.)  

    IF (LRSIDDH) THEN
      CALL TRSTOM(&
       & PSPVORG=ZSPTNDSI_VORG,PSPDIVG=ZSPTNDSI_DIVG,PSPTG=ZSPTNDSI_TG,&
       & PSPSPDG=ZSPTNDSI_SPDG,PSPSVDG=ZSPTNDSI_SVDG,&
       & PSPVOR=SPTNDSI_VOR,PSPDIV=SPTNDSI_DIV,PSPT=SPTNDSI_T,&
       & PSPSPD=SPTNDSI_SPD,PSPSVD=SPTNDSI_SVD,&
       & LDFULLM=LLONEM,LDNEEDPS=.FALSE.)
    ENDIF

    CALL GSTATS(54,1)
    CALL GSTATS(9,3)

    IF (LIMPF.AND..NOT.LNHDYN) THEN
      CALL GSTATS(1024,0)
      IF (LRSIDDH) SPTNDSI_VOR(:,:)=SPTNDSI_VOR(:,:)-SPVOR(:,:)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JMLOC,IM,ISTA,IEND)
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ISTA=NASM0(IM)
        IEND=ISTA+2*(NSMAX+1-IM)-1
        CALL SPCIMPFPOST(IM,ISTA,IEND,SPDIV,SPVOR)  
      ENDDO
!$OMP END PARALLEL DO
      IF (LRSIDDH) SPTNDSI_VOR(:,:)=SPTNDSI_VOR(:,:)+SPVOR(:,:)
      CALL GSTATS(1024,1)
    ENDIF

    IF (ALLOCATED(ZSPVORG)) DEALLOCATE(ZSPVORG)
    IF (ALLOCATED(ZSPDIVG)) DEALLOCATE(ZSPDIVG)
    IF (ALLOCATED(ZSPTG)) DEALLOCATE(ZSPTG)
    IF (ALLOCATED(ZSPSPDG)) DEALLOCATE(ZSPSPDG)
    IF (ALLOCATED(ZSPSVDG)) DEALLOCATE(ZSPSVDG)
    IF (ALLOCATED(ZSPSPG)) DEALLOCATE(ZSPSPG)

    IF (ALLOCATED(ZSPTNDSI_VORG)) DEALLOCATE(ZSPTNDSI_VORG)
    IF (ALLOCATED(ZSPTNDSI_DIVG)) DEALLOCATE(ZSPTNDSI_DIVG)
    IF (ALLOCATED(ZSPTNDSI_TG)) DEALLOCATE(ZSPTNDSI_TG)
    IF (ALLOCATED(ZSPTNDSI_SPDG)) DEALLOCATE(ZSPTNDSI_SPDG)
    IF (ALLOCATED(ZSPTNDSI_SVDG)) DEALLOCATE(ZSPTNDSI_SVDG)

    IF (ALLOCATED(ZSPAUX)) DEALLOCATE(ZSPAUX)
    IF (ALLOCATED(ZSPAUXG)) DEALLOCATE(ZSPAUXG)

  ELSE
    CALL GSTATS(9,0)
  ENDIF ! LLDOSI

  ! * HORIZONTAL DIFFUSION, FILTERING ECPOS FIELDS, NUDGING.
  LLDOHD=(CDCONF == 'A')

  IF (LLDOHD .AND. NSPEC2 > 0) THEN

    IF( LGRADSP ) THEN
      CALL SPFILT(1,NSPEC2,SPVOR_FLT,SPDIV_FLT)
    ENDIF

    CALL SPCHOR(1,NSPEC2,SPVOR,SPDIV,SPT,SPSPD,SPSVD,SPNHX, &
     & SPGFL,SPSP,SPTNDHD_VOR,SPTNDHD_DIV,SPTNDHD_T, &
     & SPTNDHD_SPD,SPTNDHD_SVD,SPTNDHD_SNHX,SPTNDHD_GFL)
    
    !     - To make sure SPSP(:) is not used inadvertently if NPSP.NE.1
    IF (NPSP /= 1) SPSP(:)=HUGE(Z)

  ENDIF
  CALL GSTATS(9,1)

 ELSE

  CALL ABOR1('SPCM MUST NOT BE CALLED FOR THIS VALUE OF NCONF')

 ENDIF ! LR3D

ELSE

  IF (CDCONF /= '0') THEN
    WRITE (NULOUT,*) 'CDCONF(9:9) = ', CDCONF
    CALL ABOR1('SPCM: CONFIGURATION NOT ALLOWED: CHECK CDCONF')
  ENDIF

ENDIF ! CDCONF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCM',1,ZHOOK_HANDLE)
END SUBROUTINE SPCM
