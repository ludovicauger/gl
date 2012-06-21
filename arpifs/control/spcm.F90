SUBROUTINE SPCM(CDCONF)

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LNHDYN
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2   
USE YOMDYN   , ONLY : LIMPF    ,LVERFLT  ,LSIDG
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLAP   , ONLY : MYMS
USE YOMMP    , ONLY : MYSETN   ,NPTRMF   ,NSPSTAF  ,NPSP     ,NSPEC2V  , &
 &                    NSPEC2VF  
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSPD    ,SPSVD    , &
 &                    SPSP     ,SPGFL  
USE YOMAUX   , ONLY : SPVDAUX
USE YOM_YGFL , ONLY : YGFL

#ifdef DOC
!------------------------------------------------------------------------------
! SPCM* - Multi tasking interface to SPC

! Purpose
! -------
!   Multi tasking interface (also calls SPC single-tasked if
!   multi-tasking not requested).

! Interface
! ---------
!   CDCONF - configuration of work (see doc.)

! Externals
! ---------
!   Called by SPCH.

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
!      Jan-1994 K. YESSAD     multitasking on zonal wave number.
!   06-Apr-1994 R. El Khatib  Full-POS implementation
!   01-Oct-1995 MPP Group     Support for Distributed Memory version
!   12-Dec-1996 L. Isaksen    Merge Message Passing and SH-memory
!   09-Jun-1997 K. YESSAD     A-level parallelisation of FULL-POS spectral fit
!                             (plug SPOS if DM).
!   20-Aug-1997 E. Holm       Call to trmtos/trstom includes ozone
!   18-Apr-2000 M. Szczech    Add horizontal diffusion for thermodynamic ozon
!   15-Oct-2001 D. Salmond    FULLIMP mods
!   01-Oct-2003 M. Hamrud     CY28 Cleaning
!   10-Jan-2004 M. Hamrud     CY28R1 Cleaning
!   10-Jun-2004 J. Masek      NH cleaning (LFULLIMP)
!   15-Nov-2004 K. Yessad     Update the enhanced diffusion
!   08-Feb-2005 K. Yessad     SI scheme for ARPEGE NH model
!   08-Feb-2005 K. Yessad     Mass correction moved in SPCMASCOR
! End Modifications
!------------------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSPDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSVDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSVDAUXG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZDUMGFL(NFLEVL,NSPEC2,YGFL%NUMSPFLDS)
REAL(KIND=JPRB) ::  ZDUMGFLG(NFLEVG,MAX(NSPEC2V,NSPEC2VF),YGFL%NUMSPFLDS)
REAL(KIND=JPRB) :: Z

LOGICAL :: LLONEM

INTEGER(KIND=JPIM) :: IEND, IM, ISTA, ITYPE, JMLOCF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "spcsi.intfb.h"
#include "spchor.intfb.h"
#include "spcmascor.intfb.h"
#include "spnhsi.intfb.h"
#include "spos.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

IF (LSIDG.OR.LIMPF) THEN
  LLONEM=.TRUE.
ELSE
  LLONEM=.FALSE.
ENDIF

IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I' &
 & .OR.CDCONF == 'P'.OR.CDCONF == 'S'.OR.CDCONF == 'T') THEN

  IF (CDCONF == 'P') THEN

!   * FILTERING OF FULL-POS SPECTRAL FIELDS.

    CALL SPOS

  ELSE

!   * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.

    IF (CDCONF /= 'F') THEN

!     * Transpose spectral data to vertical columns
!       Vorticity is only required if LIMPF=.T. OR LVERFLT=.T.

      IF (LIMPF.OR.LVERFLT) THEN
        ITYPE=1
      ELSE
        ITYPE=4
      ENDIF

      CALL GSTATS(54,0)
      CALL TRMTOS(SPVOR,SPDIV,SPT,SPSPD,SPSVD,SPVDAUX,ZDUMGFL,SPSP,&
       & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPDG,ZSPSVDG,ZSPSVDAUXG,ZDUMGFLG,ZSPSPG,&
       & ITYPE,LLONEM)  
      CALL GSTATS(54,2)

      CALL GSTATS(9,0)
      IF (LLONEM) THEN

!       * Each zonal wave number has to be treated separately

        CALL GSTATS(1029,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JMLOCF,IM,ISTA,IEND)
        DO JMLOCF=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
          IM=MYMS(JMLOCF)
          ISTA=NSPSTAF(IM)
          IEND=ISTA+2*(NSMAX+1-IM)-1
          CALL SPCMASCOR(CDCONF,IM,ISTA,IEND,LLONEM,ZSPSPG)  
          IF (LNHDYN) THEN
            CALL SPNHSI(CDCONF,IM,ISTA,IEND,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG,ZSPSVDAUXG)  
          ELSE
            CALL SPCSI(CDCONF,IM,ISTA,IEND,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG)  
          ENDIF
        ENDDO
!$OMP END PARALLEL DO
        CALL GSTATS(1029,1)

      ELSE

!       * All spectral colunms can be done in one go

        IF (NSPEC2V > 0) THEN
          IM=-999
          CALL SPCMASCOR(CDCONF,IM,1,NSPEC2V,LLONEM,ZSPSPG)  
          IF (LNHDYN) THEN
            CALL SPNHSI(CDCONF,IM,1,NSPEC2V,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG,ZSPSVDAUXG)  
          ELSE
            CALL SPCSI(CDCONF,IM,1,NSPEC2V,LLONEM,&
             & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG)  
          ENDIF
        ENDIF

      ENDIF

!     * Transpose spectral data back to level structure

      CALL GSTATS(9,2)
      CALL GSTATS(54,3)
      CALL TRSTOM(&
       & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPDG,ZSPSVDG,ZSPSVDAUXG,ZDUMGFLG,ZSPSPG,&
       & SPVOR,SPDIV,SPT,SPSPD,SPSVD,SPVDAUX,ZDUMGFL,SPSP,ITYPE,&
       & LLONEM,.TRUE.)  
    
      CALL GSTATS(54,1)
      CALL GSTATS(9,3)
    ELSE
      CALL GSTATS(9,0)
    ENDIF

!   * HORIZONTAL DIFFUSION, FILTERING ECPOS FIELDS, NUDGING.

    IF (NSPEC2 > 0) THEN

      CALL SPCHOR(CDCONF,1,NSPEC2,SPVOR,SPDIV,SPT,SPSPD,SPSVD,SPVDAUX, &
       & SPGFL,SPSP)
    
!     * To make sure SPSP(:) is not used inadvertently if NPSP.NE.1
      IF (NPSP /= 1) SPSP(:)=HUGE(Z)

    ENDIF
    CALL GSTATS(9,1)
    
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCM',1,ZHOOK_HANDLE)
END SUBROUTINE SPCM
