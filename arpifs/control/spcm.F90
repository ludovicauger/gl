SUBROUTINE SPCM(CDCONF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2   
USE YOMCT0   , ONLY : LFULLIMP  
USE YOMLAP   , ONLY : MYMS
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSP     ,SPGFL  
USE YOMMP    , ONLY : MYSETN   ,NPTRMF   ,NSPSTAF  ,NPSP     ,&
 & NSPEC2V  ,NSPEC2VF  
USE YOMDYN   , ONLY : LIMPF    ,LVERFLT  ,LSIDG
USE YOM_YGFL , ONLY : YGFL

#ifdef DOC

!**** *SPCM* - Multi tasking interface to SPC

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPC single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *SPCM(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!          See #include below.

!     Method.
!     -------

!     Externals.
!     ----------
!       Called by SPCH.
!       Calls SPOS,SPCSI,SPCHOR.
!             TRMTOS,TRSTOM (transposition routines)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified by K. YESSAD (JAN 1994): multitasking on zonal wave number.
!        Modified by R. El Khatib (94-04-06) Full-POS implementation
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        L. Isaksen : 96-12-12 Merge Message Passing and SH-memory
!        K. YESSAD: 97-06-09 A-level parallelisation of FULL-POS spectral fit
!                            (plug SPOS if DM).
!        E. Holm    : 97-08-20 Call to trmtos/trstom includes ozone
!        M. Szczech: 00-04-18 Add horizontal diffusion for thermodynamic ozon
!        D.Salmond (15-10-01) FULLIMP mods
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZDUMGFL(NFLEVL,NSPEC2,YGFL%NUMSPFLDS)
REAL(KIND=JPRB) ::  ZDUMGFLG(NFLEVG,MAX(NSPEC2V,NSPEC2VF),YGFL%NUMSPFLDS)
REAL(KIND=JPRB) :: Z

LOGICAL :: LL_LTEMP
LOGICAL :: LLONEM

INTEGER(KIND=JPIM) :: I3DF, IEND, IM, ISPEC2V, ISTA, ITYPE, JMLOCF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "trmtos.h"
#include "trstom.h"
#include "spcsi.h"
#include "spchor.h"
#include "brptob.h"
END INTERFACE

#include "spos.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

LL_LTEMP=.FALSE.

IF (LSIDG.OR.LIMPF.OR.LFULLIMP) THEN
  LLONEM=.TRUE.
  ISPEC2V=NSPEC2VF
ELSE
  LLONEM=.FALSE.
  ISPEC2V=NSPEC2V
ENDIF

IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.CDCONF == 'P') THEN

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
        I3DF=3+1
      ELSE
        ITYPE=4
        I3DF=1+1
      ENDIF

      CALL GSTATS(54,0)
      CALL TRMTOS(SPVOR,SPDIV,SPT,ZDUMGFL,SPSP,&
       & ZSPVORG,ZSPDIVG,ZSPTG,ZDUMGFLG,ZSPSPG,&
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
          CALL SPCSI(CDCONF,IM,ISTA,IEND,LLONEM,ISPEC2V,&
           & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG)  
        ENDDO
!$OMP END PARALLEL DO
        CALL GSTATS(1029,1)

      ELSE

!       * All spectral colunms can be done in one go

        IF (NSPEC2V > 0) THEN
          IM=-999
          CALL SPCSI(CDCONF,IM,1,NSPEC2V,LLONEM,ISPEC2V,ZSPVORG,&
           & ZSPDIVG,ZSPTG,ZSPSPG)  
        ENDIF

      ENDIF

!     * Transpose spectral data back to level structure

      CALL GSTATS(9,2)
      CALL GSTATS(54,3)
      CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZDUMGFLG,ZSPSPG,&
       & SPVOR,SPDIV,SPT,ZDUMGFL,SPSP,ITYPE,&
       & LLONEM,.TRUE.)  
    
      CALL GSTATS(54,1)
      CALL GSTATS(9,3)
    ELSE
      CALL GSTATS(9,0)
    ENDIF

!   * HORIZONTAL DIFFUSION, FILTERING ECPOS FIELDS, NUDGING.

    IF (NSPEC2 > 0) THEN

      CALL SPCHOR(CDCONF,1,NSPEC2,SPVOR,SPDIV,SPT,SPGFL,SPSP)
    
!     * To make sure SPSP(:) is not used inadvertently if NPSP.NE.1
      IF (NPSP /= 1) SPSP(:)=HUGE(Z)

    ENDIF
    CALL GSTATS(9,1)
    
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCM',1,ZHOOK_HANDLE)
END SUBROUTINE SPCM
