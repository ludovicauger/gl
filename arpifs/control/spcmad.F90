SUBROUTINE SPCMAD(CDCONF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2   
USE YOMCT0   , ONLY : NPRTRV
USE YOMLAP   , ONLY : MYMS
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSPD    ,SPSVD    ,&
 & SPGFL    ,SPSP
USE YOMAUX   , ONLY : SPVDAUX
USE YOMMP    , ONLY : MYSETN   ,NPTRMF   ,NSPSTAF  ,NSPEC2V  ,NSPEC2VF  
USE YOMDYN   , ONLY : LIMPF    ,LSIDG
USE YOM_YGFL , ONLY : YGFL

#ifdef DOC

!**** *SPCMAD* - Multi tasking interface to SPCAD

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPCAD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *SPCMAD(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!                            NONE.
!     Method.
!     -------

!     Externals.   SPCAD - Spectral space computations
!     ----------   
!                  Called by SPCHAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-24
!        Modified by K. YESSAD (MAR 1994): multitasking on zonal wave number.
!        L. Isaksen 96-02-20 Adapted for Message Passing
!        L. Isaksen 96-12-12 Merge Message Passing and SH-memory
!        E. Holm    : 97-08-20 Call to trmtos/trstom includes ozone
!        M. Szczech: 00-04-18 Add horizontal diffusion for thermodynamic ozon
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        08-Feb-2005 K. Yessad     NH in ARPEGE
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IEND, IM, ISPEC2V, ISTA, ITYPE, JMLOCF

LOGICAL :: LLONEM

REAL(KIND=JPRB) ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSPDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSVDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSVDAUXG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZDUMGFL(NFLEVL,NSPEC2,YGFL%NUMSPFLDS)
REAL(KIND=JPRB) ::  ZDUMGFLG(NFLEVG,MAX(NSPEC2V,NSPEC2VF),YGFL%NUMSPFLDS)
REAL(KIND=JPRB) ::  ZSPTALLG(NFLEVG,NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "brptob.intfb.h"
#include "spcsiad.intfb.h"
#include "spchorad.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCMAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF(CDCONF == 'A'.OR.CDCONF == 'I'.OR.CDCONF == 'P') THEN
  IF (LSIDG.OR.LIMPF.OR.CDCONF == 'P') THEN
    LLONEM=.TRUE.
    ISPEC2V=NSPEC2VF
  ELSE
    LLONEM=.FALSE.
    ISPEC2V=NSPEC2V
  ENDIF

  CALL GSTATS(36,0)

! * Transpose spectral data to vertical columns
!   Vorticity is only required if LIMPF=.T.

  IF (NSPEC2 > 0) THEN

!   * Copies of surface pressure and temperature are required 
!     on all PE's

    IF(NPRTRV > 1) CALL BRPTOB(SPSP,SPT,ZSPTALLG)
    CALL SPCHORAD(CDCONF,1,NSPEC2,SPVOR,SPDIV,SPT,SPGFL,SPSP,ZSPTALLG)
  ENDIF

! * Transpose spectral data to vertical columns
!   Vorticity is only required if LIMPF=.T.

  IF (LIMPF) THEN
    ITYPE=1
  ELSE
    ITYPE=4
  ENDIF

  CALL GSTATS(36,2)
  CALL GSTATS(86,0)
  CALL TRMTOS(SPVOR,SPDIV,SPT,SPSPD,SPSVD,SPVDAUX,ZDUMGFL,SPSP,&
   & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPDG,ZSPSVDG,ZSPSVDAUXG,ZDUMGFLG,ZSPSPG,&
   & ITYPE,LLONEM)  

  CALL GSTATS(86,2)
  CALL GSTATS(36,3)
  IF (LLONEM) THEN

!   * Each zonal wave number has to be treated separately

    CALL GSTATS(1030,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JMLOCF,IM,ISTA,IEND)
    DO JMLOCF=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
      IM=MYMS(JMLOCF)
      ISTA=NSPSTAF(IM)
      IEND=ISTA+2*(NSMAX+1-IM)-1
      IF (CDCONF /= 'P') THEN
        CALL SPCSIAD(CDCONF,IM,ISTA,IEND,LLONEM,ISPEC2V,&
         & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG)  
      ELSE
!C            ""CALL SPOSAD(IM)""
        CALL ABOR1('SPCMAD: CALL TO SPOSAD NOT IMPLEMENTED')
      ENDIF
    ENDDO
!$OMP END PARALLEL DO
    CALL GSTATS(1030,1)

  ELSE

!   * All spectral colunms can be done in one go

    IF (NSPEC2V > 0) THEN
      IM=-999
      CALL SPCSIAD(CDCONF,IM,1,NSPEC2V,LLONEM,ISPEC2V,ZSPVORG,&
       & ZSPDIVG,ZSPTG,ZSPSPG)  
    ENDIF
  ENDIF

! * Transpose spectral data back to level structure

  CALL GSTATS(36,1)
  CALL GSTATS(86,3)
  CALL TRSTOM(&
   & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPDG,ZSPSVDG,ZSPSVDAUXG,ZDUMGFLG,ZSPSPG,&
   & SPVOR,SPDIV,SPT,SPSPD,SPSVD,SPVDAUX,ZDUMGFL,SPSP,ITYPE,&
   & LLONEM,.FALSE.)  
  CALL GSTATS(86,1)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCMAD',1,ZHOOK_HANDLE)
END SUBROUTINE SPCMAD
