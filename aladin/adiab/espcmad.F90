SUBROUTINE ESPCMAD(CDCONF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   
USE YOMCT0   , ONLY : LNHDYN
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,&
 & SPGFL   ,SPSPD    ,SPSVD    ,SPSP  
USE YOMMP    , ONLY : NSPEC2V  ,NSPEC2VF
USE YOMDYN   , ONLY : LSIDG    ,LIMPF
USE YOMAUX   , ONLY : SPVDAUX
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL

#ifdef DOC

!**** *ESPCMAD* - Multi-tasking interface to ESPCAD.

!     Purpose.
!     --------
!        Multi tasking interface (also calls ESPCAD  single-tasked if
!        multi-tasking not requested) - adjoint

!**   Interface.
!     ----------
!        *CALL* *ESPCMAD

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.  ESPCAD  - spectral calculations for Aladin
!     ----------  

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-02-15 A. Horanyi multitasking along M
!        Modified : 99-04-21 C. Fischer cleaning and merge ESPCSM and ESPCDM
!        C. Fischer 00-06-20 change test cdconf=N or Y into S or T
!        M. Szczech 01-03-15 phasing->al15 (+ lmessp cleaning)
!        P. Smolikova 02-09-30 : interface to ETRMTOS,ETRSTOM for d4 in NH
!        A. Bogatchev 03-09-24 : introducing GFL structure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A. Bogatchev 04-10-07  removed interafce for aladin routines
!        K.Yessad     : Feb 2005: split ESPCAD into ESPCHORAD,ESPCSIAD,ESPNHSIAD
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: I3DF, IBUFLEN, INH

LOGICAL :: LLONEM

REAL(KIND=JPRB) ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPGFLG(NFLEVG,MAX(NSPEC2V,NSPEC2VF),YGFL%NUMSPFLDS)

REAL(KIND=JPRB), ALLOCATABLE :: ZSPSPDG(:,:), ZSPSVDG(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPVDAUXG(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "espchorad.intfb.h"
#include "espcsiad.intfb.h"
#include "espnhsiad.intfb.h"
#include "etrmtos.intfb.h"
#include "etrstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCMAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    CONTROL ALLOCATIONS
!              -------------------

IF (LNHDYN) THEN
  INH=1
ELSE
  INH=0
ENDIF
ALLOCATE(ZSPSPDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INH))
ALLOCATE(ZSPSVDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INH))
ALLOCATE(ZSPVDAUXG(NFLEVG,0))

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.&
   & CDCONF == 'P'.OR.CDCONF == 'S'.OR.CDCONF == 'T') THEN  

  IF (LSIDG.OR.LIMPF) THEN
    LLONEM=.TRUE.
  ELSE
    LLONEM=.FALSE.
  ENDIF

! llonem not implemented so no false illusions are permitted
  IF (LLONEM) THEN
    WRITE (NULOUT,*) 'M PER M TREATMENT NOT IMPLEMENTED FOR ',&
     & 'NPROC > 1 IN ALADIN'  
    CALL ABOR1('ESPCMAD: LLONEM IMPOSSIBLE')
  ENDIF

  IF (CDCONF == 'P') THEN

!           * FILTERING OF FULL-POS SPECTRAL FIELDS.

    WRITE (NULOUT,*) 'NO ADJOINT FULL-POS AVAILABLE'
    CALL ABOR1('ESPCMAD: NO ADJOINT POST-PROCESSING')

  ELSE

!           * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.
!       Old way :

    I3DF=4+(2*INH)
    IBUFLEN=MAX((I3DF*NFLSUR+1)*NSPEC2,(I3DF*NFLEVG+1)*NSPEC2V)

    CALL GSTATS(86,0)
    CALL ETRMTOS(SPVOR,SPDIV,SPT,SPGFL,SPSP,SPSPD,SPSVD,SPVDAUX,&
     & ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,ZSPSPDG,ZSPSVDG,&
     & ZSPVDAUXG,IBUFLEN)  
    CALL GSTATS(86,2)

    CALL GSTATS(36,0)

!       All spectral columns are done in one go
    IF (NSPEC2V > 0) THEN
      ! * Horizontal diffusion scheme:
      CALL ESPCHORAD(CDCONF,1,NSPEC2V,LLONEM,&
       & ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
      ! * Semi-implicit scheme:
      IF (LNHDYN) THEN
        CALL ESPNHSIAD(CDCONF,1,NSPEC2V,LLONEM,&
         & ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
      ELSE
        CALL ESPCSIAD(CDCONF,1,NSPEC2V,LLONEM,ZSPDIVG,ZSPTG,ZSPSPG)
      ENDIF
    ENDIF
    CALL GSTATS(36,2)

    CALL GSTATS(86,3)
    CALL ETRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,ZSPSPDG,&
     & ZSPSVDG,ZSPVDAUXG,SPVOR,SPDIV,SPT,SPGFL,SPSP,SPSPD,SPSVD,&
     & SPVDAUX,IBUFLEN)  
    CALL GSTATS(86,1)
    CALL GSTATS(36,3)

    CALL GSTATS(36,1)
  ENDIF

ELSE
  IF (CDCONF /= '0') THEN
    WRITE (NULOUT,*) 'CDCONF(9:9) = ', CDCONF
    CALL ABOR1('CONFIGURATION NOT ALLOWED: CHECK CDCONF')
  ENDIF
ENDIF

DEALLOCATE(ZSPSPDG)
DEALLOCATE(ZSPSVDG)
DEALLOCATE(ZSPVDAUXG)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCMAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCMAD
