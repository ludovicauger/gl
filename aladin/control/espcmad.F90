SUBROUTINE ESPCMAD(CDCONF)

!**** *ESPCMAD* - Multi-tasking interface to ESPCSIAD/ESPNHSIAD/ESPCHORAD.

!     Purpose.
!     --------
!        Multi tasking interface - adjoint

!**   Interface.
!     ----------
!        *CALL* *ESPCMAD

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------  
!      Called by ESPCHAD.
!      Calls ESPCSIAD/ESPNHSIAD/ESPCHORAD.
!            TRMTOS,TRSTOM (transposition routines).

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
!        M.Janousek   : Sep 2005: replace ETRSTOM/ETRMTOS by TRSTOM/TRMTOS
!        K. YESSAD: (Aug 2005). SI scheme in ALADIN done like in ARPEGE.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LNHDYN
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,&
 & SPGFL   ,SPSPD    ,SPSVD    ,SPNHX    ,SPSP
USE YOMMP    , ONLY : NSPEC2V  ,NSPEC2VF
USE YOMDYN   , ONLY : LIMPF
USE YOMLUN   , ONLY : NULOUT
USE YOMDYNA  , ONLY : NVDVAR   ,LGWADV
USE YOM_YGFL , ONLY : YGFL

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: INH , INHX
INTEGER(KIND=JPIM) :: IM

LOGICAL :: LLESIDG
LOGICAL :: LLONEM

REAL(KIND=JPRB) ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF))
REAL(KIND=JPRB) ::  ZSPGFLG(NFLEVG,MAX(NSPEC2V,NSPEC2VF),MAX(1,YGFL%NUMSPFLDS))

REAL(KIND=JPRB), ALLOCATABLE :: ZSPSPDG(:,:), ZSPSVDG(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPNHXG(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "espchorad.intfb.h"
#include "espcsiad.intfb.h"
#include "espnhsiad.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCMAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    CONTROL ALLOCATIONS
!              -------------------

IF (LNHDYN) THEN
  INH=1
  IF (NVDVAR == 4 .AND. .NOT.LGWADV) THEN
    INHX=1
  ELSE
    INHX=0
  ENDIF
ELSE
  INH=0
  INHX=0
ENDIF
ALLOCATE(ZSPSPDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INH))
ALLOCATE(ZSPSVDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INH))
ALLOCATE(ZSPNHXG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INHX))

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

! future LESIDG: like LSIDG but for ALADIN in the case where:
!  - large domain where the variations of the mapping factor M are large.
!  - type of projections where M is quasi constant on a latitude and
!    M can be written as a low order polynomial of mu=sin(latitude).
LLESIDG=.FALSE.
                                                                                
IF (LLESIDG.OR.LIMPF) THEN
  LLONEM=.TRUE.
ELSE
  LLONEM=.FALSE.
ENDIF

IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.&
   & CDCONF == 'P'.OR.CDCONF == 'S'.OR.CDCONF == 'T') THEN  

  IF (LLONEM) THEN
    ! llonem not implemented so no false illusions are permitted
    WRITE (NULOUT,*) 'M PER M TREATMENT NOT IMPLEMENTED FOR ',&
     & 'NPROC > 1  IN ALADIN'
    CALL ABOR1('ESPCMAD: LLONEM=.T. IMPOSSIBLE')
  ELSE
    ! dummy argument KM not used in ESPCSIAD and ESPNHSIAD.
    IM=-999
  ENDIF

  IF (CDCONF == 'P') THEN

    !       * FILTERING OF FULL-POS SPECTRAL FIELDS.

    WRITE (NULOUT,*) 'NO ADJOINT FULL-POS AVAILABLE'
    CALL ABOR1('ESPCMAD: NO ADJOINT POST-PROCESSING')

  ELSE

    !       * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.
    !   Old way :

    CALL GSTATS(86,0)

    ! ky: this call to TRMTOS has to be moved later between ESPCSIAD/ESPNHSIAD
    !     and ESPCHORAD to be consistent with what is done in SPCMAD.
    IF (YGFL%NUMSPFLDS > 0) THEN
      CALL TRMTOS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,&
       & PSPSPD=SPSPD,PSPSVD=SPSVD,PSPSNHX=SPNHX,&
       & PSPGFL=SPGFL,PSPSP=SPSP,&
       & PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,&
       & PSPSPDG=ZSPSPDG,PSPSVDG=ZSPSVDG,PSPSNHXG=ZSPNHXG,&
       & PSPGFLG=ZSPGFLG,PSPSPG=ZSPSPG)
    ELSE
      CALL TRMTOS(PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,&
       & PSPSPD=SPSPD,PSPSVD=SPSVD,PSPSNHX=SPNHX,&
       & PSPSP=SPSP,&
       & PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,&
       & PSPSPDG=ZSPSPDG,PSPSVDG=ZSPSVDG,PSPSNHXG=ZSPNHXG,&
       & PSPSPG=ZSPSPG)
    ENDIF

    CALL GSTATS(86,2)

    CALL GSTATS(36,0)

    !   All spectral columns are done in one go
    IF (NSPEC2V > 0) THEN
      ! * Horizontal diffusion scheme:
      CALL ESPCHORAD(CDCONF,1,NSPEC2V,LLONEM,&
       & ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
      ! * Semi-implicit scheme:
      IF (LNHDYN) THEN
        CALL ESPNHSIAD(CDCONF,IM,1,NSPEC2V,LLONEM,&
         & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
      ELSE
        CALL ESPCSIAD(CDCONF,IM,1,NSPEC2V,LLONEM,ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG)
      ENDIF
    ENDIF
    CALL GSTATS(36,2)

    CALL GSTATS(86,3)

    IF (YGFL%NUMSPFLDS > 0) THEN
      CALL TRSTOM(PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,&
       & PSPSPDG=ZSPSPDG,PSPSVDG=ZSPSVDG,PSPSNHXG=ZSPNHXG,&
       & PSPGFLG=ZSPGFLG,PSPSPG=ZSPSPG,&
       & PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,&
       & PSPSPD=SPSPD,PSPSVD=SPSVD,PSPSNHX=SPNHX,&
       & PSPGFL=SPGFL,PSPSP=SPSP)
    ELSE
      CALL TRSTOM(PSPVORG=ZSPVORG,PSPDIVG=ZSPDIVG,PSPTG=ZSPTG,&
       & PSPSPDG=ZSPSPDG,PSPSVDG=ZSPSVDG,PSPSNHXG=ZSPNHXG,&
       & PSPSPG=ZSPSPG,&
       & PSPVOR=SPVOR,PSPDIV=SPDIV,PSPT=SPT,&
       & PSPSPD=SPSPD,PSPSVD=SPSVD,PSPSNHX=SPNHX,&
       & PSPSP=SPSP)
    ENDIF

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
DEALLOCATE(ZSPNHXG)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCMAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCMAD
