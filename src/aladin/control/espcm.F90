SUBROUTINE ESPCM(CDCONF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LNHDYN   ,LSITRIC
USE YOMDIM   , ONLY : NFLEVG
USE YOMDYNA  , ONLY : LNH_PDVD ,LNH_GEOGW,LNHX
USE YOMDYN   , ONLY : LIMPF
USE YOMMP    , ONLY : NSPEC2V  ,NSPEC2VF
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSPD    ,SPSVD    , &
 & SPNHX     ,SPSP    ,SPGFL
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL

!**** *ESPCM* - Multi tasking interface to ESPCSI/ESPNHSI/ESPCHOR

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ESPCM(CDCONF)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!          See #include below.

!     Method.
!     -------
!       Originally, ESPCM is the Aladin duplicate of SPCM (Arpege/IFS).
!       Thanks to the complete lack of anything like the start of a specific
!       documentation, there is no true historical traceback available.
!       At the date of this comment (cf - 13/04/99), it can be said that
!       the routine should still follow rather closely its Arpege counterpart
!       but the Arpege choice to split SPC into SPCSI and SPCHOR was not
!       retained in early times in Aladin (this split is due to B-level data
!       distribution: nflevg in SPCSI; nflevl in spchor).
!       Since AL29T3 (spring 2005) the splitting into ESPCSI/ESPNHSI/ESPCHOR
!       has been implemented.

!       The reader of this routine has to be aware that ESPCM calls the
!       spectral computations by packets of m's in DM mode (one call per
!       proc).
!       Also, the option LLONEM was not implemented so far (april 99).
!       The option LLONEM=T (currently not yet coded) should be required
!       for the future option LESIDG (counterpart of the LSIDG option of
!       ARPEGE). It should be required also for the options LIMPF or LSITRIC
!       (currently not available in ALADIN).

!     Externals.
!     ----------
!       Called by ESPCH.
!       Calls SPOS,ESPCSI, ESPNHSI, ESPCHOR.
!             TRMTOS,TRSTOM (transposition routines)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     Author.
!     -------
!        Unknown   * ALADIN project *

!     Modifications.
!     --------------
!        Original : 87-11-24 (routine SPCM in Arpege/IFS)
!        Modified by K. YESSAD (JAN 1994): multitasking on zonal wave number.
!        Modified by R. El Khatib (94-04-06) Full-POS implementation
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        L. Isaksen : 96-12-12 Merge Message Passing and SH-memory
!        K. YESSAD: 97-06-09 A-level parallelisation of FULL-POS spectral fit
!                            (plug SPOS if DM).
!        R. El Khatib : 98-01-13 (plug ESPOS if DM).
!        Phasing by M. Zitouni (98-12-10) : Remove MYSETB,NPTRMF,NSPSTAF and
!                   NPSP because they are not used
!        C. Fischer: 99-04-13 cleaning and merge ESPCSM and ESPCDM
!        C. Fischer: 00-06-20 change cdconf=N or Y to S or T
!        M. Szczech: 01-03-12 phasing->al15 (+ no more lmessp)
!        M. Szczech: 01-03-16 thermodynamical ozone
!        R. El Khatib : 01-12-06 Cleaning sm variables
!        P. Smolikova 02-09-30 : variable d4 in NH
!        R. El Khatib : 03-04-17 Harmonization espos/spos
!        A. Bogatchev : 03-05-01 B-level - no modification
!        A. Bogatchev : 03-09-24 Introducing GFL structure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   07-Oct-2004 removed "INTERFACE END INTEFACE" 
!                                  for aladin routines
!        K.Yessad     : Feb 2005: split ESPC into ESPCHOR,ESPCSI,ESPNHSI
!        M.Janousek   : Sep 2005: replacement of ETRMTOS/ETRSTOM by TRMTOS/TRSTOM
!        K. YESSAD: (Aug 2005). SI scheme in ALADIN done like in ARPEGE.
!        F. Taillefer : Apr 2006: replacement of ESPOS by SPOS
!        03-Dec-2007 K. Yessad     Phi-gw NH model.
!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: INH, INHX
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
#include "espchor.intfb.h"
#include "espcsi.intfb.h"
#include "espnhsi.intfb.h"
#include "espnhsi_geogw.intfb.h"
#include "spos.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    CONTROL ALLOCATIONS
!              -------------------

IF (LNHDYN) THEN
  INH=1
  IF(LNHX) THEN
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

IF (LLESIDG.OR.LIMPF.OR.LSITRIC) THEN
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
    CALL ABOR1('ESPCM: LLONEM=.T. IMPOSSIBLE')
  ELSE
    ! dummy argument KM not used in ESPCSI and ESPNHSI.
    IM=-999
  ENDIF

  IF (CDCONF == 'P') THEN

    !       * FILTERING OF FULL-POS SPECTRAL FIELDS.

    CALL SPOS

  ELSE

    !       * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.
    !   Old way :

    CALL GSTATS(54,0)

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

    CALL GSTATS(54,2)

    CALL GSTATS(9,0)

    !   All spectral columns are done in one go
    IF (NSPEC2V > 0) THEN
      ! * SI scheme:
      IF (LNHDYN) THEN
        IF (LNH_PDVD) THEN
          CALL ESPNHSI(CDCONF,IM,1,NSPEC2V,LLONEM,&  
           & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
        ELSEIF (LNH_GEOGW) THEN
          CALL ESPNHSI_GEOGW(CDCONF,IM,1,NSPEC2V,LLONEM,&  
           & ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG)  
        ENDIF
      ELSE
        CALL ESPCSI(CDCONF,IM,1,NSPEC2V,LLONEM,ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG)  
      ENDIF
      ! * Horizontal diffusion scheme:
      CALL ESPCHOR(CDCONF,1,NSPEC2V,LLONEM,&
       & ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,ZSPSPDG,ZSPSVDG,ZSPNHXG)  
    ENDIF
    CALL GSTATS(9,2)

    CALL GSTATS(54,3)

    ! ky: this call to TRSTOM has to be moved later between ESPCSI/ESPNHSI
    !     and ESPCHOR to be consistent with what is done in SPCM.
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

    CALL GSTATS(54,1)
    CALL GSTATS(9,3)

    CALL GSTATS(9,1)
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

IF (LHOOK) CALL DR_HOOK('ESPCM',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCM
