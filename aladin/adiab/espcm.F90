SUBROUTINE ESPCM(CDCONF)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   
USE YOMCT0   , ONLY : LNHDYN
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSPD    ,SPSVD    , &
 & SPSP    ,SPGFL
USE YOMMP    , ONLY : NSPEC2V  ,NSPEC2VF
USE YOMDYN   , ONLY : LSIDG    ,LIMPF
USE YOMLUN   , ONLY : NULOUT
USE YOMAUX   , ONLY : LVDAUX   ,SPVDAUX
USE YOM_YGFL , ONLY : YGFL

#ifdef DOC

!**** *ESPCM* - Multi tasking interface to ESPC

!     Purpose.
!     --------
!        Multi tasking interface (also calls ESPC single-tasked if
!        multi-tasking not requested).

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
!       retained in Aladin (this split is due to B-level data distribution:
!       nflevg in SPCSI; nflevl in spchor).
!       Therefore, ESPCM calls the sole ESPC routine, which performs all
!       spectral computations (semi-implicit, hor. diffusion etc...) and
!       only A-level parallelization is active.

!       The reader of this routine has to be aware that ESPCM calls the
!       spectral computations by packets of m's in DM mode (one call per
!       proc) and m by m in SM (basically NMSMAX calls in monotask).
!       Also, the option LLONEM was not implemented so far (april 99).

!     Externals.
!     ----------
!       Called by ESPCH.
!       Calls ESPOS,ESPC.
!             ETRMTOS,ETRSTOM (transposition routines)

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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: I3DF, IBUFLEN, INH, IVDAUX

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
#include "espchor.intfb.h"
#include "espcsi.intfb.h"
#include "espnhsi.intfb.h"
#include "espos.intfb.h"
#include "etrmtos.intfb.h"
#include "etrstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       0.    CONTROL ALLOCATIONS
!              -------------------

IF (LNHDYN) THEN
  INH=1
ELSE
  INH=0
ENDIF
IF (LVDAUX) THEN
  IVDAUX=1
ELSE
  IVDAUX=0
ENDIF
ALLOCATE(ZSPSPDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INH))
ALLOCATE(ZSPSVDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*INH))
ALLOCATE(ZSPVDAUXG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*IVDAUX))

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

IF (LSIDG.OR.LIMPF) THEN
  LLONEM=.TRUE.
ELSE
  LLONEM=.FALSE.
ENDIF

IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.&
   & CDCONF == 'P'.OR.CDCONF == 'S'.OR.CDCONF == 'T') THEN  

! llonem not implemented so no false illusions are permitted
  IF (LLONEM) THEN
    WRITE (NULOUT,*) 'M PER M TREATMENT NOT IMPLEMENTED FOR ',&
     & 'NPROC > 1  IN ALADIN'  
    CALL ABOR1('ESPCM: LLONEM=.T. IMPOSSIBLE')
  ENDIF

  IF (CDCONF == 'P') THEN

!           * FILTERING OF FULL-POS SPECTRAL FIELDS.

    CALL ESPOS

  ELSE

!           * SEMI-IMPLICIT SCMEME AND TRANSPOSITIONS.
!       Old way :

    I3DF=4+(2*INH)+IVDAUX
    IBUFLEN=MAX((I3DF*NFLSUR+1)*NSPEC2,(I3DF*NFLEVG+1)*NSPEC2V)
    CALL GSTATS(54,0)
    CALL ETRMTOS(SPVOR,SPDIV,SPT,SPGFL,SPSP,SPSPD,SPSVD,SPVDAUX,&
     & ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,ZSPSPDG,ZSPSVDG,&
     & ZSPVDAUXG,IBUFLEN)  
    CALL GSTATS(54,2)

    CALL GSTATS(9,0)

!       All spectral columns are done in one go
    IF (NSPEC2V > 0) THEN
      ! * SI scheme:
      IF (LNHDYN) THEN
        CALL ESPNHSI(CDCONF,1,NSPEC2V,LLONEM,&
         & ZSPDIVG,ZSPTG,ZSPSPG,ZSPSPDG,ZSPSVDG,ZSPVDAUXG)  
      ELSE
        CALL ESPCSI(CDCONF,1,NSPEC2V,LLONEM,ZSPDIVG,ZSPTG,ZSPSPG)  
      ENDIF
      ! * Horizontal diffusion scheme:
      CALL ESPCHOR(CDCONF,1,NSPEC2V,LLONEM,&
       & ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,ZSPSPDG,ZSPSVDG,ZSPVDAUXG)  
    ENDIF
    CALL GSTATS(9,2)

    CALL GSTATS(54,3)
    CALL ETRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSPG,ZSPSPDG,&
     & ZSPSVDG,ZSPVDAUXG,SPVOR,SPDIV,SPT,SPGFL,SPSP,SPSPD,SPSVD,&
     & SPVDAUX,IBUFLEN)  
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
DEALLOCATE(ZSPVDAUXG)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCM',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCM
