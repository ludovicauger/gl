SUBROUTINE ESPCMAD(CDCONF)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   ,NFPASS
USE YOMCT0   , ONLY : LSIDG    ,LNHDYN
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPO3    ,SPSPD    ,SPSVD    ,SPSP
USE YOMMP    , ONLY : NSPEC2V  ,NSPEC2VF
USE YOMDYN   , ONLY : LIMPF
USE YOMAUX   , ONLY : SPVDAUX
USE YOMLUN   , ONLY : NULOUT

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY:
CHARACTER*1,INTENT(IN) :: CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: I3DF, IBUFLEN, INH, ISPEC2V

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLONEM


INTERFACE
#include "etrmtos.h"
#include "etrstom.h"
#include "espcad.h"
END INTERFACE

!     LOCAL:
REAL_B ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPQG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPSVG (NFLEVG,MAX(NSPEC2V,NSPEC2VF),NFPASS)
REAL_B ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPO3G (NFLEVG,MAX(NSPEC2V,NSPEC2VF))

REAL_B, ALLOCATABLE :: ZSPSPDG(:,:), ZSPSVDG(:,:)
REAL_B, ALLOCATABLE :: ZSPVDAUXG(:,:)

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

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.&
  &CDCONF == 'P'.OR.CDCONF == 'S'.OR.CDCONF == 'T') THEN

IF (LSIDG.OR.LIMPF) THEN
  LLONEM=.TRUE.
  ISPEC2V=NSPEC2VF
ELSE
  LLONEM=.FALSE.
  ISPEC2V=NSPEC2V
ENDIF

! llonem not implemented so no false illusions are permitted
  IF (LLONEM) THEN
    WRITE (NULOUT,*) 'M PER M TREATMENT NOT IMPLEMENTED FOR ',&
     &'NPROC > 1 IN ALADIN'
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
    CALL ETRMTOS(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,SPSPD,SPSVD,SPVDAUX,&
     &ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSPG,ZSPSPDG,ZSPSVDG,&
     &ZSPVDAUXG,IBUFLEN)
    CALL GSTATS(86,2)

    CALL GSTATS(36,0)

!       All spectral columns are done in one go
    IF (NSPEC2V > 0) THEN
      CALL ESPCAD(CDCONF,1,NSPEC2V,LLONEM,ISPEC2V,&
       &ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPSPG,&
       &ZSPSVG,ZSPSPDG,ZSPSVDG)
    ENDIF
    CALL GSTATS(36,2)

    CALL GSTATS(86,3)
    CALL ETRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSPG,ZSPSPDG,&
     &ZSPSVDG,ZSPVDAUXG,SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,SPSPD,SPSVD,&
     &SPVDAUX,IBUFLEN)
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

RETURN
END SUBROUTINE ESPCMAD
