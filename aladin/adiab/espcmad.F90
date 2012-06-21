SUBROUTINE ESPCMAD(CDCONF)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,&
            &NSPEC2   ,NUMP     ,NFPASS   ,NFD2D    ,LSPT     ,&
            &LSPQ
USE YOMCT0   , ONLY : NMESSP   ,LSIDG    ,LMESSP   ,LNHDYN
USE YOMMUL   , ONLY : M
USE YOMLAP   , ONLY : MYMS
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPSPD    ,SPSVD    ,SPSV     ,SPSP
USE YOMMP    , ONLY : NSPEC2V  ,NSPEC2VF
USE YOMDYN   , ONLY : LIMPF
USE YOMLUN   , ONLY : NULOUT
USE YEMLAP   , ONLY : NCPL4M   ,NESM0G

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
!     ----------  INCINT  - increment integer under lock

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT




!     DUMMY:
CHARACTER*1,INTENT(IN) :: CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: I3DF, IBUFLEN, ICOUNT, IEND, ILEN, IM, INH, ISPEC2V, ISTA

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLONEM


INTERFACE
#include "etrmtos.h"
#include "etrstom.h"
#include "espcad.h"
END INTERFACE

!     LOCAL:
REAL_B ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP)
REAL_B ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP)
REAL_B ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP)
REAL_B ::  ZSPQG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP)
REAL_B ::  ZSPSVG (NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP,NFPASS)
REAL_B ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF)*NMESSP)

REAL_B, ALLOCATABLE :: ZSPSPDG(:,:), ZSPSVDG(:,:)

REAL_B ::  ZSPVORM(NFLEVG,NSPEC2), ZSPDIVM(NFLEVG,NSPEC2)
REAL_B ::  ZSPTM(NFLEVG,NSPEC2)
REAL_B ::  ZSPQM(NFLEVG,NSPEC2), ZSPSPM(NSPEC2)
REAL_B ::  ZSPSVM(NFLEVG,NSPEC2,NFPASS)
REAL_B, ALLOCATABLE :: ZSPSPDM(:,:), ZSPSVDM(:,:)

!     ------------------------------------------------------------------

!*       0.    CONTROL ALLOCATIONS
!              -------------------

IF (LNHDYN) THEN
  INH=1
ELSE
  INH=0
ENDIF
ALLOCATE(ZSPSPDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP*INH))
ALLOCATE(ZSPSVDG(NFLEVG,MAX(NSPEC2V,NSPEC2VF)*NMESSP*INH))
ALLOCATE(ZSPSPDM(NFLEVG,NSPEC2*INH))
ALLOCATE(ZSPSVDM(NFLEVG,NSPEC2*INH))

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

IF(CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.&
  &CDCONF == 'P'.OR.CDCONF == 'S'.OR.CDCONF == 'T') THEN

  IF (.NOT.LMESSP.OR.(LMESSP.AND.(LSIDG.OR.LIMPF))) THEN
    LLONEM=.TRUE.
    ISPEC2V=NSPEC2VF
  ELSE
    LLONEM=.FALSE.
    ISPEC2V=NSPEC2V
  ENDIF

! llonem not implemented so no false illusions are permitted
  IF (LLONEM.AND.LMESSP) THEN
    WRITE (NULOUT,*) 'M PER M TREATMENT NOT IMPLEMENTED FOR ',&
     &'LMESSP IN ALADIN'
    CALL ABOR1('ESPCMAD: LLONEM AND LMESSP IMPOSSIBLE')
  ENDIF

  IF (LMESSP) THEN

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
      CALL ETRMTOS(SPVOR,SPDIV,SPT,SPQ,SPSP,SPSPD,SPSVD,&
       &ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPSPG,ZSPSPDG,ZSPSVDG,IBUFLEN)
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
      CALL ETRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPSPG,ZSPSPDG,&
       &ZSPSVDG,SPVOR,SPDIV,SPT,SPQ,SPSP,SPSPD,SPSVD,IBUFLEN)
      CALL GSTATS(86,1)
      CALL GSTATS(36,3)

      CALL GSTATS(36,1)
    ENDIF

  ELSE

    DO
      ICOUNT=INCINT(M,1)
      IF(ICOUNT > NUMP) EXIT
      IM=MYMS(ICOUNT)
      ISTA=NESM0G(IM)
      IEND=ISTA+NCPL4M(IM)-1
      ILEN=IEND-ISTA+1
      IF (CDCONF == 'P') THEN
        WRITE (NULOUT,*) 'NO ADJOINT FULL-POS AVAILABLE'
        CALL ABOR1('ESPCMAD: NO ADJOINT POST-PROCESSING')
      ELSE
        ZSPVORM(:,ISTA:IEND)=SPVOR(:,ISTA:IEND)
        ZSPDIVM(:,ISTA:IEND)=SPDIV(:,ISTA:IEND)
        IF (LSPT) THEN
          ZSPTM(:,ISTA:IEND)=SPT(:,ISTA:IEND)
        ENDIF
        IF (LSPQ) THEN
          ZSPQM(:,ISTA:IEND)=SPQ(:,ISTA:IEND)
        ENDIF
        IF (NFD2D > 0) THEN
          ZSPSPM(ISTA:IEND)=SPSP(ISTA:IEND)
        ENDIF
        IF (NFPASS > 0) THEN
          ZSPSVM(:,ISTA:IEND,:)=SPSV(:,ISTA:IEND,:)
        ENDIF
        IF (LNHDYN) THEN
          ZSPSPDM(:,ISTA:IEND)=SPSPD(:,ISTA:IEND)
          ZSPSVDM(:,ISTA:IEND)=SPSVD(:,ISTA:IEND)
        ENDIF
        CALL ESPCAD(CDCONF,ISTA,IEND,LLONEM,NSPEC2,&
         &ZSPVORM(1,ISTA),ZSPDIVM(1,ISTA),ZSPTM(1,ISTA),&
         &ZSPQM(1,ISTA),ZSPSPM(ISTA),&
         &ZSPSVM(1,ISTA,1),ZSPSPDM(1,ISTA),ZSPSVDM(1,ISTA))
        SPVOR(:,ISTA:IEND)=ZSPVORM(:,ISTA:IEND)
        SPDIV(:,ISTA:IEND)=ZSPDIVM(:,ISTA:IEND)
        IF (LSPT) THEN
          SPT(:,ISTA:IEND)=ZSPTM(:,ISTA:IEND)
        ENDIF
        IF (LSPQ) THEN
          SPQ(:,ISTA:IEND)=ZSPQM(:,ISTA:IEND)
        ENDIF
        IF (NFD2D > 0) THEN
          SPSP(ISTA:IEND)=ZSPSPM(ISTA:IEND)
        ENDIF
        IF (NFPASS > 0) THEN
          SPSV(:,ISTA:IEND,:)=ZSPSVM(:,ISTA:IEND,:)
        ENDIF
        IF (LNHDYN) THEN
          SPSPD(:,ISTA:IEND)=ZSPSPDM(:,ISTA:IEND)
          SPSVD(:,ISTA:IEND)=ZSPSVDM(:,ISTA:IEND)
        ENDIF
      ENDIF
    ENDDO

  ENDIF

ELSE
  IF (CDCONF /= '0') THEN
    WRITE (NULOUT,*) 'CDCONF(9:9) = ', CDCONF
    CALL ABOR1('CONFIGURATION NOT ALLOWED: CHECK CDCONF')
  ENDIF
ENDIF

DEALLOCATE(ZSPSPDG)
DEALLOCATE(ZSPSVDG)
DEALLOCATE(ZSPSPDM)
DEALLOCATE(ZSPSVDM)
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPCMAD
