SUBROUTINE FPINIPHY(KINDEF)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSVX2
USE YOMCT0   , ONLY : LFPOS
USE YOMLUN   , ONLY : NULERR
USE PTRGP0   , ONLY : MTSLNU0  ,MQLINU0  ,MFSNNU0  ,MTRENU0  ,MWRENU0 ,MCANRI0
USE PTRGPD   , ONLY : MVFZ0F   ,MVFALBF  ,MVFEMISF ,MVFGETRL ,&
            &MVFITM   ,MVFVEG   ,MVFVRLAN ,MVFVRLDI ,MVPTPC   ,&
            &MVXWSC   ,MVVIVEG  ,MVVRSMIN ,MVVARG   ,MVVSAB   ,&
            &MVVD2    ,MVVLAI   ,MVVZ0H   ,MVFZ0RLF ,&
            &MVFALBSF ,MVVHV    ,MVVALS   ,MVVALV
USE YOMAFN   , ONLY : CNLSM    ,CNST     ,CNDST    ,CNSSW    ,&
            &CNDSW    ,CNCSSW   ,CNCDSW   ,CNSD     ,CNSR     ,&
            &CNAL     ,CNEMIS   ,CNSDOG   ,CNVEG    ,CNACOT   ,&
            &CNDPAT   ,CNIVEG   ,CNRSMIN  ,CNARG    ,CNSAB    ,&
            &CND2     ,CNLAI    ,CNZ0H    ,CNALSN   ,CNSNDE   ,&
            &CNBSR    ,CNBAAL   ,CNHV     ,CNIC     ,CNFDSW   ,&
            &CNPSRHU  ,CNPADOU  ,CNPADOV  ,CNPCAAG  ,CNPCAPG  ,&
            &CNFSSW   ,CNBV     ,CNALS    ,CNALV
USE YOMFPC   , ONLY : CFPPHY   ,NFPPHY
USE YOMPHY   , ONLY : LSNV     ,LSOLV    ,LFGEL    ,LVGSN
USE YOMDPHY  , ONLY : NVSG     ,NVSO     ,NVRS     ,NVCAN     ,NVXTR2

#ifdef DOC

!**** *FPINIPHY*  - CONTROL POST-PROCESSING ON PHYSICAL FIELDS

!     PURPOSE.
!     --------
!        CONTROL THAT THE POINTERS OF PHYSICAL FIELDS TO POST-PROCESS ARE
!        DEFINED.

!**   INTERFACE.
!     ----------
!       *CALL* *FPINIPHY*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KINDEF : value of undefined pointers.

!        IMPLICIT ARGUMENTS
!        --------------------
!        PTRGP0
!        PTRGPD

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 96-02-07 R. El Khatib (ISBA Fields in FULL-POS)
!        Modified : 99-03-15 D. Giard (superficial frozen water)
!        Modified : 99-05-06 D.Dent       (allow budget values)
!        Modified : 00-03-28 R. El Khatib (surf. rel. moisture, anysotropy 
!                   momentum, RMS of geopotential)
!        Modified : 00-10-25 D. Giard (Albedos for bare ground & vegetation)
!        R. El Khatib : 01-08-07 Pruning options
!        Modified : 02-09-04 E. Bazile (new snow scheme LVGSN)
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KINDEF


CHARACTER CLMARK*39

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, JFLD

!     ------------------------------------------------------------------

!*       1. CONTROL VALUE OF ANY REQUIRED POINTER
!           -------------------------------------

IERR=0
DO JFLD=1,NFPPHY
  IF(  (CFPPHY(JFLD) == CNBV)) CYCLE
  IF(  (CFPPHY(JFLD) == CNLSM  .AND.MVFITM   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNST   .AND.MTRENU0  == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNDST  .AND.MTSLNU0  == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNSSW  .AND.MWRENU0  == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNSD   .AND.MFSNNU0  == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNDSW  .AND.MQLINU0  == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNCSSW .AND.MVXWSC   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNCDSW .AND.MVPTPC   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNSR   .AND.MVFZ0F   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNAL   .AND.MVFALBF  == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNEMIS .AND.MVFEMISF == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNSDOG .AND.MVFGETRL == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNVEG  .AND.MVFVEG   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNACOT .AND.MVFVRLAN == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNDPAT .AND.MVFVRLDI == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNIVEG .AND.MVVIVEG  == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNRSMIN.AND.MVVRSMIN == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNARG  .AND.MVVARG   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNSAB  .AND.MVVSAB   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CND2   .AND.MVVD2    == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNLAI  .AND.MVVLAI   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNZ0H  .AND.MVVZ0H   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNHV   .AND.MVVHV    == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNBSR  .AND.MVFZ0RLF == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNBAAL .AND.MVFALBSF == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNALS  .AND.MVVALS   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNALV  .AND.MVVALV   == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNPADOU.AND.&
   &(MVFVRLAN == KINDEF .OR. MVFVRLDI == KINDEF .OR. MVFGETRL == KINDEF))&
   &.OR.(CFPPHY(JFLD) == CNPADOV.AND.&
   &(MVFVRLAN == KINDEF .OR. MVFVRLDI == KINDEF .OR. MVFGETRL == KINDEF))&
   &.OR.(CFPPHY(JFLD) == CNPSRHU.AND.MWRENU0 == KINDEF)&
   &.OR.(CFPPHY(JFLD) == CNPCAPG.AND.MCANRI0 == KINDEF.AND.NVCAN<1)&
   &.OR.(CFPPHY(JFLD) == CNPCAAG.AND.MCANRI0 == KINDEF.AND.NVCAN<2)&
   &.OR.(CFPPHY(JFLD) == CNALSN .AND.&
   &(.NOT.((LSNV.OR.LVGSN) .AND.NVSG >= 3)))&
   &.OR.(CFPPHY(JFLD) == CNSNDE .AND.&
   &(.NOT.((LSNV.OR.LVGSN) .AND.NVSG >= 3)))&
   &.OR.(CFPPHY(JFLD) == CNIC   .AND.&
   &(.NOT.(LSOLV.AND.NVRS >= 3)))&
   &.OR.(CFPPHY(JFLD) == CNFDSW .AND.&
   &(.NOT.(LSOLV.AND.LFGEL.AND.NVSO >= 3)))&
   &.OR.(CFPPHY(JFLD) == CNFSSW .AND.&
   &(.NOT.(LSOLV.AND.LFGEL.AND.NVRS >= 4)))&
   &) THEN
    IERR=IERR+1
    CLMARK=CFPPHY(JFLD)//' IS UNDEFINED !'
    WRITE(NULERR,*) CLMARK
  ENDIF
ENDDO
IF (IERR > 0) CALL ABOR1('FPINIPHY: ABOR1 CALLED')

IF (JPOSVX2 < NVXTR2 .AND. LFPOS) THEN
  CALL ABOR1('FPINIPHY : JPOSVX2 SMALLER THAN NVXTR2 !')
ENDIF

RETURN
END SUBROUTINE FPINIPHY
