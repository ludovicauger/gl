SUBROUTINE BALSTPVINV

!     PURPOSE.
!     --------
!     Compute balanced vorticity from standard model variables.

!
!     Author : M.Cullen ECMWF Mar 01
!     -------

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY :  MYSETN   ,NPTRMF   ,NSPSTAF       ,&
            &NSPEC2VF
USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR  ,NSMAX   ,NSPEC2  ,LSPO3, LSPQ
USE YOMLAP   , ONLY :  MYMS
USE YOMSP    , ONLY : SPVOR, SPDIV  ,SPT  ,SPQ ,SPO3   ,SPSP
USE YOMDYN   , ONLY : LIMPF

IMPLICIT NONE

INTERFACE
#include "trmtos.h"
#include "trstom.h"
#include "balstatpvinv.h"
END INTERFACE

! Arrays for transposed data
REAL_B ::  ZSPVORG(NFLEVG,NSPEC2VF)
REAL_B ::  ZSPTG  (NFLEVG,NSPEC2VF)
REAL_B ::  ZSPSPG (NSPEC2VF)
REAL_B ::  ZDUM(NFLEVG,NSPEC2)
REAL_B ::  ZDUMG(NFLEVG,NSPEC2VF)

! Local integers
INTEGER_M :: JM, KSTA, KEND, ITYPE
INTEGER_M :: JMLOCF, KSPEC2V

!     ------------------------------------------------------------------
 
IF (.NOT.LIMPF) CALL ABOR1('PV TRANSFORM NOT VALID FOR LIMPF=.FALSE.')

!     1.    Transpose data to vertical columns
!           ----------------------------------

ITYPE=1

! Assume each zonal wavenumber has to be treated separately

KSPEC2V=NSPEC2VF

CALL TRMTOS(SPVOR,ZDUM,SPT,ZDUM,ZDUM,SPSP,&
 &ZSPVORG,ZDUMG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
 &ITYPE,.TRUE.)

!        loop over zonal wavenumber       

DO JMLOCF=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
  JM=MYMS(JMLOCF)
  KSTA=NSPSTAF(JM)
  KEND=KSTA+2*(NSMAX+1-JM)-1
  CALL BALSTATPVINV(JM,KSTA,KEND,ZSPVORG,ZSPTG,ZSPSPG)
ENDDO


!     3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(ZSPVORG,ZDUMG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
 &SPVOR,ZDUM,SPT,ZDUM,ZDUM,SPSP,ITYPE,&
 &.TRUE.,.TRUE.)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE BALSTPVINV
