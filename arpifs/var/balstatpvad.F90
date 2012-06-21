SUBROUTINE BALSTATPVAD

!     Purpose.
!     --------
!     compute gradients with respect to balanced vorticity (z), 
!     unbalanced temperature and surface pressure, unbalanced div
!     optionally moisture, ozone from unbalanced parts, balanced vorticity and 
!     vertical motion from gradients with respect to vorticity, divergence,
!     temperature and surface pressure
!     Adjoint of balstatpv

!     Input :
!     -----
!        spvor,spdiv,spt,spsp,spq,spo3   gradients with respect to basic fields

!     Output :   gradients with respect to
!        spvor             balanced vorticity, 
!        spt               unbalanced temperature
!        spsp              unbalanced ps
!        spq               unbalanced q 
!        spo3              unbalanced o3 

!       Author : M.Cullen ECMWF Mar 01
!       ------

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETN   ,NPTRMF   ,NSPSTAF       ,&
            &NSPEC2VF  
USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR  ,NSMAX   ,NSPEC2  ,LSPO3, LSPQ
USE YOMLAP   , ONLY :  MYMS
USE YOMSP    , ONLY : SPVOR, SPDIV  ,SPT  ,SPQ ,SPO3   ,SPSP
USE YOMDYN   , ONLY : LIMPF

IMPLICIT NONE

INTERFACE
#include "trmtos.h"
#include "trstom.h"
#include "balstcalcpvad.h"
END INTERFACE

! Arrays for transposed data
REAL_B ::  ZSPVORG(NFLEVG,NSPEC2VF)
REAL_B ::  ZSPDIVG(NFLEVG,NSPEC2VF)
REAL_B ::  ZSPTG  (NFLEVG,NSPEC2VF)
REAL_B ::  ZSPQG  (NFLEVG,NSPEC2VF)
REAL_B ::  ZSPO3G  (NFLEVG,NSPEC2VF)
REAL_B ::  ZSPSPG (NSPEC2VF)
REAL_B ::  ZDUM(NFLEVG,NSPEC2)
REAL_B ::  ZDUMG(NFLEVG,NSPEC2VF)
! Local integers
INTEGER_M :: JM, KSTA, KEND, ITYPE
INTEGER_M :: JMLOCF,    KSPEC2V

!     ------------------------------------------------------------------

  
IF (.NOT.LIMPF) CALL ABOR1('PV TRANSFORM NOT VALID FOR LIMPF=.FALSE.')

!     1.    Transpose data to vertical columns
!           ----------------------------------

ITYPE=1
! Assume each zonal wavenumber has to be treated separately
KSPEC2V=NSPEC2VF

IF (LSPO3.AND.LSPQ) THEN

  CALL TRMTOS(SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,&
   &ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSPG,&
   &ITYPE,.TRUE.)

ELSEIF (LSPO3) THEN

  CALL TRMTOS(SPVOR,SPDIV,SPT,ZDUM,SPO3,SPSP,&
   &ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZSPO3G,ZSPSPG,&
   &ITYPE,.TRUE.)

ELSEIF (LSPQ) THEN

  CALL TRMTOS(SPVOR,SPDIV,SPT,SPQ,ZDUM,SPSP,&
   &ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZDUMG,ZSPSPG,&
   &ITYPE,.TRUE.)

ELSE

  CALL TRMTOS(SPVOR,SPDIV,SPT,ZDUM,ZDUM,SPSP,&
   &ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
   &ITYPE,.TRUE.)


ENDIF

!        loop over zonal wavenumber       

DO JMLOCF=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
  JM=MYMS(JMLOCF)
  KSTA=NSPSTAF(JM)
  KEND=KSTA+2*(NSMAX+1-JM)-1
  CALL BALSTCALCPVAD(JM,KSTA,KEND,KSPEC2V,ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,&
   & ZSPO3G,ZSPSPG)
ENDDO

     

 
!     3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

IF (LSPO3.AND.LSPQ) THEN
  CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZSPO3G,ZSPSPG,&
   &SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,ITYPE,&
   &.TRUE.,.TRUE.)
ELSEIF (LSPO3) THEN
  CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZSPO3G,ZSPSPG,&
   &SPVOR,SPDIV,SPT,ZDUM,SPO3,SPSP,ITYPE,&
   &.TRUE.,.TRUE.)
ELSEIF (LSPQ) THEN
  CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPQG,ZDUMG,ZSPSPG,&
   &SPVOR,SPDIV,SPT,SPQ,ZDUM,SPSP,ITYPE,&
   &.TRUE.,.TRUE.)
ELSE
  CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
   &SPVOR,SPDIV,SPT,ZDUM,ZDUM,SPSP,ITYPE,&
   &.TRUE.,.TRUE.)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE BALSTATPVAD
