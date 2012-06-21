SUBROUTINE SPCMAD(CDCONF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSMAX    ,NSPEC2   ,NUMP
USE YOMCT0   , ONLY : NPRTRV   ,LSIDG
USE YOMLAP   , ONLY : MYMS
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,&
            &SPGFL  ,SPSP
USE YOMMP    , ONLY : MYSETN   ,NPTRMF   ,NSPSTAF  ,NPSP     ,&
            &NSPEC2V  ,NSPEC2VF
USE YOMDYN   , ONLY : LIMPF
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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

! * DUMMY:
CHARACTER*1,INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: I3DF,  ICOUNT, IEND, IM, ISPEC2V, ISTA, ITYPE, JMLOCF

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLONEM

! * LOCAL REAL ARRAYS:
REAL_B ::  ZSPVORG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPDIVG(NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPTG  (NFLEVG,MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZSPSPG (MAX(NSPEC2V,NSPEC2VF))
REAL_B ::  ZDUMGFL(NFLEVL,NSPEC2,YGFL%NUMSPFLDS)
REAL_B ::  ZDUMGFLG(NFLEVG,MAX(NSPEC2V,NSPEC2VF),YGFL%NUMSPFLDS)
REAL_B ::  ZSPTALLG(NFLEVG,NSPEC2)

!     ------------------------------------------------------------------

INTERFACE
#include "trmtos.h"
#include "trstom.h"
#include "spcsiad.h"
#include "spchorad.h"
#include "brptob.h"
END INTERFACE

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
    I3DF=3+1
  ELSE
    ITYPE=4
    I3DF=1+1
  ENDIF

  CALL GSTATS(36,2)
  CALL GSTATS(86,0)
  CALL TRMTOS(SPVOR,SPDIV,SPT,ZDUMGFL,SPSP,&
   &ZSPVORG,ZSPDIVG,ZSPTG,ZDUMGFLG,ZSPSPG,&
   &ITYPE,LLONEM)

  CALL GSTATS(86,2)
  CALL GSTATS(36,3)
  IF (LLONEM) THEN

!   * Each zonal wave number has to be treated separately

    CALL GSTATS(1030,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JMLOCF,IM,ISTA,IEND)
    DO JMLOCF=NPTRMF(MYSETN),NPTRMF(MYSETN+1)-1
      IM=MYMS(JMLOCF)
      ISTA=NSPSTAF(IM)
      IEND=ISTA+2*(NSMAX+1-IM)-1
      IF (CDCONF /= 'P') THEN
        CALL SPCSIAD(CDCONF,IM,ISTA,IEND,LLONEM,ISPEC2V,&
         &ZSPVORG,ZSPDIVG,ZSPTG,ZSPSPG)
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
       &ZSPDIVG,ZSPTG,ZSPSPG)
    ENDIF
  ENDIF

! * Transpose spectral data back to level structure

  CALL GSTATS(36,1)
  CALL GSTATS(86,3)
  CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZDUMGFLG,ZSPSPG,&
   &SPVOR,SPDIV,SPT,ZDUMGFL,SPSP,ITYPE,&
   &LLONEM,.FALSE.)
  CALL GSTATS(86,1)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPCMAD
