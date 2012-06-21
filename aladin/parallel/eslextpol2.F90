SUBROUTINE ESLEXTPOL2(KASLB1,KFLDSLB1,PB1A)
!****----------------------------------------------------------------------
!**** *ESLEXTPOL2* - Semi-Lagrangian communication: Special Bound. treatment
!****                s-L on demand version
!****----------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *ESLEXTPOL1

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!        Extends ends of rows to the extra columns for interpolation
!        Treats the semi-lagrangian quantities to be interpolated
!        to the trajectory points.

!     Reference.
!     ----------

!     Author.
!     -------
!        Martin Janousek

!     Modifications.
!     --------------
!        Original : 01-03-16 (merge of ESLEXTPOL and SLEXTPOL2)
!        Modified : 03-05-19 - R. Ajjaji - correct OpenMP directives for IBM
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSC2   , ONLY : NSLWIDE
USE YOMMP    , ONLY : NSLONL   ,NSLOFF   ,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT
USE YOMDIM   , ONLY : NDGSAG   ,NDLON    ,NDGUXG   ,NDLUXG
USE YOMMASK  , ONLY : NFIXSFLD


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KASLB1
INTEGER_M :: KFLDSLB1



REAL_B :: PB1A(KASLB1,KFLDSLB1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, ILFB, ILSB, IST, JFLD, JL
INTEGER_M :: IFIXFLD(2)

IFIXFLD(1)=NFIXSFLD(1)
IFIXFLD(2)=NFIXSFLD(2)

! Search through all latitudes within halo region

ILSB=MAX(NDGSAG,MYFRSTACTLAT-NSLWIDE)-NFRSTLOFF
ILFB=MIN(NDGUXG,MYLSTACTLAT +NSLWIDE)-NFRSTLOFF

! there is no pole mimics for aladin : we just extend the
! domain by one column to the left and by two column to the
! right as does EXTX in vectorial version.

CALL GSTATS(1131,0)
!$OMP PARALLEL&
!$OMP& PRIVATE(JL,IST,IEND,JFLD)
!$OMP DO
DO JL=ILSB,ILFB
  IF (NDLON == NSLONL(JL)) THEN
    IST =NSLOFF(JL)-1
    IEND=NSLOFF(JL)+NDLUXG
    DO JFLD=1,IFIXFLD(1)-1
      PB1A(IST +1,JFLD)=PB1A(IST+2 ,JFLD)
      PB1A(IEND+1,JFLD)=PB1A(IEND,JFLD)
      PB1A(IEND+2,JFLD)=PB1A(IEND,JFLD)
    ENDDO
    DO JFLD=IFIXFLD(2)+1,KFLDSLB1
      PB1A(IST +1,JFLD)=PB1A(IST+2 ,JFLD)
      PB1A(IEND+1,JFLD)=PB1A(IEND,JFLD)
      PB1A(IEND+2,JFLD)=PB1A(IEND,JFLD)
    ENDDO
  ENDIF
ENDDO
!$OMP END DO
!$OMP END PARALLEL
CALL GSTATS(1131,1)

RETURN
END SUBROUTINE ESLEXTPOL2
