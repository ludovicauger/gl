SUBROUTINE ESLEXTPOL(KASLB1,KFLDSLB1,PB1A)
!****----------------------------------------------------------------------
!**** *ESLEXTPOL* - Semi-Lagrangian communication: Special Bound. treatment
!****----------------------------------------------------------------------
!     Purpose.
!     --------
!**   Interface.
!     ----------
!        *CALL* *ESLEXTPOL

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*, adjusted by Radmila Bubnova for Aladin

!     Modifications.
!     --------------
!        Original : 96-06-28
!        C. Fischer - 99-11-03 - add OpenMP directives
!        R. Ajjaji  - 03-05-19 - correct OpenMP directives for IBM/Casa
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSC2   , ONLY : NSLWIDE
USE YOMMP    , ONLY : NSLONL   ,NSLOFF   ,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT
USE YOMDIM   , ONLY : NDGSAG   ,NDLON    ,NDGUXG   ,NDLUXG


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KASLB1
INTEGER_M :: KFLDSLB1



REAL_B :: PB1A(KASLB1,KFLDSLB1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, ILFB, ILSB, IST, JFLD, JL


! Search through all latitudes within halo region

ILSB=MAX(NDGSAG,MYFRSTACTLAT-NSLWIDE)-NFRSTLOFF
ILFB=MIN(NDGUXG,MYLSTACTLAT +NSLWIDE)-NFRSTLOFF

! there is no pole mimics for aladin : we just extend the
! domain by one column to the left and by two column to the
! right as does EXTX in vectorial version.

!$OMP PARALLEL&
!$OMP& PRIVATE(JL,IST,IEND,JFLD)
!$OMP DO
DO JL=ILSB,ILFB
  IF (NDLON == NSLONL(JL)) THEN
    IST =NSLOFF(JL)-1
    IEND=NSLOFF(JL)+NDLUXG
    DO JFLD=1,KFLDSLB1
      PB1A(IST +1,JFLD)=PB1A(IST+2 ,JFLD)
      PB1A(IEND+1,JFLD)=PB1A(IEND,JFLD)
      PB1A(IEND+2,JFLD)=PB1A(IEND,JFLD)
    ENDDO
  ENDIF
ENDDO
!$OMP END DO
!$OMP END PARALLEL

RETURN
END SUBROUTINE ESLEXTPOL
